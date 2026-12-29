# ------------------------------------------------------------------------------
# copy number inference from expression, numbat's expression path
# ------------------------------------------------------------------------------

# class ------------------------------------------------------------------------

#' @export
print.ScCnvRes <- function(x, ...) {
  cells <- x$cells
  is_tumour <- !is.na(cells$p_tumour) & cells$p_tumour > 0.5
  cat(
    sprintf(
      "ScCnvRes: %i cells (%i used), %i genes, %i bins\n",
      nrow(cells),
      sum(cells$used),
      length(x$genes_used),
      nrow(x$bin_table)
    ),
    sprintf(
      "  Segments: %i, %i of them altered\n",
      nrow(x$segments),
      sum(x$segments$state_post != "neu")
    ),
    sprintf("  Tumour cells (p > 0.5): %i\n", sum(is_tumour)),
    sep = ""
  )

  invisible(x)
}

#' @rdname get_data
#'
#' @export
get_data.ScCnvRes <- function(x, ...) {
  # checks
  checkmate::assertClass(x, "ScCnvRes")

  obs_dt <- x$cells[, c("reference", "leaf", "p_tumour", "clone")]
  data.table::setnames(obs_dt, paste0("cnv_", names(obs_dt)))
  data.table::set(
    obs_dt,
    j = "cell_idx",
    value = attr(x, "cell_indices") + 1L # was zero indexed
  )

  .add_is_obs_attr(obs_dt)
}

# helpers ----------------------------------------------------------------------

#' Remove the version suffix of Ensembl gene identifiers
#'
#' @description
#' Clone names such as `AC012345.1` also end in a number, but are distinct
#' genes, so only `ENS...G` identifiers are touched.
#'
#' @param x Character vector. The gene identifiers.
#'
#' @returns The identifiers without the version.
#'
#' @keywords internal
.strip_ensembl_version <- function(x) {
  checkmate::assertCharacter(x)

  sub("^(ENS[A-Z]*G[0-9]+)\\.[0-9]+$", "\\1", x)
}

#' Genes of the store with a locus on an autosome
#'
#' @param gene_ids Character vector. The genes of the store.
#' @param genes Optional data.table with `gene_id`, `chrom`, `start` and `end`.
#' @param gtf Optional string. The GTF.
#' @param match_on String. One of `c("gene_id", "gene_name")`.
#'
#' @returns A data.table with `gene_idx` (1-indexed, ascending), `chrom`
#' (integer), `start` and `end`.
#'
#' @keywords internal
.autosomal_loci <- function(gene_ids, genes, gtf, match_on) {
  # checks
  checkmate::qassert(gene_ids, "S+")
  checkmate::assertChoice(match_on, c("gene_id", "gene_name"))
  if (is.null(genes) == is.null(gtf)) {
    stop("Provide exactly one of `genes` and `gtf`.")
  }

  if (is.null(genes)) {
    checkmate::assertFileExists(gtf)
    genes <- data.table::as.data.table(rs_gtf_gene_loci(path.expand(gtf)))
  } else {
    checkmate::assertDataTable(genes)
    checkmate::assertNames(
      names(genes),
      must.include = c("gene_id", "chrom", "start", "end")
    )
    match_on <- "gene_id"
  }

  clean <- if (match_on == "gene_id") .strip_ensembl_version else identity
  hits <- match(clean(gene_ids), clean(as.character(genes[[match_on]])))
  autosome <- "^(chr)?([1-9]|1[0-9]|2[0-2])$"
  chrom <- as.character(genes$chrom)[hits]

  loci <- data.table::data.table(
    gene_idx = seq_along(gene_ids),
    chrom = suppressWarnings(as.integer(ifelse(
      grepl(autosome, chrom, ignore.case = TRUE),
      sub("^chr", "", chrom, ignore.case = TRUE),
      NA_character_
    ))),
    start = as.integer(genes$start[hits]),
    end = as.integer(genes$end[hits])
  )
  loci <- loci[stats::complete.cases(loci) & loci$start >= 0L]

  if (nrow(loci) == 0) {
    stop(paste(
      "No gene has a locus on chromosomes 1 to 22. Check the gene ids,",
      "`match_on` and the chromosome labels."
    ))
  }

  loci
}

#' Fill the used cells of a per-cell result
#'
#' @param x Numeric or integer vector or matrix over the used cells.
#' @param used Integer vector. The rows of the used cells.
#' @param n_cells Integer. The number of cells.
#'
#' @returns `x` over all cells, `NA` for those that were not used.
#'
#' @keywords internal
.scatter_cells <- function(x, used, n_cells) {
  idx <- match(seq_len(n_cells), used)

  if (is.matrix(x)) x[idx, , drop = FALSE] else x[idx]
}

# method -----------------------------------------------------------------------

#' Infer copy numbers from expression
#'
#' @description
#' The expression path of numbat: smoothed log-ratios against normal reference
#' cells, a cell hierarchy, Poisson-lognormal HMMs on pseudobulks, consensus
#' segments, posteriors per cell and segment, and a tumour versus normal call.
#' The counts are streamed from disk in blocks, so the count matrix is never in
#' memory as a whole.
#'
#' @details
#' Every reference label becomes its own profile and each cell is compared
#' against the one it correlates best with. A lineage-specific gene in one
#' normal cell type does not read as a copy number change that way. If the data
#' has a normal cell type close to the lineage of the tumour, add it.
#'
#' No allele information is used, so a copy neutral loss of heterozygosity is
#' invisible here.
#'
#' @param object `SingleCells` or `SingleCellsSubset` class.
#' @param reference_col String. The obs column with the cell labels.
#' @param reference_groups Character vector. The labels in `reference_col` that
#' are normal cells.
#' @param genes Optional data.table. The gene loci, with `gene_id` (matching the
#' genes of the object), `chrom`, `start` and `end` in bp. Provide this or
#' `gtf`.
#' @param gtf Optional string. Gene annotation (GENCODE or Ensembl) to take the
#' loci from.
#' @param match_on String. One of `c("gene_id", "gene_name")`. Which GTF
#' attribute matches the genes of the object. The version suffix of Ensembl
#' identifiers is ignored.
#' @param pool_reference Boolean. Pool all reference cells into one profile.
#' @param cnv_params List. Output of [bixverse::params_sc_cnv()].
#' @param .verbose Boolean or integer. Controls verbosity and returns run times.
#' `FALSE` -> quiet, `TRUE` or `1L` -> normal verbosity, `2L` -> detailed
#' verbosity.
#'
#' @returns A `ScCnvRes` S3 object. Add `cnv_reference`, `cnv_leaf`,
#' `cnv_p_tumour` and `cnv_clone` to the obs table via
#' [bixverse::add_sc_new_obs()] and [bixverse::get_data()]. The elements are:
#' \itemize{
#'   \item cells - data.table with one row per cell: `cell_id`, `used` (cells
#'   without counts are dropped, everything else is `NA` for them), `reference`
#'   (the profile it was compared against), `leaf` (cluster of the cell
#'   hierarchy), `mu` and `sigma` (baseline of the Poisson-lognormal fit),
#'   `p_tumour` and `clone` (most probable genotype, 0 is the normal one).
#'   \item signal - Numeric matrix of cells x bins with the smoothed log-ratios.
#'   \item bin_table - data.table with `chrom`, `start`, `end` and `n_genes` per
#'   bin.
#'   \item segments - data.table with the consensus segments. `state` is the HMM
#'   call, `state_post` the call after the retest (`"neu"`, `"amp"`, `"del"`,
#'   `"loh"`), `p_*` its posteriors, `post_col` the column in `p_cnv` (`NA` for
#'   neutral segments) and `confident` whether it passed the entropy and
#'   log-likelihood ratio filters.
#'   \item p_cnv - Numeric matrix of cells x altered segments with the posterior
#'   probability of the event.
#'   \item log_odds - Named list of matrices shaped as `p_cnv` with the log-odds
#'   against neutral: `pooled`, `loh`, `del` and `amp`.
#'   \item clone_prob - Numeric matrix of cells x genotypes.
#'   \item genotypes - data.table with the events of each genotype: `clone`,
#'   `segment` (row of `segments`) and `state` (`NA` unless the segment is
#'   multi-state). The normal genotype has none.
#'   \item genes_used - Character vector. The genes with a locus on chromosomes
#'   1 to 22.
#'   \item params - List with the parameters of the run.
#' }
#' Without an altered segment, `p_cnv`, `log_odds` and `clone_prob` have no
#' columns, and `p_tumour` and `clone` are `NA`.
#'
#' @references Gao, et al., Nat Biotechnol, 2023; Patel, et al., Science, 2014.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' cnv <- infer_cnv_sc(
#'   sc,
#'   reference_col = "cell_type",
#'   reference_groups = c("T cell", "myeloid", "fibroblast"),
#'   gtf = "gencode.v44.annotation.gtf.gz"
#' )
#' cnv$segments[state_post != "neu"]
#' sc <- add_sc_new_obs(sc, get_data(cnv))
#' }
infer_cnv_sc <- S7::new_generic(
  name = "infer_cnv_sc",
  dispatch_args = "object",
  fun = function(
    object,
    reference_col,
    reference_groups,
    genes = NULL,
    gtf = NULL,
    match_on = c("gene_id", "gene_name"),
    pool_reference = FALSE,
    cnv_params = params_sc_cnv(),
    .verbose = TRUE
  ) {
    S7::S7_dispatch()
  }
)

#' @method infer_cnv_sc ScOrScSubset
S7::method(infer_cnv_sc, ScOrScSubset) <- function(
  object,
  reference_col,
  reference_groups,
  genes = NULL,
  gtf = NULL,
  match_on = c("gene_id", "gene_name"),
  pool_reference = FALSE,
  cnv_params = params_sc_cnv(),
  .verbose = TRUE
) {
  match_on <- match.arg(match_on)

  # checks
  checkmate::assertTRUE(
    S7::S7_inherits(object, SingleCells) ||
      S7::S7_inherits(object, SingleCellsSubset)
  )
  checkmate::qassert(reference_col, "S1")
  checkmate::qassert(reference_groups, "S+")
  checkmate::qassert(gtf, c("S1", "0"))
  checkmate::qassert(pool_reference, "B1")
  assertScCnvParams(cnv_params)
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))
  .check_rna_counts(object, "infer_cnv_sc()", refuse = TRUE)

  # reference cells
  reference_groups <- unique(reference_groups)
  labels <- as.character(unlist(object[[reference_col]], use.names = FALSE))
  absent <- setdiff(reference_groups, labels)
  if (length(absent) > 0) {
    stop(sprintf(
      "No kept cell has `%s` in: %s.",
      reference_col,
      paste(absent, collapse = ", ")
    ))
  }
  profile <- match(labels, reference_groups)
  ref_cells <- which(!is.na(profile))
  profile_names <- if (pool_reference) "reference" else reference_groups

  # loci
  gene_ids <- get_gene_names(object)
  loci <- .autosomal_loci(gene_ids, genes, gtf, match_on)

  if (.verbose) {
    message(sprintf(
      "Inferring copy numbers: %i cells, %i reference cells, %i of %i genes.",
      length(labels),
      length(ref_cells),
      nrow(loci),
      length(gene_ids)
    ))
  }

  res <- rs_cnv_sc(
    f_path = get_rust_count_cell_f_path(object),
    cells_to_keep = get_cells_to_keep(object),
    gene_indices = loci$gene_idx - 1L,
    chrom = loci$chrom,
    start = loci$start,
    end = loci$end,
    ref_cells = ref_cells - 1L,
    ref_groups = if (!pool_reference) profile[ref_cells] - 1L,
    cnv_params = cnv_params,
    verbose = parse_verbosity(.verbose)
  )

  cell_ids <- get_cell_names(object, filtered = TRUE)
  n_cells <- length(cell_ids)
  used <- res$used + 1L
  over_cells <- \(x) .scatter_cells(x, used, n_cells)
  post <- res$posteriors
  clones <- res$clones

  segments <- data.table::as.data.table(res$segments)
  post_col <- match(seq_len(nrow(segments)), post$segments + 1L)
  data.table::set(
    segments,
    j = c("post_col", "entropy", "confident"),
    value = list(
      post_col,
      if (is.null(post)) NA_real_ else post$entropy[post_col],
      if (is.null(post)) {
        FALSE
      } else {
        !is.na(post_col) & post$confident[post_col]
      }
    )
  )

  if (is.null(post)) {
    warning("No altered consensus segment, so there are no posteriors.")
    none <- matrix(NA_real_, n_cells, 0L, dimnames = list(cell_ids, NULL))
    log_odds <- rep(list(none), 4L)
    clone_prob <- none
    genotypes <- data.table::data.table(
      clone = integer(),
      segment = integer(),
      state = character()
    )
  } else {
    log_odds <- purrr::map(
      post$log_odds,
      \(x) `rownames<-`(over_cells(x), cell_ids)
    )
    clone_prob <- `rownames<-`(over_cells(clones$prob), cell_ids)
    genotypes <- data.table::data.table(
      clone = clones$event_clone,
      segment = post$segments[clones$event_col + 1L] + 1L,
      state = clones$event_state
    )
  }
  names(log_odds) <- c("pooled", "loh", "del", "amp")

  structure(
    list(
      cells = data.table::data.table(
        cell_id = cell_ids,
        used = seq_len(n_cells) %in% used,
        reference = profile_names[res$reference + 1L],
        leaf = res$leaf,
        mu = if (is.null(post)) NA_real_ else over_cells(post$mu),
        sigma = if (is.null(post)) NA_real_ else over_cells(post$sigma),
        p_tumour = if (is.null(clones)) {
          NA_real_
        } else {
          over_cells(clones$p_tumour)
        },
        clone = if (is.null(clones)) NA_integer_ else over_cells(clones$clone)
      ),
      signal = `rownames<-`(res$bins$signal, cell_ids),
      bin_table = data.table::as.data.table(
        res$bins[c("chrom", "start", "end", "n_genes")]
      ),
      segments = segments,
      p_cnv = stats::plogis(log_odds$pooled),
      log_odds = log_odds,
      clone_prob = clone_prob,
      genotypes = genotypes,
      genes_used = gene_ids[loci$gene_idx],
      params = cnv_params
    ),
    class = "ScCnvRes",
    cell_indices = get_cells_to_keep(object)
  )
}
