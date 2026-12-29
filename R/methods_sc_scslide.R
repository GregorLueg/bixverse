# ------------------------------------------------------------------------------
# scSLIDE: one vector per sample from landmark densities, then a diffusion map
# over the samples.
# ------------------------------------------------------------------------------

# class ------------------------------------------------------------------------

#' Constructor for the scSLIDE landmark densities
#'
#' @param counts Numeric matrix. Landmarks x samples.
#' @param sample_meta data.table. One row per sample, in the order of the
#' columns of `counts`.
#' @param cell_landmarks Integer matrix. Cells x landmarks counted.
#' @param landmark_labels Optional character vector. Cell type per landmark.
#' @param pls_embedding Optional numeric matrix. Cells x components.
#' @param sample_folds Optional integer vector. Fold per sample.
#' @param training_cells Optional character vector. The training sketch.
#' @param pls_genes Optional list of character vectors, one per fold.
#' @param params List. The parameters of the run.
#'
#' @returns An object of class `ScSlideRes`.
#'
#' @keywords internal
new_scslide_res <- function(
  counts,
  sample_meta,
  cell_landmarks,
  landmark_labels = NULL,
  pls_embedding = NULL,
  sample_folds = NULL,
  training_cells = NULL,
  pls_genes = NULL,
  params = list()
) {
  # checks
  checkmate::assertMatrix(counts, mode = "numeric")
  checkmate::assertDataTable(sample_meta, nrows = ncol(counts))
  checkmate::assertMatrix(cell_landmarks, mode = "integer")
  checkmate::assertList(params)

  structure(
    list(
      counts = counts,
      sample_meta = sample_meta,
      cell_landmarks = cell_landmarks,
      landmark_labels = landmark_labels,
      pls_embedding = pls_embedding,
      sample_folds = sample_folds,
      training_cells = training_cells,
      pls_genes = pls_genes,
      params = params
    ),
    class = "ScSlideRes"
  )
}

#' @export
print.ScSlideRes <- function(x, ...) {
  cat(
    sprintf(
      "ScSlideRes: %i landmarks x %i samples over %i cells\n",
      nrow(x$counts),
      ncol(x$counts),
      nrow(x$cell_landmarks)
    ),
    if (is.null(x$pls_genes)) {
      "  Embeddings: supplied\n"
    } else {
      sprintf(
        "  Phenotype: %s | PLS folds: %i\n",
        paste(x$params$phenotype, collapse = ", "),
        length(x$pls_genes)
      )
    },
    sep = ""
  )

  invisible(x)
}

#' @export
print.SampleDiffusionRes <- function(x, ...) {
  cat(sprintf(
    "SampleDiffusionRes: %i samples, %i components\n",
    nrow(x$dcs),
    sum(startsWith(names(x$dcs), "DC_"))
  ))

  invisible(x)
}

# helpers ----------------------------------------------------------------------

#' Sample-level phenotype as a matrix
#'
#' @param obs data.table. The sample and the phenotype per cell.
#' @param sample_id_col String. The sample column.
#' @param phenotype Character vector. The phenotype columns.
#' @param samples Character vector. The samples in the order of the result.
#'
#' @returns A list with
#' \itemize{
#'   \item y - Numeric matrix of samples x phenotype columns. Numeric columns
#'   as they are, the others one-hot over their levels.
#'   \item meta - data.table with `sample` and the phenotype columns.
#' }
#'
#' @keywords internal
.sample_phenotype <- function(obs, sample_id_col, phenotype, samples) {
  # checks
  checkmate::assertDataTable(obs)
  checkmate::qassert(sample_id_col, "S1")
  checkmate::qassert(phenotype, "S+")
  checkmate::qassert(samples, "S+")

  meta <- data.table::data.table(sample = as.character(obs[[sample_id_col]]))
  for (col in phenotype) {
    data.table::set(meta, j = col, value = obs[[col]])
  }
  meta <- unique(meta)

  varying <- unique(meta$sample[duplicated(meta$sample)])
  if (length(varying) > 0) {
    stop(sprintf(
      "The phenotype must be constant within a sample. It varies in: %s.",
      paste(utils::head(varying, 5L), collapse = ", ")
    ))
  }
  meta <- meta[match(samples, meta$sample)]

  y <- purrr::map(phenotype, \(col) {
    values <- meta[[col]]
    if (anyNA(values)) {
      stop(sprintf("The phenotype column `%s` holds missing values.", col))
    }
    if (is.numeric(values)) {
      return(matrix(as.numeric(values), ncol = 1L))
    }
    codes <- .group_codes(values, col)
    diag(max(codes) + 1L)[codes + 1L, , drop = FALSE]
  })

  list(y = do.call(cbind, y), meta = meta)
}

#' One modality of the landmark matching
#'
#' @param object `SingleCells` or `SingleCellsSubset` class.
#' @param embd String or numeric matrix. A cached embedding by name, or a
#' matrix over the kept cells.
#' @param no_dims Optional integer. Leading dimensions to use.
#' @param arg_name String. The argument, for the error messages.
#'
#' @returns The embedding matrix.
#'
#' @keywords internal
.scslide_modality <- function(object, embd, no_dims, arg_name) {
  # checks
  checkmate::assert(
    checkmate::checkString(embd),
    checkmate::checkMatrix(embd, mode = "numeric", any.missing = FALSE),
    .var.name = arg_name
  )
  checkmate::qassert(no_dims, c("0", "I1[1,)"))
  checkmate::qassert(arg_name, "S1")

  if (is.character(embd)) {
    if (!embd %in% get_available_embeddings(object)) {
      stop(sprintf("`%s`: no embedding '%s' found.", arg_name, embd))
    }
    assert_sc_state(object, artefacts = embd)
    embd <- get_embedding(x = object, embd_name = embd)
  } else {
    n_cells <- length(get_cells_to_keep(object))
    if (nrow(embd) != n_cells) {
      stop(sprintf(
        "`%s` needs one row per kept cell (%i), got %i.",
        arg_name,
        n_cells,
        nrow(embd)
      ))
    }
  }

  if (!is.null(no_dims)) {
    embd <- embd[, seq_len(min(no_dims, ncol(embd))), drop = FALSE]
  }

  embd
}

# methods ----------------------------------------------------------------------

## landmark densities ----------------------------------------------------------

#' Landmark densities per sample with scSLIDE
#'
#' @description
#' The first half of scSLIDE. Sketches `n_cells_per_donor` cells per sample,
#' fits a PLS of the scaled HVGs (plus the phenotype-correlated genes per cell
#' type) against the phenotype and projects every cell onto it. Landmark cells
#' are drawn from the sketch by leverage score, and every other cell is counted
#' against its `k_count` nearest landmarks under a fixed-weight WNN over the
#' embedding and the PLS. Hand the result to [bixverse::sample_diffusion_map()].
#'
#' @details
#' The phenotype is a sample label, so a PLS fitted on all samples separates
#' them by it partly by construction. Set `n_folds` in
#' [bixverse::params_scslide()] above 1 to cross-fit: every sample is then
#' embedded by a model that never saw it.
#'
#' @param object `SingleCells` or `SingleCellsSubset` class. Needs the HVGs and
#' the embedding.
#' @param sample_id_col String. The obs column with the sample per cell.
#' @param phenotype Character vector. The obs column(s) with a sample-level
#' phenotype, constant within a sample. Numeric columns enter as they are, all
#' others one-hot.
#' @param cell_type_col Optional string. The obs column with the cell types, for
#' the phenotype-correlated genes and the landmark labels. `NULL` treats all
#' cells as one group.
#' @param embd_to_use String. The embedding used as the first modality.
#' @param no_embd_to_use Optional integer. Number of embedding dimensions to
#' use. If `NULL`, all are used.
#' @param scslide_params List. Output of [bixverse::params_scslide()].
#' @param seed Integer. For reproducibility.
#' @param .verbose Boolean. Controls verbosity.
#'
#' @returns A `ScSlideRes` S3 object with:
#' \itemize{
#'   \item counts - Numeric matrix of landmarks x samples. The rows are named by
#'   the landmark cells, which are not counted themselves.
#'   \item sample_meta - data.table with `sample` and the phenotype columns.
#'   \item cell_landmarks - Integer matrix of cells x `k_count` with the rows of
#'   `counts` each cell was matched to, best first.
#'   \item landmark_labels - Character vector with the cell type per landmark,
#'   `NULL` without `cell_type_col`.
#'   \item pls_embedding - Numeric matrix of cells x components. With
#'   `n_folds > 1`, each cell's from the model that did not see its sample.
#'   \item sample_folds - Integer vector with the fold per sample.
#'   \item training_cells - Character vector with the training sketch.
#'   \item pls_genes - List with the genes the PLS of each fold was fitted on.
#'   \item params - List with the parameters of the run.
#' }
#'
#' @references Jiang, et al., Cell, 2026.
#'
#' @export
#'
#' @examples
#' # landmark densities of six samples against a made-up phenotype
#' sc <- demo_single_cells(
#'   syn_data_params = params_sc_synthetic_data(
#'     n_cells = 600L, n_genes = 50L, n_samples = 6L, sample_bias = "even"
#'   )
#' )
#' sample_no <- as.integer(gsub("\\D", "", unlist(sc[["sample_id"]])))
#' sc[["condition"]] <- ifelse(sample_no %% 2 == 0, "case", "control")
#'
#' res <- run_scslide_sc(
#'   sc,
#'   sample_id_col = "sample_id",
#'   phenotype = "condition",
#'   scslide_params = params_scslide(
#'     n_cells_per_donor = 50L,
#'     n_landmarks = 60L,
#'     n_comp = 3L,
#'     cor_min_cells = 20L,
#'     knn_range = 30L,
#'     leverage_n_sketch = 200L
#'   ),
#'   .verbose = FALSE
#' )
#' res
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
run_scslide_sc <- S7::new_generic(
  name = "run_scslide_sc",
  dispatch_args = "object",
  fun = function(
    object,
    sample_id_col,
    phenotype,
    cell_type_col = NULL,
    embd_to_use = "pca",
    no_embd_to_use = NULL,
    scslide_params = params_scslide(),
    seed = 42L,
    .verbose = TRUE
  ) {
    S7::S7_dispatch()
  }
)

#' @method run_scslide_sc ScOrScSubset
S7::method(run_scslide_sc, ScOrScSubset) <- function(
  object,
  sample_id_col,
  phenotype,
  cell_type_col = NULL,
  embd_to_use = "pca",
  no_embd_to_use = NULL,
  scslide_params = params_scslide(),
  seed = 42L,
  .verbose = TRUE
) {
  # checks
  checkmate::assertTRUE(
    S7::S7_inherits(object, SingleCells) ||
      S7::S7_inherits(object, SingleCellsSubset)
  )
  checkmate::qassert(sample_id_col, "S1")
  checkmate::qassert(phenotype, "S+")
  checkmate::qassert(cell_type_col, c("S1", "0"))
  checkmate::qassert(embd_to_use, "S1")
  assertScSlideParams(scslide_params)
  checkmate::qassert(seed, "I1")
  checkmate::qassert(.verbose, "B1")
  .check_rna_counts(object, "run_scslide_sc()", refuse = FALSE)

  hvg <- get_hvg(object)
  if (length(hvg) == 0) {
    stop("No HVGs found. Did you run find_hvg_sc()?")
  }
  embd <- .scslide_modality(
    object = object,
    embd = embd_to_use,
    no_dims = no_embd_to_use,
    arg_name = "embd_to_use"
  )

  obs <- object[[unique(c(sample_id_col, phenotype, cell_type_col))]]
  sample_codes <- .group_codes(obs[[sample_id_col]], sample_id_col)
  samples <- sort(
    unique(as.character(obs[[sample_id_col]])),
    method = "radix"
  )
  pheno <- .sample_phenotype(obs, sample_id_col, phenotype, samples)
  cell_types <- if (!is.null(cell_type_col)) {
    .group_codes(obs[[cell_type_col]], cell_type_col)
  }

  res <- rs_scslide(
    f_path = get_rust_count_cell_f_path(object),
    cells_to_keep = get_cells_to_keep(object),
    samples = sample_codes,
    y_sample = pheno$y,
    cell_types = cell_types,
    hvg = as.integer(hvg),
    embd = embd,
    scslide_params = scslide_params,
    seed = seed,
    verbose = .verbose
  )

  cell_ids <- get_cell_names(object, filtered = TRUE)
  gene_ids <- get_gene_names(object)
  landmarks <- res$landmarks + 1L

  new_scslide_res(
    counts = `dimnames<-`(res$counts, list(cell_ids[landmarks], samples)),
    sample_meta = pheno$meta,
    cell_landmarks = `rownames<-`(res$cell_landmarks + 1L, cell_ids),
    landmark_labels = if (!is.null(cell_type_col)) {
      as.character(obs[[cell_type_col]])[landmarks]
    },
    pls_embedding = `dimnames<-`(
      res$pls_embedding,
      list(cell_ids, sprintf("PLS_%i", seq_len(ncol(res$pls_embedding))))
    ),
    sample_folds = stats::setNames(res$sample_folds + 1L, samples),
    training_cells = cell_ids[res$training_cells + 1L],
    pls_genes = purrr::map(res$pls_genes, \(g) gene_ids[g + 1L]),
    params = c(
      scslide_params,
      list(embd_to_use = embd_to_use, phenotype = phenotype, seed = seed)
    )
  )
}

## landmark counts -------------------------------------------------------------

#' Landmark densities per sample from two embeddings you already have
#'
#' @description
#' The counting step of [bixverse::run_scslide_sc()] on its own: a fixed-weight
#' WNN from every kept cell to the landmarks over two embeddings, then each
#' other cell counted against its `k_count` nearest landmarks. No sketch, PLS or
#' landmark sampling, so it takes a reference-mapped space, an integrated space
#' or a PLS fitted elsewhere (Seurat's `FindmmNN()` plus
#' `GenerateSampleObject()`).
#'
#' @param object `SingleCells` or `SingleCellsSubset` class.
#' @param sample_id_col String. The obs column with the sample per cell.
#' @param landmarks Character vector. The landmark cells, all of them kept
#' cells. The row names of the `counts` of a [bixverse::run_scslide_sc()] result
#' for instance.
#' @param embd_two String or numeric matrix. The second modality: a cached
#' embedding by name, or a matrix with one row per kept cell.
#' @param embd_one String or numeric matrix. The first modality, as `embd_two`.
#' @param no_embd_one,no_embd_two Optional integer. Number of dimensions to use
#' of each modality. If `NULL`, all are used.
#' @param scslide_params List. Output of [bixverse::params_scslide()]. Only
#' `wnn_k`, `knn_range`, `sigma_k`, `modality_weights`, `k_count` and the kNN
#' parameters are read.
#' @param seed Integer. For reproducibility.
#'
#' @returns A `ScSlideRes` S3 object, see [bixverse::run_scslide_sc()], with
#' `counts`, `cell_landmarks`, `sample_meta` (the samples only) and `params`.
#' The other elements are `NULL`.
#'
#' @references Jiang, et al., Cell, 2026.
#'
#' @export
#'
#' @examples
#' # count against 50 arbitrary cells on the PCA alone
#' sc <- demo_single_cells()
#' sc[["sample_id"]] <- rep_len(sprintf("sample_%i", 1:5), nrow(sc))
#' res <- scslide_landmark_counts_sc(
#'   sc,
#'   sample_id_col = "sample_id",
#'   landmarks = get_cell_names(sc, filtered = TRUE)[1:50],
#'   embd_two = "pca",
#'   scslide_params = params_scslide(knn_range = 30L)
#' )
#' colSums(res$counts)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
scslide_landmark_counts_sc <- S7::new_generic(
  name = "scslide_landmark_counts_sc",
  dispatch_args = "object",
  fun = function(
    object,
    sample_id_col,
    landmarks,
    embd_two,
    embd_one = "pca",
    no_embd_one = NULL,
    no_embd_two = NULL,
    scslide_params = params_scslide(),
    seed = 42L
  ) {
    S7::S7_dispatch()
  }
)

#' @method scslide_landmark_counts_sc ScOrScSubset
S7::method(scslide_landmark_counts_sc, ScOrScSubset) <- function(
  object,
  sample_id_col,
  landmarks,
  embd_two,
  embd_one = "pca",
  no_embd_one = NULL,
  no_embd_two = NULL,
  scslide_params = params_scslide(),
  seed = 42L
) {
  # checks
  checkmate::assertTRUE(
    S7::S7_inherits(object, SingleCells) ||
      S7::S7_inherits(object, SingleCellsSubset)
  )
  checkmate::qassert(sample_id_col, "S1")
  checkmate::assertCharacter(landmarks, any.missing = FALSE, unique = TRUE)
  assertScSlideParams(scslide_params)
  checkmate::qassert(seed, "I1")

  one <- .scslide_modality(object, embd_one, no_embd_one, "embd_one")
  two <- .scslide_modality(object, embd_two, no_embd_two, "embd_two")

  cell_ids <- get_cell_names(object, filtered = TRUE)
  rows <- match(landmarks, cell_ids)
  if (anyNA(rows)) {
    stop(sprintf(
      "`landmarks`: %i cell(s) are not kept cells, e.g. '%s'.",
      sum(is.na(rows)),
      landmarks[is.na(rows)][1]
    ))
  }

  sample_ids <- unlist(object[[sample_id_col]], use.names = FALSE)
  sample_codes <- .group_codes(sample_ids, sample_id_col)
  samples <- sort(unique(as.character(sample_ids)), method = "radix")

  res <- rs_scslide_landmark_counts(
    embd_one = one,
    embd_two = two,
    landmarks = rows - 1L,
    samples = sample_codes,
    n_samples = length(samples),
    scslide_params = scslide_params,
    seed = seed
  )

  embd_label <- \(x) if (is.character(x)) x else "matrix"

  new_scslide_res(
    counts = `dimnames<-`(res$counts, list(landmarks, samples)),
    sample_meta = data.table::data.table(sample = samples),
    cell_landmarks = `rownames<-`(res$cell_landmarks + 1L, cell_ids),
    params = c(
      scslide_params,
      list(
        embd_one = embd_label(embd_one),
        embd_two = embd_label(embd_two),
        seed = seed
      )
    )
  )
}

## sample diffusion map --------------------------------------------------------

#' Sample coordinates from landmark densities
#'
#' @description
#' The second half of scSLIDE: chi-squared residuals of the landmark x sample
#' counts, scaled per landmark (centred, unit variance, clipped at `scale_max`,
#' constant landmarks dropped), then a diffusion map over the samples with
#' cosine distance.
#'
#' @details
#' Seurat runs destiny on `1 - Pearson` with a complete graph instead, so the
#' components agree with it up to sign and scale, not exactly.
#'
#' @param x `ScSlideRes` class, from [bixverse::run_scslide_sc()] or
#' [bixverse::scslide_landmark_counts_sc()].
#' @param dm_params List. Output of [bixverse::params_sample_dm()]. `k` is
#' lowered to the number of samples minus one and `n_dcs` to the number of
#' samples minus two if they do not fit, with a warning.
#' @param seed Integer. For reproducibility.
#' @param .verbose Boolean or integer. Controls verbosity and returns run times.
#' `FALSE` -> quiet, `TRUE` or `1L` -> normal verbosity, `2L` -> detailed
#' verbosity.
#'
#' @returns A `SampleDiffusionRes` S3 object with:
#' \itemize{
#'   \item dcs - data.table with `sample`, the phenotype columns and `DC_1` to
#'   `DC_n`.
#'   \item residuals - Numeric matrix of landmarks x samples with the
#'   chi-squared residuals, before scaling.
#'   \item params - List with the parameters used.
#' }
#'
#' @references Coifman and Lafon, Appl Comput Harmon Anal, 2006; Jiang, et al.,
#' Cell, 2026.
#'
#' @export
#'
#' @examples
#' sc <- demo_single_cells()
#' sc[["sample_id"]] <- rep_len(sprintf("sample_%i", 1:8), nrow(sc))
#' res <- scslide_landmark_counts_sc(
#'   sc,
#'   sample_id_col = "sample_id",
#'   landmarks = get_cell_names(sc, filtered = TRUE)[1:50],
#'   embd_two = "pca",
#'   scslide_params = params_scslide(knn_range = 30L)
#' )
#' dm <- sample_diffusion_map(
#'   res,
#'   dm_params = params_sample_dm(n_dcs = 2L, k = 4L)
#' )
#' dm$dcs
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
sample_diffusion_map <- function(
  x,
  dm_params = params_sample_dm(),
  seed = 42L,
  .verbose = FALSE
) {
  # checks
  checkmate::assertClass(x, "ScSlideRes")
  assertSampleDmParams(dm_params)
  checkmate::qassert(seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  n_samples <- ncol(x$counts)
  if (n_samples < 3) {
    stop(sprintf(
      "A diffusion map needs three or more samples, got %i.",
      n_samples
    ))
  }

  k <- min(dm_params$k, n_samples - 1L)
  n_dcs <- min(dm_params$n_dcs, n_samples - 2L)
  if (k != dm_params$k || n_dcs != dm_params$n_dcs) {
    warning(sprintf(
      "k = %i and n_dcs = %i do not fit %i samples. Using %i and %i.",
      dm_params$k,
      dm_params$n_dcs,
      n_samples,
      k,
      n_dcs
    ))
    dm_params$k <- k
    dm_params$n_dcs <- n_dcs
  }

  res <- rs_scslide_diffusion_map(
    counts = x$counts,
    dm_params = dm_params,
    seed = seed,
    verbose = parse_verbosity(.verbose)
  )
  colnames(res$dcs) <- sprintf("DC_%i", seq_len(ncol(res$dcs)))

  structure(
    list(
      dcs = cbind(x$sample_meta, data.table::as.data.table(res$dcs)),
      residuals = `dimnames<-`(res$residuals, dimnames(x$counts)),
      params = dm_params
    ),
    class = "SampleDiffusionRes"
  )
}
