# single cell analysis methods -------------------------------------------------

## dges ------------------------------------------------------------------------

### helpers --------------------------------------------------------------------

#' The store a marker test reads
#'
#' @param object `SingleCells` or `SingleCellsSubset` class.
#' @param modality String. One of `c("rna", "atac")`.
#'
#' @returns A list with `cells` and `genes` (the store's two files), `names`
#' (the feature names in store order), `id_col` (`"gene_id"` or
#' `"feature_id"`) and `atac` (whether the store holds ATAC features).
#'
#' @keywords internal
.de_store <- function(object, modality) {
  checkmate::assertChoice(modality, c("rna", "atac"))

  if (S7::S7_inherits(object, SingleCellsMultiModal) && modality == "atac") {
    paths <- .atac_paths(.check_atac_host(object))
    return(list(
      cells = paths$cells,
      genes = paths$genes,
      names = .atac_var(object, cols = "feature_id")$feature_id,
      id_col = "feature_id",
      atac = TRUE
    ))
  }
  .resolve_modality(object, modality)
  atac <- S7::S7_inherits(object, SingleCellsAtac)

  list(
    cells = get_rust_count_cell_f_path(object),
    genes = get_rust_count_gene_f_path(object),
    names = get_gene_names(object),
    id_col = if (atac) "feature_id" else "gene_id",
    atac = atac
  )
}

#' The marker test, `NULL` resolving to `"lr"` on ATAC and `"wilcox"`
#' otherwise
#'
#' @param store List. Output of `.de_store()`.
#' @param method Optional string.
#' @param tie_correct Boolean. Only `"wilcox"` takes `FALSE`.
#'
#' @returns String.
#'
#' @keywords internal
.marker_method <- function(store, method, tie_correct) {
  checkmate::qassert(method, c("0", "S1"))
  checkmate::qassert(tie_correct, "B1")
  if (is.null(method)) {
    method <- if (store$atac) "lr" else "wilcox"
  }
  if (method == "lr" && !tie_correct) {
    stop(
      "`tie_correct = FALSE` needs `method = \"wilcox\"`, \"lr\" has no ties."
    )
  }

  method
}

#' Error unless an object carries an ATAC store
#'
#' @param object `SingleCellsAtac` or `SingleCellsMultiModal` class.
#'
#' @returns The object, invisibly.
#'
#' @keywords internal
.check_atac_host <- function(object) {
  .require_atac(object)
  invisible(object)
}

### find markers ---------------------------------------------------------------

#' Calculate DGE between two cell groups
#'
#' @description
#' This function can be used to calculate differentially expressed genes
#' between two groups in the single cell data.
#'
#' @param object `SingleCells` or `SingleCellsSubset` class.
#' @param cells_1 String. The names of the cells in group 1. Need to be part
#' of the cell names in the object, see [bixverse::get_cell_names()].
#' @param cells_2 String. The names of the cells in group 2. Need to be part
#' of the cell names in the object, see [bixverse::get_cell_names()].
#' @param method Optional string. One of `c("wilcox", "lr")`: the Wilcoxon
#' rank sum test, or Seurat's logistic regression test (`LRDETest()`) with the
#' library size as the latent variable. `NULL` picks `"lr"` on ATAC data and
#' `"wilcox"` otherwise.
#' @param alternative String. Test alternative. One of
#' `c("twosided", "greater", "less")`. Function will default to `"twosided"`.
#' @param min_prop Numeric. The minimum proportion of cells that need to express
#' the gene to be tested in any of the two groups.
#' @param tie_correct Boolean. Correct the Wilcoxon variance for ties. `FALSE`
#' gives scanpy's default, with smaller absolute `z_scores`. `"lr"` refuses it.
#' @param modality String. One of `c("rna", "atac")`. `"atac"` tests the
#' features of the ATAC store of a `SingleCellsMultiModal`; on a
#' `SingleCellsAtac` both name its own store. Results are then keyed by
#' `feature_id`.
#' @param .verbose Boolean or integer. Controls verbosity and returns run times.
#' `FALSE` -> quiet, `TRUE` or `1L` -> normal verbosity, `2L` -> detailed
#' verbosity.
#'
#' @returns data.table with the DGE results from the test. `mean1` and `mean2`
#' are the mean normalised values of the two groups, zeros included.
#'
#' @export
#'
#' @examples
#' # Wilcoxon test between two of the planted cell types
#' sc <- demo_single_cells()
#' obs <- get_sc_obs(sc)
#' res <- find_markers_sc(
#'   sc,
#'   cells_1 = obs$cell_id[obs$cell_grp == "cell_type_1"],
#'   cells_2 = obs$cell_id[obs$cell_grp == "cell_type_2"],
#'   .verbose = FALSE
#' )
#' head(res)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
find_markers_sc <- S7::new_generic(
  name = "find_markers_sc",
  dispatch_args = "object",
  fun = function(
    object,
    cells_1,
    cells_2,
    method = NULL,
    alternative = c("twosided", "greater", "less"),
    min_prop = 0.05,
    tie_correct = TRUE,
    modality = c("rna", "atac"),
    .verbose = TRUE
  ) {
    S7::S7_dispatch()
  }
)

#' @method find_markers_sc ScOrScSubset
#'
#' @importFrom zeallot %<-%
#' @importFrom magrittr %>%
S7::method(find_markers_sc, ScOrScSubset) <- function(
  object,
  cells_1,
  cells_2,
  method = NULL,
  alternative = c("twosided", "greater", "less"),
  min_prop = 0.05,
  tie_correct = TRUE,
  modality = c("rna", "atac"),
  .verbose = TRUE
) {
  alternative <- match.arg(alternative)
  modality <- match.arg(modality)
  store <- .de_store(object, modality)
  method <- .marker_method(store, method, tie_correct)

  # checks
  checkmate::assertTRUE(
    S7::S7_inherits(object, SingleCells) ||
      S7::S7_inherits(object, SingleCellsSubset)
  )
  assertCellsExist(object, cells_1)
  assertCellsExist(object, cells_2)
  checkmate::assertChoice(method, c("wilcox", "lr"))
  checkmate::assertChoice(alternative, c("twosided", "greater", "less"))
  checkmate::qassert(min_prop, "N1[0, 1]")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  cell_indices_1 <- get_cell_indices(
    x = object,
    cell_ids = cells_1,
    rust_index = TRUE
  )
  cell_indices_2 <- get_cell_indices(
    x = object,
    cell_ids = cells_2,
    rust_index = TRUE
  )
  dge_results <- switch(
    method,
    "wilcox" = rs_calculate_dge_mann_whitney(
      f_path = store$cells,
      cell_indices_1 = cell_indices_1,
      cell_indices_2 = cell_indices_2,
      min_prop = min_prop,
      alternative = alternative,
      tie_correct = tie_correct,
      verbose = parse_verbosity(.verbose)
    ),
    "lr" = rs_calculate_dge_lr(
      f_path_cell = store$cells,
      f_path_gene = store$genes,
      cell_indices_1 = cell_indices_1,
      cell_indices_2 = cell_indices_2,
      min_prop = min_prop,
      alternative = alternative,
      verbose = parse_verbosity(.verbose)
    )
  )

  dge_dt <- data.table::as.data.table(dge_results[c(
    "lfc",
    "prop1",
    "prop2",
    "mean1",
    "mean2",
    "z_scores",
    "p_values",
    "fdr"
  )])[,
    gene_id := store$names[dge_results$genes_to_keep]
  ]

  data.table::setcolorder(
    dge_dt,
    c(
      "gene_id",
      "lfc",
      "prop1",
      "prop2",
      "mean1",
      "mean2",
      "z_scores",
      "p_values",
      "fdr"
    )
  )
  data.table::setnames(dge_dt, "gene_id", store$id_col)

  return(dge_dt)
}

### find all markers -----------------------------------------------------------

#' Find all markers
#'
#' @description
#' This function can be used to run differential gene expression for every
#' group of an unsupervised clustering method for example. You specify a column
#' and the function calculates differential gene expression of the first
#' cluster vs. everything else, second cluster vs. everything else, etc. All
#' groups are tested in a single pass over the genes, so memory stays bounded
#' however many cells there are.
#'
#' @param object `SingleCells` or `SingleCellsSubset` class.
#' @param column_of_interest String. The column you wish to use to identify
#' the markers between all combination. Needs to be in the obs table
#' @param method Optional string. One of `c("wilcox", "lr")`: the Wilcoxon
#' rank sum test, or Seurat's logistic regression test (`LRDETest()`) with the
#' library size as the latent variable. `NULL` picks `"lr"` on ATAC data and
#' `"wilcox"` otherwise.
#' @param alternative String. Test alternative. One of
#' `c("twosided", "greater", "less")`. This function will default to
#' `"greater"`, i.e., genes upregulated in the group.
#' @param min_prop Numeric. The minimum proportion of cells that need to express
#' the gene to be tested in the group or in the rest.
#' @param tie_correct Boolean. Correct the Wilcoxon variance for ties. `FALSE`
#' gives scanpy's default, with smaller absolute `z_scores`. `"lr"` refuses it.
#' @param modality String. One of `c("rna", "atac")`. `"atac"` tests the
#' features of the ATAC store of a `SingleCellsMultiModal`; on a
#' `SingleCellsAtac` both name its own store. Results are then keyed by
#' `feature_id`.
#' @param .verbose Boolean or integer. Controls verbosity and returns run times.
#' `FALSE` -> quiet, `TRUE` or `1L` -> normal verbosity, `2L` -> detailed
#' verbosity.
#'
#' @returns data.table with the DGE results from the test. `mean1` and `mean2`
#' are the mean normalised values of the two groups, zeros included.
#'
#' @export
#'
#' @examples
#' # one versus rest across the Leiden clusters
#' sc <- demo_single_cells()
#' sc <- find_clusters_sc(sc, res = 1.0)
#' res <- find_all_markers_sc(
#'   sc,
#'   column_of_interest = "leiden_clustering",
#'   .verbose = FALSE
#' )
#' head(res)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
find_all_markers_sc <- S7::new_generic(
  name = "find_all_markers_sc",
  dispatch_args = "object",
  fun = function(
    object,
    column_of_interest,
    method = NULL,
    alternative = c("greater", "less", "twosided"),
    min_prop = 0.05,
    tie_correct = TRUE,
    modality = c("rna", "atac"),
    .verbose = TRUE
  ) {
    S7::S7_dispatch()
  }
)

#' @method find_all_markers_sc ScOrScSubset
#'
#' @importFrom magrittr %>%
S7::method(find_all_markers_sc, ScOrScSubset) <- function(
  object,
  column_of_interest,
  method = NULL,
  alternative = c("greater", "less", "twosided"),
  min_prop = 0.05,
  tie_correct = TRUE,
  modality = c("rna", "atac"),
  .verbose = TRUE
) {
  alternative <- match.arg(alternative)
  modality <- match.arg(modality)
  store <- .de_store(object, modality)
  method <- .marker_method(store, method, tie_correct)

  # checks
  checkmate::assertTRUE(
    S7::S7_inherits(object, SingleCells) ||
      S7::S7_inherits(object, SingleCellsSubset)
  )
  checkmate::qassert(column_of_interest, "S1")
  checkmate::assertChoice(method, c("wilcox", "lr"))
  checkmate::assertChoice(alternative, c("twosided", "greater", "less"))
  checkmate::qassert(min_prop, "N1[0, 1]")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  obs_data <- object[[c("cell_id", column_of_interest)]][
    !is.na(get(column_of_interest))
  ]

  unique_groups <- unique(obs_data[[column_of_interest]])

  cell_groups <- purrr::map(unique_groups, \(grp) {
    get_cell_indices(
      x = object,
      cell_ids = obs_data[get(column_of_interest) == grp, cell_id],
      rust_index = TRUE
    )
  })

  dge_results <- switch(
    method,
    "wilcox" = rs_calculate_dge_one_vs_rest(
      f_path = store$genes,
      cell_groups = cell_groups,
      min_prop = min_prop,
      alternative = alternative,
      tie_correct = tie_correct,
      verbose = parse_verbosity(.verbose)
    ),
    "lr" = rs_calculate_dge_one_vs_rest_lr(
      f_path_cell = store$cells,
      f_path_gene = store$genes,
      cell_groups = cell_groups,
      min_prop = min_prop,
      alternative = alternative,
      verbose = parse_verbosity(.verbose)
    )
  )

  # Rust returns 0-indexed groups and genes
  dge_dt <- data.table::as.data.table(dge_results[c(
    "lfc",
    "prop1",
    "prop2",
    "mean1",
    "mean2",
    "z_scores",
    "p_values",
    "fdr"
  )])[,
    `:=`(
      gene_id = store$names[dge_results$gene_idx + 1L],
      grp = unique_groups[dge_results$group + 1L]
    )
  ]

  data.table::setcolorder(
    dge_dt,
    c(
      "grp",
      "gene_id",
      "lfc",
      "prop1",
      "prop2",
      "mean1",
      "mean2",
      "z_scores",
      "p_values",
      "fdr"
    )
  )
  data.table::setnames(dge_dt, "gene_id", store$id_col)

  return(dge_dt)
}

### find specific markers ------------------------------------------------------

#' Find markers that are specific to a cell group
#'
#' @description
#' This function scores one group of cells against every other group of a column
#' separately, instead of against all of them pooled together. That difference
#' matters for markers. A pooled test is dominated by whichever rival
#' contributes the most cells, so a gene that is high in the reference and just
#' as high in one small rival still comes out looking like a clean marker. Here
#' the gene has to hold up against every rival, and the per-gene summaries
#' (`min_auroc`, `median_auroc`, `min_rank`) tell you whether it does.
#'
#' Leave `reference_group` as `NULL` to run every group of the column as the
#' reference, or name one group to only get that arm. Either way, everything is
#' calculated in a single pass over the genes.
#'
#' The summaries rank on AUROC rather than the p-value on purpose. Group sizes
#' vary a lot in practice and p-values scale with the group sizes, so a large
#' rival would otherwise crowd out a small one regardless of effect size.
#'
#' @param object `SingleCells` or `SingleCellsSubset` class.
#' @param column_of_interest String. The column in the obs table holding the
#' groups, e.g. a cell type annotation or a clustering.
#' @param reference_group Optional string. The group to use as the reference. If
#' `NULL`, every group of `column_of_interest` is used as the reference in turn.
#' @param method Optional string. One of `c("wilcox", "lr")`: the Wilcoxon
#' rank sum test, or Seurat's logistic regression test (`LRDETest()`) with the
#' library size as the latent variable. `NULL` picks `"lr"` on ATAC data and
#' `"wilcox"` otherwise.
#' @param alternative String. Test alternative. One of
#' `c("twosided", "greater", "less")`. This function will default to
#' `"greater"`, i.e., genes upregulated in the reference group.
#' @param min_prop Numeric. The minimum proportion of cells that need to express
#' the gene in at least one of the groups. Applied once, globally, so every
#' comparison's FDR is calculated over the same gene set.
#' @param tie_correct Boolean. Correct the Wilcoxon variance for ties. `FALSE`
#' gives scanpy's default, with smaller absolute `z_scores`. `"lr"` refuses it.
#' @param modality String. One of `c("rna", "atac")`. `"atac"` tests the
#' features of the ATAC store of a `SingleCellsMultiModal`; on a
#' `SingleCellsAtac` both name its own store. Results are then keyed by
#' `feature_id`.
#' @param .verbose Boolean or integer. Controls verbosity and returns run times.
#' `FALSE` -> quiet, `TRUE` or `1L` -> normal verbosity, `2L` -> detailed
#' verbosity.
#'
#' @returns A `ScSpecificMarkers` class with the following elements
#' \itemize{
#'   \item summary - data.table. Per gene and reference group, the summaries
#'   across all rivals: `prop_ref`, `mean_ref`, `median_auroc`, `min_auroc`,
#'   `mean_auroc`, `max_auroc`, `worst_rival` (the rival achieving
#'   `min_auroc`), `min_rank` (best AUROC rank the gene reaches against any
#'   single rival), the Simes-combined p-value with its FDR, and the maximum
#'   p-value with its FDR.
#'   \item per_comparison - data.table. Per gene, reference group and rival, the
#'   underlying `auroc`, `lfc`, `prop_ref`, `prop_rival`, `mean_ref`,
#'   `mean_rival`, `z_scores`, `p_values` and `fdr`.
#'   \item params - List. The parameters the run used.
#' }
#'
#' @references Soneson and Robinson, Nat Methods, 2018; Lun, et al.,
#' F1000Research, 2016
#'
#' @export
#'
#' @examples
#' # markers that hold up against every rival cell type
#' sc <- demo_single_cells()
#' res <- find_specific_markers_sc(
#'   sc,
#'   column_of_interest = "cell_grp",
#'   .verbose = FALSE
#' )
#' head(res$summary)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
find_specific_markers_sc <- S7::new_generic(
  name = "find_specific_markers_sc",
  dispatch_args = "object",
  fun = function(
    object,
    column_of_interest,
    reference_group = NULL,
    method = NULL,
    alternative = c("greater", "less", "twosided"),
    min_prop = 0.05,
    tie_correct = TRUE,
    modality = c("rna", "atac"),
    .verbose = TRUE
  ) {
    S7::S7_dispatch()
  }
)

#' @method find_specific_markers_sc ScOrScSubset
S7::method(find_specific_markers_sc, ScOrScSubset) <- function(
  object,
  column_of_interest,
  reference_group = NULL,
  method = NULL,
  alternative = c("greater", "less", "twosided"),
  min_prop = 0.05,
  tie_correct = TRUE,
  modality = c("rna", "atac"),
  .verbose = TRUE
) {
  alternative <- match.arg(alternative)
  modality <- match.arg(modality)
  store <- .de_store(object, modality)
  method <- .marker_method(store, method, tie_correct)

  # checks
  checkmate::assertTRUE(
    S7::S7_inherits(object, SingleCells) ||
      S7::S7_inherits(object, SingleCellsSubset)
  )
  checkmate::qassert(column_of_interest, "S1")
  checkmate::qassert(reference_group, c("S1", "0"))
  checkmate::assertChoice(method, c("wilcox", "lr"))
  checkmate::assertChoice(alternative, c("twosided", "greater", "less"))
  checkmate::qassert(min_prop, "N1[0, 1]")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  .assert_group_by(object, column_of_interest)

  obs_data <- get_sc_obs(
    object,
    cols = c("cell_idx", column_of_interest),
    filtered = TRUE
  )

  grp_vec <- as.character(obs_data[[column_of_interest]])
  annotated <- !is.na(grp_vec)

  if (!all(annotated)) {
    warning(sprintf(
      "Dropping %i cell(s) with no '%s' annotation.",
      sum(!annotated),
      column_of_interest
    ))
  }

  # obs cell_idx is 1-based, Rust wants 0-based
  cell_groups <- split(
    as.integer(obs_data$cell_idx[annotated] - 1L),
    grp_vec[annotated]
  )

  if (length(cell_groups) < 2L) {
    stop(sprintf(
      "Column '%s' has fewer than two groups. Nothing to compare against.",
      column_of_interest
    ))
  }

  if (length(cell_groups) == 2L) {
    warning(
      paste(
        "Only two groups found. With a single rival this collapses to the",
        "pairwise case, see find_markers_sc()."
      )
    )
  }

  if (!is.null(reference_group)) {
    checkmate::assertChoice(reference_group, names(cell_groups))
  }

  grp_names <- names(cell_groups)

  ref_groups <- if (is.null(reference_group)) {
    grp_names
  } else {
    reference_group
  }

  rs_res <- switch(
    method,
    "wilcox" = rs_calculate_dge_one_vs_many(
      f_path = store$genes,
      cell_groups = unname(cell_groups),
      references = match(ref_groups, grp_names) - 1L,
      min_prop = min_prop,
      alternative = alternative,
      tie_correct = tie_correct,
      verbose = parse_verbosity(.verbose)
    ),
    "lr" = rs_calculate_dge_one_vs_many_lr(
      f_path_cell = store$cells,
      f_path_gene = store$genes,
      cell_groups = unname(cell_groups),
      references = match(ref_groups, grp_names) - 1L,
      min_prop = min_prop,
      alternative = alternative,
      verbose = parse_verbosity(.verbose)
    )
  )

  # early return if the proportion filter removed every gene
  if (!any(rs_res$genes_to_keep)) {
    warning(
      paste(
        "No gene passed the proportion filter for any group.",
        "Consider lowering min_prop. Returning NULL."
      )
    )
    return(NULL)
  }

  melted <- .melt_one_vs_many_res(
    rs_res = rs_res,
    gene_names = store$names,
    grp_names = grp_names
  )

  params <- list(
    method = method,
    alternative = alternative,
    min_prop = min_prop,
    tie_correct = tie_correct,
    column_of_interest = column_of_interest,
    reference_group = reference_group
  )

  new_sc_specific_markers(
    summary = melted$summary,
    per_comparison = melted$per_comparison,
    params = params
  )
}

## differential abundance ------------------------------------------------------

### miloR ----------------------------------------------------------------------

#' Generate an miloR abundance object for differential abundance testing
#'
#' @description
#' This function implements the miloR differential abundance testing on top
#' of the kNN graph. The general idea of the approach is to use the kNN graph
#' generated from the single cell data, generate representative neighbourhoods
#' and calculate differential abundances within these neighbourhoods. For
#' further details on the method, please refer to Dann, et al. This function
#' will take a `SingleCells` class, run the neighbourhood detection,
#' count the occurrences of a sample and return a `sc_miloR` class for
#' subsequent differential abundance testing and further annotations.
#'
#' @param object `SingleCells` class.
#' @param sample_id_col Character. The column in the obs table representing
#' the sample identifier to count.
#' @param embd_to_use Character. The embedding to use for the refinement
#' procedure. Please use the same here as you used to generate the neighbours!
#' Defaults to `"pca"`.
#' @param no_embd_to_use Optional integer. If you only want to use a subset of
#' the embedding.
#' @param miloR_params A list, please see [bixverse::params_sc_miloR()]. The
#' list has the following parameters:
#' \itemize{
#'   \item prop - Numeric. Proportion of cells to sample as neighbourhood
#'   indices. Must be in (0,1).
#'   \item k_refine - Integer. Number of neighbours to use for refinement.
#'   \item refinement_strategy - String. Strategy for refining sampled indices.
#'   One of `c("approximate", "bruteforce", "index")`.
#'   \item index_type - String. Type of kNN index to use. One of
#'   `c("nndescent", "hnsw", "annoy", "exhaustive")`.
#'   \item knn - List of kNN parameters. See [bixverse::params_knn_defaults()]
#'   for available parameters and their defaults.
#' }
#' @param order String. One of `c("first", "second")`. `"first"` is Milo: an
#' index cell and its neighbours. `"second"` is MiloDE: every cell within two
#' edges of the index cell. Bigger and more overlapping neighbourhoods, so more
#' cells per sample for [bixverse::de_nhoods_sc()]. The index cells are the
#' same.
#' @param seed Integer. Seed for reproducibility
#' @param .verbose Boolean or integer. Controls verbosity and returns run times.
#' `FALSE` -> quiet, `TRUE` or `1L` -> normal verbosity, `2L` -> detailed
#' verbosity.
#'
#' @returns A `miloR` class with the following elements:
#' \itemize{
#'   \item nhoods - Sparse matrix of cells x neighbourhoods.
#'   \item sample_counts - Matrix of neighbourhoods x samples with the cell
#'   counts per neighbourhood and sample.
#'   \item spatial_dist - Numeric. The kth nearest neighbour distance per
#'   neighbourhood index cell.
#'   \item nhood_overlap - The overlap between the neighbourhoods.
#'   \item cell_idx - Integer. 0-indexed store position of each cell.
#'   \item sample_codes - Integer. 0-indexed sample of each cell.
#'   \item params - List. The parameters used, plus the embedding and the
#'   index cells.
#' }
#'
#' @references Dann, et al., Nat Biotechnol, 2022; Missarova, et al., Genome
#' Biol, 2024
#'
#' @export
#'
#' @examples
#' # neighbourhood counts across six synthetic samples
#' sc <- demo_single_cells(
#'   syn_data_params = params_sc_synthetic_data(
#'     n_cells = 500L,
#'     n_genes = 50L,
#'     n_samples = 6L,
#'     sample_bias = "even"
#'   )
#' )
#' milo <- get_miloR_abundances_sc(
#'   sc,
#'   sample_id_col = "sample_id",
#'   miloR_params = params_sc_miloR(k_refine = 10L),
#'   .verbose = FALSE
#' )
#' dim(milo$sample_counts)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
get_miloR_abundances_sc <- S7::new_generic(
  name = "get_miloR_abundances_sc",
  dispatch_args = "object",
  fun = function(
    object,
    sample_id_col,
    embd_to_use = "pca",
    no_embd_to_use = NULL,
    miloR_params = params_sc_miloR(),
    order = c("first", "second"),
    seed = 42L,
    .verbose = TRUE
  ) {
    S7::S7_dispatch()
  }
)

#' @method get_miloR_abundances_sc SingleCells
#'
#' @export
S7::method(get_miloR_abundances_sc, SingleCells) <- function(
  object,
  sample_id_col,
  embd_to_use = "pca",
  no_embd_to_use = NULL,
  miloR_params = params_sc_miloR(),
  order = c("first", "second"),
  seed = 42L,
  .verbose = TRUE
) {
  order <- match.arg(order)

  # checks
  checkmate::assertChoice(order, c("first", "second"))
  checkmate::assertTRUE(S7::S7_inherits(object, SingleCells))
  checkmate::qassert(sample_id_col, "S1")
  assertScMiloR(miloR_params)
  checkmate::qassert(seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  # hard tier: the neighbourhood counts are aligned to the kept cells
  assert_sc_state(object, artefacts = c(embd_to_use, "knn"))

  samples <- unlist(object[[sample_id_col]], use.names = FALSE)

  # a cell with no sample label cannot be counted into any sample, and dropping
  # it silently would deflate the neighbourhood counts unevenly
  if (anyNA(samples)) {
    stop(sprintf(
      "Column '%s' holds %i missing value(s). Every cell needs a sample.",
      sample_id_col,
      sum(is.na(samples))
    ))
  }

  samples <- factor(samples, levels = sort(unique(samples), method = "radix"))

  embd <- get_embedding(x = object, embd_name = embd_to_use)

  if (!is.null(no_embd_to_use)) {
    to_take <- min(c(no_embd_to_use, ncol(embd)))
    embd <- embd[, 1:to_take, drop = FALSE]
  }

  knn_data <- get_knn_mat(object)

  # early return if no kNN graph was generated
  if (is.null(knn_data)) {
    warning(
      paste(
        "No kNN data could be found on the object.",
        "Please run find_neighbours_sc(). Returning NULL."
      )
    )
    return(NULL)
  }

  # check k_refine and dimensionality
  if (miloR_params$k_refine > ncol(embd)) {
    warning(
      paste(
        "You chose a k refinement larger than the number of features",
        "in the embedding. Will change to ncol(embd)."
      )
    )
    miloR_params[["k_refine"]] <- ncol(embd)
  }

  milor_res <- rs_make_milor_nhoods(
    embd = embd,
    knn_indices = knn_data,
    sample_ids = as.integer(samples) - 1L,
    n_samples = nlevels(samples),
    milor_params = miloR_params,
    order = order,
    seed = seed,
    verbose = parse_verbosity(.verbose)
  )

  nhoods <- Matrix::sparseMatrix(
    i = milor_res$nhoods_i + 1,
    j = milor_res$nhoods_j + 1,
    x = milor_res$nhoods_x,
    dims = c(milor_res$nrows, milor_res$ncols)
  )

  # Rust returns the full neighbourhoods x samples grid with explicit zeros,
  # so unlike the old table() this cannot come back ragged
  sample_counts <- milor_res$sample_counts
  dimnames(sample_counts) <- list(
    seq_len(nrow(sample_counts)),
    levels(samples)
  )

  params <- miloR_params
  params[["used_emb"]] <- embd_to_use
  params[["no_embd_to_use"]] <- no_embd_to_use
  params[["order"]] <- order
  params[["index_cell"]] <- milor_res$index_cell

  miloR_obj <- new_sc_miloR_res(
    nhoods = nhoods,
    sample_counts = sample_counts,
    spatial_dist = milor_res$kth_distances,
    nhood_overlap = milor_res$nhood_overlap,
    cell_idx = as.integer(get_cells_to_keep(object)),
    sample_codes = as.integer(samples) - 1L,
    params = params
  )

  miloR_obj
}

### miloR groups ---------------------------------------------------------------

#' Resolve gene identifiers to 0-indexed store positions
#'
#' @param object `SingleCells` class.
#' @param gene_ids Optional character vector. `NULL` for all genes.
#'
#' @returns Integer vector. An identifier the object does not have is an
#' error.
#'
#' @keywords internal
.milo_gene_idx <- function(object, gene_ids) {
  checkmate::qassert(gene_ids, c("0", "S+"))
  all_genes <- get_gene_names(object)
  if (is.null(gene_ids)) {
    return(seq_along(all_genes) - 1L)
  }
  checkmate::assertSubset(gene_ids, all_genes)
  checkmate::assertCharacter(gene_ids, unique = TRUE)
  match(gene_ids, all_genes) - 1L
}

#' Test one neighbourhood group
#'
#' @description The shared body of [bixverse::find_nhood_group_markers_sc()]
#' and [bixverse::test_nhood_group_dge_sc()].
#'
#' @param object `SingleCells` class.
#' @param milo_res `miloR` object after [bixverse::group_nhoods()].
#' @param group Integer. The group to test.
#' @param baseline Optional integer. The reference group.
#' @param design Optional model matrix. `NULL` runs the marker test.
#' @param gene_ids Optional character vector.
#' @param edger_params List. Includes the tested coefficient if there is a
#' `design`.
#' @param .verbose Boolean or integer.
#'
#' @returns A data.table, see [bixverse::run_edger_ql()].
#'
#' @keywords internal
.milo_group_dge <- function(
  object,
  milo_res,
  group,
  baseline,
  design,
  gene_ids,
  edger_params,
  .verbose
) {
  checkmate::assertTRUE(S7::S7_inherits(object, SingleCells))
  checkmate::assertClass(milo_res, "miloR")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  group_params <- milo_res$params$nhood_groups
  if (is.null(group_params)) {
    stop("No neighbourhood groups found. Run group_nhoods() first.")
  }
  groups <- unique(stats::na.omit(milo_res$nhoods_info$NhoodGroup))
  checkmate::qassert(group, "X1")
  checkmate::assertChoice(as.integer(group), groups)
  checkmate::qassert(baseline, c("0", "X1"))
  if (!is.null(baseline)) {
    checkmate::assertChoice(as.integer(baseline), setdiff(groups, group))
    baseline <- as.integer(baseline) - 1L
  }

  da <- .milo_da_stats(milo_res)
  gene_idx <- .milo_gene_idx(object, gene_ids)

  res <- rs_milo_group_dge(
    f_path_gene = get_rust_count_gene_f_path(object),
    nhoods = .milo_membership(milo_res),
    log_fc = da$log_fc,
    spatial_fdr = da$spatial_fdr,
    group_params = group_params,
    gene_indices = gene_idx,
    group = as.integer(group) - 1L,
    baseline = baseline,
    design = design,
    edger_params = edger_params,
    verbose = parse_verbosity(.verbose)
  )

  data.table::data.table(
    gene_id = get_gene_names(object)[gene_idx[res$features_to_keep] + 1L],
    log_fc = res$log_fc,
    log_cpm = res$log_cpm,
    f_stat = res$f_stat,
    p_value = res$p_values,
    fdr = res$fdr
  )
}

#' Find the markers of a neighbourhood group
#'
#' @description
#' miloR's `findNhoodGroupMarkers()`. Within each sample, the cells that only
#' `group` holds are summed against those of `baseline`, or of all other
#' groups, and edgeR's quasi-likelihood test runs with a fixed effect per
#' sample. That absorbs anything that varies between samples. Cells in more
#' than one group sit on neither side, and only samples with cells on both
#' sides count.
#'
#' The groups came from differential abundance on the same data, so treat the
#' p-values as exploratory.
#'
#' @param object `SingleCells` class. The one `milo_res` was built on.
#' @param milo_res `miloR` object after [bixverse::group_nhoods()].
#' @param group Integer. The `NhoodGroup` to test.
#' @param baseline Optional integer. The `NhoodGroup` to test against. `NULL`
#' pools all other groups.
#' @param gene_ids Optional character vector. The genes to test, which are also
#' what the library sizes are taken over. `NULL` for all.
#' @param edger_params A list, see [bixverse::params_edger_ql()].
#' @param .verbose Boolean or integer. Controls verbosity and returns run
#' times. `FALSE` -> quiet, `TRUE` or `1L` -> normal verbosity, `2L` ->
#' detailed verbosity.
#'
#' @returns A data.table with `gene_id`, `log_fc` (positive favours `group`),
#' `log_cpm`, `f_stat`, `p_value` and `fdr`.
#'
#' @references Dann, et al., Nat Biotechnol, 2022
#'
#' @export
#'
#' @examples
#' # markers of the first neighbourhood group
#' sc <- demo_single_cells(
#'   syn_data_params = params_sc_synthetic_data(
#'     n_cells = 500L,
#'     n_genes = 50L,
#'     n_samples = 6L,
#'     sample_bias = "very_uneven"
#'   )
#' )
#' design_df <- data.frame(
#'   grp = rep(c("a", "b"), each = 3),
#'   row.names = sprintf("sample_%i", 1:6)
#' )
#' milo <- get_miloR_abundances_sc(
#'   sc,
#'   sample_id_col = "sample_id",
#'   miloR_params = params_sc_miloR(k_refine = 10L),
#'   .verbose = FALSE
#' )
#' milo <- test_nhoods(milo, design = ~grp, design_df = design_df)
#' milo <- group_nhoods(milo)
#' res <- find_nhood_group_markers_sc(sc, milo, group = 1L, .verbose = FALSE)
#' head(res)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
find_nhood_group_markers_sc <- function(
  object,
  milo_res,
  group,
  baseline = NULL,
  gene_ids = NULL,
  edger_params = params_edger_ql(),
  .verbose = TRUE
) {
  # checks
  assertEdgeRQlParams(edger_params)

  .milo_group_dge(
    object = object,
    milo_res = milo_res,
    group = group,
    baseline = baseline,
    design = NULL,
    gene_ids = gene_ids,
    edger_params = edger_params,
    .verbose = .verbose
  )
}

#' Test differential expression within a neighbourhood group
#'
#' @description
#' Sums the cells of one neighbourhood group per sample and tests the design
#' with edgeR's quasi-likelihood chain. Samples without a cell in the group are
#' dropped. Put blocking terms into the design.
#'
#' The groups came from differential abundance on the same data, so treat the
#' p-values as exploratory.
#'
#' @param object `SingleCells` class. The one `milo_res` was built on.
#' @param milo_res `miloR` object after [bixverse::group_nhoods()].
#' @param group Integer. The `NhoodGroup` to test.
#' @param design Formula for the experimental design, e.g. `~ grps`.
#' @param design_df data.frame. One row per sample, with the sample names as
#' rownames.
#' @param coef Optional integer or character. See [bixverse::run_edger_ql()].
#' @param contrast Optional numeric vector or matrix. See
#' [bixverse::run_edger_ql()].
#' @param gene_ids Optional character vector. The genes to test, which are also
#' what the library sizes are taken over. `NULL` for all.
#' @param edger_params A list, see [bixverse::params_edger_ql()].
#' @param .verbose Boolean or integer. Controls verbosity and returns run
#' times. `FALSE` -> quiet, `TRUE` or `1L` -> normal verbosity, `2L` ->
#' detailed verbosity.
#'
#' @returns A data.table with `gene_id`, `log_fc`, `log_cpm`, `f_stat`,
#' `p_value` and `fdr`.
#'
#' @references Dann, et al., Nat Biotechnol, 2022
#'
#' @export
#'
#' @examples
#' # condition effect within the first neighbourhood group
#' sc <- demo_single_cells(
#'   syn_data_params = params_sc_synthetic_data(
#'     n_cells = 500L,
#'     n_genes = 50L,
#'     n_samples = 6L,
#'     sample_bias = "very_uneven"
#'   )
#' )
#' design_df <- data.frame(
#'   grp = rep(c("a", "b"), each = 3),
#'   row.names = sprintf("sample_%i", 1:6)
#' )
#' milo <- get_miloR_abundances_sc(
#'   sc,
#'   sample_id_col = "sample_id",
#'   miloR_params = params_sc_miloR(k_refine = 10L),
#'   .verbose = FALSE
#' )
#' milo <- test_nhoods(milo, design = ~grp, design_df = design_df)
#' milo <- group_nhoods(milo)
#' res <- test_nhood_group_dge_sc(
#'   sc,
#'   milo,
#'   group = 1L,
#'   design = ~grp,
#'   design_df = design_df,
#'   .verbose = FALSE
#' )
#' head(res)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
test_nhood_group_dge_sc <- function(
  object,
  milo_res,
  group,
  design,
  design_df,
  coef = NULL,
  contrast = NULL,
  gene_ids = NULL,
  edger_params = params_edger_ql(),
  .verbose = TRUE
) {
  # checks
  assertEdgeRQlParams(edger_params)

  mm <- .milo_design(milo_res, design = design, design_df = design_df)
  tested <- .resolve_tested(design = mm, coef = coef, contrast = contrast)

  .milo_group_dge(
    object = object,
    milo_res = milo_res,
    group = group,
    baseline = NULL,
    design = mm,
    gene_ids = gene_ids,
    edger_params = c(edger_params, tested),
    .verbose = .verbose
  )
}

### miloDE ---------------------------------------------------------------------

#' Run MiloDE differential expression within each neighbourhood
#'
#' @description
#' For every neighbourhood the cells are summed per sample, samples with fewer
#' than `min_cells_per_sample` cells are dropped, and edgeR's quasi-likelihood
#' test runs on what is left. Every gene gets an FDR within its neighbourhood
#' and a spatial FDR over the neighbourhoods that tested it.
#'
#' Build the neighbourhoods with `order = "second"` and thin them with
#' [bixverse::filter_nhoods()] first, as MiloDE does. The fits run one
#' neighbourhood at a time, so hand over `gene_ids` on large data.
#'
#' @param object `SingleCells` class. The one `milo_res` was built on.
#' @param milo_res `miloR` object, see [bixverse::get_miloR_abundances_sc()].
#' @param design Formula for the experimental design, e.g. `~ grps`.
#' @param design_df data.frame. One row per sample, with the sample names as
#' rownames.
#' @param nhoods Optional integer. The `Nhood` indices to test, e.g. from
#' [bixverse::filter_nhoods()]. `NULL` for all.
#' @param coef Optional integer or character. See [bixverse::run_edger_ql()].
#' @param contrast Optional numeric vector or matrix. See
#' [bixverse::run_edger_ql()].
#' @param gene_ids Optional character vector. The genes to test, which are also
#' what the library sizes are taken over. `NULL` for all.
#' @param min_cells_per_sample Integer. Cells a sample needs in a neighbourhood
#' to stay in its fit.
#' @param min_count Numeric. Minimum count for `filterByExpr()`, which treats
#' every sample as its own group here. `0` turns the filter off.
#' @param edger_params A list, see [bixverse::params_edger_ql()]. Its `filter`
#' and `min_mean` apply on top of `min_count`.
#'
#' @returns A list with two data.tables:
#' \itemize{
#'   \item results - One row per neighbourhood and tested gene, with `Nhood`,
#'   `gene_id`, `logFC`, `F`, `PValue`, `FDR` and `SpatialFDR`.
#'   \item nhoods - One row per requested neighbourhood, with `Nhood`,
#'   `status` and `n_samples`. `status` says why a neighbourhood has no
#'   results: one of `c("tested", "empty", "insufficient_samples",
#'   "rank_deficient", "zero_library", "no_genes")`.
#' }
#'
#' @references Missarova, et al., Genome Biol, 2024
#'
#' @export
#'
#' @examples
#' # expression changes in second order neighbourhoods
#' sc <- demo_single_cells(
#'   syn_data_params = params_sc_synthetic_data(
#'     n_cells = 500L,
#'     n_genes = 50L,
#'     n_samples = 6L,
#'     sample_bias = "very_uneven"
#'   )
#' )
#' design_df <- data.frame(
#'   grp = rep(c("a", "b"), each = 3),
#'   row.names = sprintf("sample_%i", 1:6)
#' )
#' milo <- get_miloR_abundances_sc(
#'   sc,
#'   sample_id_col = "sample_id",
#'   miloR_params = params_sc_miloR(k_refine = 10L),
#'   order = "second",
#'   .verbose = FALSE
#' )
#' res <- de_nhoods_sc(
#'   sc,
#'   milo,
#'   design = ~grp,
#'   design_df = design_df,
#'   nhoods = filter_nhoods(milo)
#' )
#' head(res$results)
#' res$nhoods
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
de_nhoods_sc <- function(
  object,
  milo_res,
  design,
  design_df,
  nhoods = NULL,
  coef = NULL,
  contrast = NULL,
  gene_ids = NULL,
  min_cells_per_sample = 3L,
  min_count = 3,
  edger_params = params_edger_ql(robust = TRUE)
) {
  # checks
  checkmate::assertTRUE(S7::S7_inherits(object, SingleCells))
  checkmate::assertClass(milo_res, "miloR")
  checkmate::assertIntegerish(
    nhoods,
    lower = 1L,
    upper = ncol(milo_res$nhoods),
    any.missing = FALSE,
    unique = TRUE,
    min.len = 1L,
    null.ok = TRUE
  )
  checkmate::qassert(min_cells_per_sample, "I1[1,)")
  checkmate::qassert(min_count, "N1[0,)")
  assertEdgeRQlParams(edger_params)

  mm <- .milo_design(milo_res, design = design, design_df = design_df)
  tested <- .resolve_tested(design = mm, coef = coef, contrast = contrast)

  res <- rs_milo_de(
    f_path_cell = get_rust_count_cell_f_path(object),
    nhoods = .milo_membership(milo_res),
    selected = if (is.null(nhoods)) NULL else as.integer(nhoods) - 1L,
    gene_indices = .milo_gene_idx(object, gene_ids),
    design = mm,
    milo_de_params = c(
      edger_params,
      tested,
      list(
        min_cells_per_sample = min_cells_per_sample,
        min_count = min_count
      )
    )
  )

  list(
    results = data.table::data.table(
      Nhood = res$gene_nhood + 1L,
      gene_id = get_gene_names(object)[res$gene + 1L],
      logFC = res$log_fc,
      F = res$f_stat,
      PValue = res$p_values,
      FDR = res$fdr,
      SpatialFDR = res$spatial_fdr
    ),
    nhoods = data.table::data.table(
      Nhood = res$nhood + 1L,
      status = res$status,
      n_samples = res$n_samples
    )
  )
}

### proportions ----------------------------------------------------------------

#' Test cell population proportions between samples
#'
#' @description
#' edgeR's quasi-binomial test: per sample, the cells of each population out of
#' all its cells, with the samples as replicates. Nothing is normalised, the
#' totals are the binomial weights. Proportions are compositional: when one
#' population grows the others shrink, so a hit is relative to the total of the
#' sample.
#'
#' @param object `SingleCells` or `SingleCellsSubset` class.
#' @param sample_col String. The obs column with the sample per cell.
#' @param group_col String. The obs column with the population per cell.
#' @param design Formula for the experimental design, e.g. `~ grps`.
#' @param design_df Optional data.frame. One row per sample, with the sample
#' names as rownames. `NULL` takes the design columns from the obs table, where
#' they have to be constant within a sample.
#' @param denominator_col Optional string. Column with the total per sample,
#' e.g. all cells before QC. Looked up in `design_df` first, then in the obs
#' table. `NULL` uses the cells counted.
#' @param coef Optional integer or character. See [bixverse::run_edger_ql()].
#' @param contrast Optional numeric vector or matrix. See
#' [bixverse::run_edger_ql()].
#' @param binomial_params A list, see [bixverse::params_edger_binomial()]. The
#' list has the following parameters:
#' \itemize{
#'   \item lor - Numeric. Log2 odds ratio threshold to test against.
#'   \item upshot - Boolean. UPSHOT rather than TREAT under a threshold.
#'   \item robust - Boolean. Robust empirical Bayes squeezing.
#'   \item prior_count - Numeric. Shrinks the reported log odds ratios.
#' }
#'
#' @returns A data.table with one row per population: `group`, `log_or` (log2
#' odds ratio, or `log_or_1`, `log_or_2`, ... if several coefficients are
#' tested), `prop` (the pooled proportion), `f_stat`, `p_value` and `fdr`.
#'
#' @references McCarthy and Smyth, Bioinformatics, 2009
#'
#' @export
#'
#' @examples
#' # cell type proportions between two groups of samples
#' sc <- demo_single_cells(
#'   syn_data_params = params_sc_synthetic_data(
#'     n_cells = 500L,
#'     n_genes = 50L,
#'     n_samples = 6L,
#'     sample_bias = "very_uneven"
#'   )
#' )
#' design_df <- data.frame(
#'   grp = rep(c("a", "b"), each = 3),
#'   row.names = sprintf("sample_%i", 1:6)
#' )
#' test_proportions_sc(
#'   sc,
#'   sample_col = "sample_id",
#'   group_col = "cell_grp",
#'   design = ~grp,
#'   design_df = design_df
#' )
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
test_proportions_sc <- function(
  object,
  sample_col,
  group_col,
  design,
  design_df = NULL,
  denominator_col = NULL,
  coef = NULL,
  contrast = NULL,
  binomial_params = params_edger_binomial()
) {
  # checks
  checkmate::assertTRUE(
    S7::S7_inherits(object, SingleCells) ||
      S7::S7_inherits(object, SingleCellsSubset)
  )
  checkmate::qassert(sample_col, "S1")
  checkmate::qassert(group_col, "S1")
  checkmate::assertFormula(design)
  checkmate::assertDataFrame(design_df, row.names = "named", null.ok = TRUE)
  checkmate::qassert(denominator_col, c("0", "S1"))
  assertEdgeRBinomialParams(binomial_params)

  from_obs <- if (is.null(design_df)) all.vars(design) else character()
  if (!is.null(denominator_col) && !denominator_col %in% names(design_df)) {
    from_obs <- union(from_obs, denominator_col)
  }

  obs <- object[[unique(c(sample_col, group_col, from_obs))]]
  if (anyNA(obs[[sample_col]]) || anyNA(obs[[group_col]])) {
    stop("`sample_col` and `group_col` cannot hold missing values.")
  }
  sample_ids <- as.character(obs[[sample_col]])
  group_ids <- as.character(obs[[group_col]])
  samples <- sort(unique(sample_ids), method = "radix")
  groups <- sort(unique(group_ids), method = "radix")
  if (length(groups) < 2L && is.null(denominator_col)) {
    stop(sprintf(
      "`%s` has one group, so its proportion is 1. Provide `denominator_col`.",
      group_col
    ))
  }

  counts <- matrix(
    as.numeric(table(
      factor(group_ids, levels = groups),
      factor(sample_ids, levels = samples)
    )),
    nrow = length(groups)
  )

  # one row per sample, in the order of `samples`
  varying <- purrr::keep(from_obs, \(col) {
    nrow(unique(data.table::data.table(sample_ids, obs[[col]]))) >
      length(samples)
  })
  if (length(varying) > 0) {
    stop(sprintf(
      "%s: not constant within a sample.",
      paste(varying, collapse = ", ")
    ))
  }
  sample_df <- as.data.frame(obs)[
    match(samples, sample_ids),
    from_obs,
    drop = FALSE
  ]
  rownames(sample_df) <- samples
  if (!is.null(design_df)) {
    missing_samples <- setdiff(samples, rownames(design_df))
    if (length(missing_samples) > 0) {
      stop(sprintf(
        "Samples missing from `design_df`: %s.",
        paste(missing_samples, collapse = ", ")
      ))
    }
    design_df <- as.data.frame(design_df)[samples, , drop = FALSE]
    sample_df[names(design_df)] <- design_df
  }

  # samples dropped from `design_df` can leave factor levels behind
  mm <- stats::model.matrix(design, data = droplevels(sample_df))
  if (nrow(mm) != length(samples)) {
    stop("The design has missing values.")
  }

  total <- if (is.null(denominator_col)) {
    colSums(counts)
  } else {
    as.numeric(sample_df[[denominator_col]])
  }
  if (anyNA(total) || any(total < colSums(counts))) {
    stop("The denominator is missing or below the cells counted for a sample.")
  }

  # every population shares the sample totals, so there is no abundance to
  # trend the dispersion on
  res <- rs_edger_binomial(
    successes = counts,
    failures = rep(total, each = nrow(counts)) - counts,
    design = mm,
    binomial_params = c(
      binomial_params,
      list(abundance_trend = FALSE),
      .resolve_tested(design = mm, coef = coef, contrast = contrast)
    )
  )

  log_or <- data.table::as.data.table(res$log_or)
  data.table::setnames(
    log_or,
    if (ncol(log_or) == 1L) "log_or" else paste0("log_or_", seq_along(log_or))
  )

  cbind(
    data.table::data.table(group = groups),
    log_or,
    data.table::data.table(
      prop = res$prop,
      f_stat = res$f_stat,
      p_value = res$p_values,
      fdr = res$fdr
    )
  )
}

### meld -----------------------------------------------------------------------

#' Run MELD signal smoothing for differential abundance estimation
#'
#' @description
#' This function implements MELD  for estimating sample-associated density on a
#' cell manifold. The general idea is to smooth a binary sample indicator matrix
#' over the kNN graph via spectral filtering, yielding per-cell likelihood
#' estimates for each sample condition. For further details on the method,
#' please refer to Burkhardt, et al. This function will take a `SingleCells`
#' class and return the smoothed density estimates per cell and condition.
#'
#' @param object `SingleCells` class.
#' @param sample_id_col Character. The column in the obs table representing
#' the sample identifier.
#' @param embd_to_use Character. The embedding to use for kNN graph
#' construction. Please use the same here as you used to generate the
#' neighbours. Defaults to `"pca"`.
#' @param no_embd_to_use Optional integer. If you only want to use a subset of
#' the embedding dimensions.
#' @param meld_params A list, please see [bixverse::params_meld()]. The list
#' has the following parameters:
#' \itemize{
#'   \item beta - Numeric. Smoothing strength; larger values produce smoother
#'   densities.
#'   \item offset - Numeric. Shift of the filter centre in the rescaled
#'   spectrum. Must be in `[0, 1]`.
#'   \item order - Numeric. Filter falloff sharpness; larger values approach a
#'   square low-pass.
#'   \item filter - Character. Filter family. One of `c("heat", "laplacian")`.
#'   \item chebyshev_order - Integer. Number of Chebyshev coefficients. Must
#'   be >= 2.
#'   \item lap_type - Character. Type of Laplacian. One of
#'   `c("combinatorial", "normalised")`.
#'   \item normalise_indicators - Logical. If `TRUE`, indicator columns are
#'   divided by their column sum before filtering.
#'   \item knn - List of kNN parameters. See [bixverse::params_knn_defaults()]
#'   for available parameters and their defaults.
#' }
#' @param seed Integer. Seed for reproducibility.
#' @param .verbose Boolean or integer. Controls verbosity and returns run
#' times. `FALSE` -> quiet, `TRUE` or `1L` -> normal verbosity, `2L` ->
#' detailed verbosity.
#'
#' @returns A list with:
#' \itemize{
#'  \item raw_scores - The raw MELD scores
#'  \item norm_scores - Negative values were clamped to 0 and the rows L1
#'  normalised. This yields probability-like values.
#' }
#'
#' @references Burkhardt, et al. Nat. Biotechnol., 2021.
#'
#' @export
#'
#' @examples
#' # per cell sample likelihoods over the kNN graph
#' sc <- demo_single_cells(
#'   syn_data_params = params_sc_synthetic_data(
#'     n_cells = 500L,
#'     n_genes = 50L,
#'     n_samples = 6L,
#'     sample_bias = "even"
#'   )
#' )
#' res <- meld_sc(sc, sample_id_col = "sample_id", .verbose = FALSE)
#' head(res$norm_scores[, 1:3])
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
meld_sc <- S7::new_generic(
  name = "meld_sc",
  dispatch_args = "object",
  fun = function(
    object,
    sample_id_col,
    embd_to_use = "pca",
    no_embd_to_use = NULL,
    meld_params = params_meld(),
    seed = 42L,
    .verbose = TRUE
  ) {
    S7::S7_dispatch()
  }
)

#' @method meld_sc SingleCells
#'
#' @export
#'
#' @importFrom zeallot %<-%
#' @importFrom magrittr %>%
S7::method(meld_sc, SingleCells) <- function(
  object,
  sample_id_col,
  embd_to_use = "pca",
  no_embd_to_use = NULL,
  meld_params = params_meld(),
  seed = 42L,
  .verbose = TRUE
) {
  # checks
  checkmate::assertTRUE(S7::S7_inherits(object, SingleCells))
  checkmate::qassert(sample_id_col, "S1")
  assertMeldParams(meld_params)
  checkmate::qassert(seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  # hard tier: the densities are returned per kept cell
  assert_sc_state(object, artefacts = c(embd_to_use, "knn"))

  sample_vals <- unlist(object[[sample_id_col]], use.names = FALSE)
  sample_codes <- .group_codes(sample_vals, sample_id_col)
  sample_levels <- sort(unique(as.character(sample_vals)), method = "radix")

  embd <- get_embedding(x = object, embd_name = embd_to_use)

  if (!is.null(no_embd_to_use)) {
    to_take <- min(c(no_embd_to_use, ncol(embd)))
    embd <- embd[, 1:to_take, drop = FALSE]
  }

  knn_data <- get_knn_obj(object)

  if (is.null(knn_data)) {
    warning(paste(
      "No kNN data could be found on the object. Run find_neighbours_sc()",
      "first. Returning NULL."
    ))
    return(NULL)
  }

  # rs_meld_sc takes 1-based labels
  meld_res <- rs_meld_sc(
    embd = embd,
    knn_data = knn_data,
    meld_params = meld_params,
    labels = sample_codes + 1L,
    n_labels = length(sample_levels),
    seed = seed,
    verbose = parse_verbosity(.verbose)
  )

  colnames(meld_res$raw_scores) <- colnames(meld_res$norm_scores) <-
    sample_levels
  rownames(meld_res$raw_scores) <- rownames(
    meld_res$norm_scores
  ) <- get_cell_names(object, filtered = TRUE)

  meld_res
}

### NEBULA ---------------------------------------------------------------------

#' Run NEBULA on single cells
#'
#' @description
#' Fits NEBULA's negative binomial gamma mixed model, which is the test to
#' reach for when the cells are not independent because they came from a
#' handful of donors. The variance is split into a subject-level random effect
#' and a cell-level overdispersion, so the donor structure is modelled rather
#' than ignored, and the nominal false discovery rate holds.
#'
#' The design is a formula evaluated against the obs table, so anything in
#' there can go into the model. Cells with a missing design or subject value
#' are dropped with a warning.
#'
#' Genes are streamed and fitted in batches, which is exact: NEBULA is
#' gene-independent. A fit is milliseconds to seconds per gene though, so
#' running it over the full gene axis is rarely what you want. Restrict
#' `genes_to_use` to the highly variable genes or a candidate set.
#'
#' @param object `SingleCells` or `SingleCellsSubset` class.
#' @param subject_col String. The column in the obs table holding the subject
#' (donor) identifier. This is what the random effect is over. Not the same
#' thing as a sample or a batch, unless they happen to coincide.
#' @param design Formula. The experimental design, evaluated against the obs
#' table, e.g. `~ condition` or `~ condition + age`. Include the intercept.
#' @param coef Optional integer or character. Which coefficient of the design
#' the Wald test reports, as a 1-based column position or a column name.
#' Defaults to the last column.
#' @param contrast Optional numeric vector. One weight per design column.
#' Mutually exclusive with `coef`.
#' @param genes_to_use Optional character vector. The genes to fit. Defaults to
#' every gene in the object, which is usually too many.
#' @param cells_to_use Optional character vector. Names of the cells to fit,
#' e.g. one cell type or one condition. Defaults to every cell that passed
#' quality control. Cells that cannot be matched are dropped with a warning.
#' @param offset Optional numeric vector. Strictly positive scaling factor per
#' cell, aligned to the cells that survive the design. Defaults to `NULL`,
#' which uses the library sizes.
#' @param nebula_params A list, see [bixverse::params_nebula()]. The list has
#' the following parameters:
#' \itemize{
#'   \item nebula_method - String. One of `c("ln", "hl")`.
#'   \item min_sigma, max_sigma - Numeric. Bounds on the subject-level
#'   overdispersion.
#'   \item min_phi, max_phi - Numeric. Bounds on the cell-level overdispersion.
#'   \item cutoff_cell - Numeric. When to refit both overdispersions.
#'   \item kappa - Numeric. When to trust the stage-one subject overdispersion.
#'   \item cpc - Numeric. Minimum mean count per cell for a gene to be tested.
#'   \item mincp - Integer. Minimum number of cells expressing a gene.
#'   \item min_subjects - Integer. Minimum number of subjects whose own mean
#'   count per cell clears `cpc`. `0` switches the check off.
#'   \item reml - Boolean. Restricted maximum likelihood.
#'   \item eps - Numeric. Optimiser stopping tolerance.
#'   \item gene_batch_size - Integer. Genes read and fitted per batch.
#'   \item shrink_dispersion - Boolean. Empirical Bayes shrinkage of the
#'   cell-level overdispersions.
#' }
#' @param .verbose Boolean or integer. Controls verbosity and returns run
#' times. `FALSE` -> quiet, `TRUE` or `1L` -> normal verbosity, `2L` ->
#' detailed verbosity.
#'
#' @returns A `ScNebula` class, see `new_sc_nebula_res()`, with
#' \itemize{
#'   \item results - data.table. One row per gene that survived NEBULA's
#'   expression filter, with the Wald test and both overdispersions.
#'   \item coefficients - Numeric matrix of genes x coefficients.
#'   \item se - Numeric matrix of genes x coefficients.
#'   \item params - List. The parameters the run used.
#' }
#'
#' @references He, et al., Commun Biol, 2021
#'
#' @export
#'
#' @examples
#' # mixed model DGE with the sample as the random effect
#' sc <- demo_single_cells(
#'   syn_data_params = params_sc_synthetic_data(
#'     n_cells = 500L,
#'     n_genes = 50L,
#'     n_samples = 6L,
#'     sample_bias = "even"
#'   )
#' )
#' obs <- get_sc_obs(sc)
#' ctr <- sprintf("sample_%i", 1:3)
#' condition <- ifelse(obs$sample_id %in% ctr, "ctr", "trt")
#' sc <- set_sc_new_obs_col(sc, col_name = "condition", new_data = condition)
#' res <- nebula_sc(
#'   sc,
#'   subject_col = "sample_id",
#'   design = ~condition,
#'   .verbose = FALSE
#' )
#' head(res$results)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
nebula_sc <- S7::new_generic(
  name = "nebula_sc",
  dispatch_args = "object",
  fun = function(
    object,
    subject_col,
    design,
    coef = NULL,
    contrast = NULL,
    genes_to_use = NULL,
    cells_to_use = NULL,
    offset = NULL,
    nebula_params = params_nebula(),
    .verbose = TRUE
  ) {
    S7::S7_dispatch()
  }
)

#' @method nebula_sc ScOrScSubset
S7::method(nebula_sc, ScOrScSubset) <- function(
  object,
  subject_col,
  design,
  coef = NULL,
  contrast = NULL,
  genes_to_use = NULL,
  cells_to_use = NULL,
  offset = NULL,
  nebula_params = params_nebula(),
  .verbose = TRUE
) {
  # checks
  checkmate::assertTRUE(
    S7::S7_inherits(object, SingleCells) ||
      S7::S7_inherits(object, SingleCellsSubset)
  )
  checkmate::qassert(subject_col, "S1")
  checkmate::assertFormula(design)
  checkmate::qassert(genes_to_use, c("0", "S+"))
  checkmate::qassert(cells_to_use, c("0", "S+"))
  checkmate::qassert(offset, c("0", "N+"))
  assertNebulaParams(nebula_params)
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  obs <- get_sc_obs(
    object,
    cols = unique(c("cell_idx", "cell_id", subject_col, all.vars(design))),
    filtered = TRUE
  )

  if (!is.null(cells_to_use)) {
    obs <- .nebula_select_rows(obs, id_col = "cell_id", ids = cells_to_use)
  }

  inputs <- .nebula_design(
    obs = obs,
    design = design,
    subject_col = subject_col
  )
  tested <- .resolve_tested_sc(
    design = inputs$design_mat,
    coef = coef,
    contrast = contrast
  )

  # obs cell_idx is 1-based, Rust wants 0-based global positions
  cells_to_keep <- as.integer(inputs$obs$cell_idx - 1L)

  if (!is.null(offset)) {
    checkmate::assertNumeric(
      offset,
      len = length(cells_to_keep),
      lower = .Machine$double.eps,
      any.missing = FALSE
    )
  }

  # Rust wants one subject label per cell in the store, not per selected cell.
  # Unselected positions are never read, so they can stay at zero.
  #
  # The count has to come off the store rather than the obs table: a subset
  # shares its parent's counts file and carries only its own rows, with
  # `cell_idx` still in the parent's index space.
  n_cells_total <- get_sc_rust_ptr(object)$get_shape()[1]
  subject_ids <- integer(n_cells_total)
  subject_ids[inputs$obs$cell_idx] <- as.integer(inputs$subject_fct) - 1L

  gene_indices <- if (is.null(genes_to_use)) {
    seq_along(get_gene_names(object)) - 1L
  } else {
    get_gene_indices(x = object, gene_ids = genes_to_use, rust_index = TRUE)
  }

  res <- rs_nebula_sc(
    f_path_genes = get_rust_count_gene_f_path(object),
    f_path_cells = get_rust_count_cell_f_path(object),
    cells_to_keep = cells_to_keep,
    gene_indices = as.integer(gene_indices),
    subject_ids = subject_ids,
    design = inputs$design_mat,
    offset = offset,
    nebula_params = c(nebula_params, tested),
    verbose = parse_verbosity(.verbose)
  )

  params <- list(
    subject_col = subject_col,
    design = deparse1(design),
    tested = if (is.null(tested$coef)) {
      "contrast"
    } else {
      colnames(inputs$design_mat)[tested$coef + 1L]
    },
    n_cells = length(cells_to_keep),
    n_subjects = nlevels(inputs$subject_fct),
    n_genes_requested = length(gene_indices),
    nebula_params = nebula_params
  )

  .nebula_res_to_class(
    res = res,
    gene_names = get_gene_names(object),
    design_mat = inputs$design_mat,
    params = params
  )
}
