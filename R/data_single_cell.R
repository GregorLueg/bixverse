# single cell synthetic data ---------------------------------------------------

## data generation -------------------------------------------------------------

### rna ------------------------------------------------------------------------

#' Single cell test data
#'
#' @description
#' This function generates synthetic data for single cell test purposes. These
#' data can be used for testing functionality of various single cell functions.
#'
#' @param syn_data_params List. Contains the parameters for the generation of
#' synthetic data, see: [bixverse::params_sc_synthetic_data()]. Has the
#' following elements:
#' \itemize{
#'   \item n_cells - Integer. Number of cells.
#'   \item n_genes - Integer. Number of genes.
#'   \item marker_genes - List. A nested list that indicates which gene indices
#'   are markers for which cell.
#'   \item n_batches - Integer. Number of batches.
#'   \item batch_effect_strength - String. Indicates the strength of the batch
#'   effect to add.
#' }
#' @param seed Integer. The seed for the generation of the seed data.
#'
#' @returns List with the following items
#' \itemize{
#'   \item counts - dgRMatrix with cells x genes.
#'   \item obs - data.table that contains the cell information.
#'   \item var - data.table that contains the var information.
#' }
#'
#' @export
#'
#' @examples
#' # a small synthetic experiment with three planted cell types
#' data <- generate_single_cell_test_data(
#'   syn_data_params = params_sc_synthetic_data(n_cells = 200L, n_genes = 40L)
#' )
#' dim(data$counts)
#' head(data$obs, 3)
generate_single_cell_test_data <- function(
  syn_data_params = params_sc_synthetic_data(),
  seed = 42L
) {
  # checks
  assertScSyntheticDataParams(syn_data_params)
  checkmate::qassert(seed, "I1")

  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop(
      "Package 'Matrix' needed for this function to work. Please install it.",
      call. = FALSE
    )
  }

  data <- with(
    syn_data_params,
    rs_synthetic_sc_data_with_cell_types(
      n_cells = n_cells,
      n_genes = n_genes,
      n_batches = n_batches,
      n_samples = n_samples,
      cell_configs = marker_genes,
      batch_effect_strength = batch_effect_strength,
      sample_bias = sample_bias,
      seed = seed
    )
  )

  counts <- with(
    syn_data_params,
    new(
      "dgRMatrix",
      p = as.integer(data$indptr),
      x = as.numeric(data$data),
      j = as.integer(data$indices),
      Dim = as.integer(c(n_cells, n_genes))
    )
  )

  n_digits <- nchar(as.character(syn_data_params$n_cells))
  format_str <- sprintf("cell_%%0%dd", n_digits)
  rownames(counts) <- sprintf(
    format_str,
    1:syn_data_params$n_cells
  )

  obs <- data.table(
    cell_id = sprintf(
      format_str,
      1:syn_data_params$n_cells
    ),
    cell_grp = sprintf("cell_type_%i", data$cell_type_indices + 1),
    batch_index = data$batch_indices + 1
  )

  if (!is.null(data$sample_indices)) {
    obs[, sample_id := sprintf("sample_%i", data$sample_indices + 1)]
  }

  n_digits <- nchar(as.character(syn_data_params$n_genes))
  format_str <- sprintf("gene_%%0%dd", n_digits)
  format_str_2 <- sprintf("ens_%%0%dd", n_digits)
  colnames(counts) <- sprintf(
    format_str,
    1:syn_data_params$n_genes
  )

  var <- data.table(
    gene_id = sprintf(
      format_str,
      1:syn_data_params$n_genes
    ),
    ensembl_id = sprintf(
      format_str_2,
      1:syn_data_params$n_genes
    )
  )

  res <- list(
    counts = counts,
    obs = obs,
    var = var
  )

  res
}

### dialogue -------------------------------------------------------------------

#' Single cell test data with a planted multicellular programme
#'
#' @description
#' Generates synthetic data DIALOGUE should be able to solve. Every cell type
#' gets its own noise and its own sample-level nuisance factors; only the first
#' feature column and the planted genes carry a shared per-sample latent, so
#' anything found beyond that is spurious.
#'
#' @details
#' Same generator the Rust integration tests use, so the planted structure
#' cannot drift between the two suites. What differs is the scale: R takes the
#' raw count layer and lets the normal ingestion path log-normalise it, where
#' the Rust tests feed the planted layer straight in.
#'
#' Cells are laid out contiguously by cell type and, within a cell type, by
#' sample, so every cell type sees every sample. That is the easy case for the
#' method and is what a fixture should be.
#'
#' @param syn_data_params List. Contains the parameters for the generation of
#' the synthetic data, see: [bixverse::params_sc_synthetic_dialogue()].
#' @param seed Integer. The seed for the generation of the synthetic data.
#'
#' @returns List with the following items
#' \itemize{
#'   \item counts - dgRMatrix with cells x genes of raw counts.
#'   \item obs - data.table with `cell_id`, `cell_grp`, `sample_id` and
#'   `cell_quality`. The last is pure noise, independent of the planted
#'   programme: hand it to `dialogue_sc(quality_col = "cell_quality")` so the
#'   covariate does not carry the signal you are trying to find.
#'   \item var - data.table with the gene information.
#'   \item features - Named list of numeric matrices, one per cell type, with
#'   the cell identifiers as row names. Hand this straight to
#'   [bixverse::dialogue_sc()].
#'   \item latent - Numeric vector. The per-sample latent the planted
#'   programme follows, named by sample.
#'   \item planted - Named list of character vectors. The planted gene
#'   identifiers per cell type.
#' }
#'
#' @references Jerby-Arnon & Regev, Nature Biotechnology, 2022
#'
#' @export
#'
#' @examples
#' # synthetic data with a multicellular programme planted across samples
#' data <- generate_dialogue_test_data()
#' names(data$features)
#' head(data$planted[[1]])
generate_dialogue_test_data <- function(
  syn_data_params = params_sc_synthetic_dialogue(),
  seed = 42L
) {
  # checks
  assertScSyntheticDialogueParams(syn_data_params)
  checkmate::qassert(seed, "I1")

  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop(
      "Package 'Matrix' needed for this function to work. Please install it.",
      call. = FALSE
    )
  }

  data <- with(
    syn_data_params,
    rs_synthetic_sc_dialogue_data(
      n_samples = n_samples,
      cells_per_sample = cells_per_sample,
      n_cell_types = n_cell_types,
      n_features = n_features,
      n_sample_features = n_sample_features,
      n_genes = n_genes,
      n_planted = n_planted,
      seed = seed
    )
  )

  n_cells <- data$nrow
  n_genes <- data$ncol

  cell_ids <- sprintf(
    sprintf("cell_%%0%dd", nchar(as.character(n_cells))),
    seq_len(n_cells)
  )
  gene_ids <- sprintf(
    sprintf("gene_%%0%dd", nchar(as.character(n_genes))),
    seq_len(n_genes)
  )
  cell_types <- sprintf("cell_type_%i", seq_along(data$cell_type_indices))
  sample_ids <- sprintf("sample_%02d", data$sample_ids + 1L)

  counts <- new(
    "dgRMatrix",
    p = as.integer(data$indptr),
    x = as.numeric(data$data),
    j = as.integer(data$indices),
    Dim = as.integer(c(n_cells, n_genes)),
    Dimnames = list(cell_ids, gene_ids)
  )

  cell_grp <- character(n_cells)
  for (i in seq_along(data$cell_type_indices)) {
    cell_grp[data$cell_type_indices[[i]] + 1L] <- cell_types[i]
  }

  obs <- data.table::data.table(
    cell_id = cell_ids,
    cell_grp = cell_grp,
    sample_id = sample_ids,
    cell_quality = data$quality
  )

  var <- data.table::data.table(
    gene_id = gene_ids,
    ensembl_id = sprintf(
      sprintf("ens_%%0%dd", nchar(as.character(n_genes))),
      seq_len(n_genes)
    )
  )

  features <- purrr::imap(data$features, \(mat, i) {
    rownames(mat) <- cell_ids[data$cell_type_indices[[i]] + 1L]
    colnames(mat) <- sprintf("feature_%02d", seq_len(ncol(mat)))
    mat
  })
  names(features) <- cell_types

  planted <- purrr::map(data$planted, \(idx) gene_ids[idx + 1L])
  names(planted) <- cell_types

  latent <- data$latent
  names(latent) <- sprintf("sample_%02d", seq_along(latent))

  list(
    counts = counts,
    obs = obs,
    var = var,
    features = features,
    latent = latent,
    planted = planted
  )
}

### adt ------------------------------------------------------------------------

#' Single cell test data (ADT)
#'
#' @description
#' This function generates synthetic ADT counts for single cell test purposes.
#' These data can be used for testing multi-modal functionality of various
#' single cell functions. Pairs cell-for-cell with
#' [bixverse::generate_single_cell_test_data()] when generated with matching
#' `n_cells`, number of cell types and `n_batches`.
#'
#' @param syn_data_params List. Contains the parameters for the generation of
#' synthetic ADT data, see: [bixverse::params_sc_synthetic_data_adt()]. Has the
#' following elements:
#' \itemize{
#'   \item n_cells - Integer. Number of cells.
#'   \item n_proteins - Integer. Number of proteins.
#'   \item marker_genes - List. A nested list that indicates which protein
#'   indices are markers for which cell type.
#'   \item n_batches - Integer. Number of batches.
#'   \item isotype_controls - Integer vector. Column indices (0-based) of the
#'   isotype controls.
#'   \item batch_effect_strength - String. Indicates the strength of the batch
#'   effect to add.
#' }
#' @param seed Integer. The seed for the generation of the synthetic data.
#'
#' @returns List with the following items
#' \itemize{
#'   \item counts - Numeric matrix with cells x proteins.
#'   \item obs - data.table that contains the cell information.
#'   \item var - data.table that contains the protein information.
#' }
#'
#' @export
#'
#' @keywords internal
#'
#' @examples
#' # synthetic ADT counts, cell-for-cell with the RNA generator
#' adt <- generate_single_cell_test_data_adt()
#' dim(adt$counts)
#' head(adt$var, 3)
generate_single_cell_test_data_adt <- function(
  syn_data_params = params_sc_synthetic_data_adt(),
  seed = 42L
) {
  # checks
  assertScSyntheticDataAdtParams(syn_data_params)
  checkmate::qassert(seed, "I1")

  data <- with(
    syn_data_params,
    rs_synthetic_sc_adt_with_cell_types(
      n_cells = n_cells,
      n_proteins = n_proteins,
      n_batches = n_batches,
      isotype_controls = isotype_controls,
      cell_configs = marker_genes,
      batch_effect_strength = batch_effect_strength,
      seed = seed
    )
  )

  # the Rust side returns a flat row-major (cell-major) vector
  counts <- matrix(
    as.numeric(data$data),
    nrow = syn_data_params$n_cells,
    ncol = syn_data_params$n_proteins,
    byrow = TRUE
  )

  n_digits <- nchar(as.character(syn_data_params$n_cells))
  format_str <- sprintf("cell_%%0%dd", n_digits)
  rownames(counts) <- sprintf(format_str, 1:syn_data_params$n_cells)

  obs <- data.table(
    cell_id = sprintf(format_str, 1:syn_data_params$n_cells),
    cell_grp = sprintf("cell_type_%i", data$cell_type_indices + 1),
    batch_index = data$batch_indices + 1
  )

  n_digits <- nchar(as.character(syn_data_params$n_proteins))
  format_str <- sprintf("protein_%%0%dd", n_digits)
  colnames(counts) <- sprintf(format_str, 1:syn_data_params$n_proteins)

  isotype_ids <- sprintf(format_str, syn_data_params$isotype_controls + 1)

  var <- data.table(
    protein_id = sprintf(format_str, 1:syn_data_params$n_proteins),
    is_isotype = sprintf(format_str, 1:syn_data_params$n_proteins) %in%
      isotype_ids
  )

  res <- list(
    counts = counts,
    obs = obs,
    var = var
  )

  res
}

### cellsweep -----------------------------------------------------------------

#' Single cell test data with a planted ambient profile
#'
#' @description
#' This function generates synthetic data for CellSweep test purposes. Every
#' real barcode is a two-component multinomial: a planted fraction `alpha` of
#' its library comes from the soup, the rest from its own cell type profile.
#' Empty droplets are pure soup at a much smaller library size, which is what
#' the ambient profile is estimated off. Real barcodes come first, the empty
#' droplets after.
#'
#' @details
#' The empty droplets carry no cell type label, which is exactly what
#' [bixverse::cellsweep_sc()] keys off: barcodes that are neither empty nor
#' annotated are excluded from the fit. Load the counts with a fully permissive
#' [bixverse::params_sc_min_quality()], otherwise the ingest deletes the empty
#' droplets the model trains on.
#'
#' @param syn_data_params List. Contains the parameters for the generation of
#' the synthetic data, see: [bixverse::params_sc_synthetic_cellsweep()].
#' @param seed Integer. The seed for the generation of the synthetic data.
#'
#' @returns List with the following items
#' \itemize{
#'   \item counts - dgRMatrix with cells x genes.
#'   \item obs - data.table with `cell_id`, `cell_grp` (`NA` for the empty
#'   droplets), `sample_id`, `is_empty` and `alpha_true` (`NA` for the empty
#'   droplets).
#'   \item var - data.table that contains the gene information.
#'   \item ambient_true - Numeric vector. The soup the empty droplets were
#'   drawn from, named by gene and summing to one.
#'   \item celltype_profiles_true - Numeric matrix of cell types x genes. Each
#'   row sums to one.
#' }
#'
#' @export
#'
#' @examples
#' # a small synthetic experiment with a planted soup
#' data <- generate_cellsweep_test_data(
#'   syn_data_params = params_sc_synthetic_cellsweep(
#'     n_real = 60L,
#'     n_empty = 200L,
#'     n_genes = 60L
#'   )
#' )
#' dim(data$counts)
#' head(data$obs, 3)
generate_cellsweep_test_data <- function(
  syn_data_params = params_sc_synthetic_cellsweep(),
  seed = 42L
) {
  # checks
  assertScSyntheticCellsweepParams(syn_data_params)
  checkmate::qassert(seed, "I1")

  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop(
      "Package 'Matrix' needed for this function to work. Please install it.",
      call. = FALSE
    )
  }

  data <- with(
    syn_data_params,
    rs_synthetic_sc_cellsweep_data(
      n_real = n_real,
      n_empty = n_empty,
      n_genes = n_genes,
      n_celltypes = n_celltypes,
      n_markers = n_markers,
      marker_weight = marker_weight,
      ambient_dominance = ambient_dominance,
      alpha_mean = alpha_mean,
      alpha_sd = alpha_sd,
      real_lib_size = real_lib_size,
      empty_lib_size = empty_lib_size,
      seed = seed
    )
  )

  n_cells <- data$nrow
  n_genes <- data$ncol
  n_real <- syn_data_params$n_real

  cell_ids <- sprintf(
    sprintf("cell_%%0%dd", nchar(as.character(n_cells))),
    seq_len(n_cells)
  )
  gene_ids <- sprintf(
    sprintf("gene_%%0%dd", nchar(as.character(n_genes))),
    seq_len(n_genes)
  )

  counts <- new(
    "dgRMatrix",
    p = as.integer(data$indptr),
    x = as.numeric(data$data),
    j = as.integer(data$indices),
    Dim = as.integer(c(n_cells, n_genes)),
    Dimnames = list(cell_ids, gene_ids)
  )

  cell_grp <- rep(NA_character_, n_cells)
  cell_grp[seq_len(n_real)] <- sprintf(
    "cell_type_%i",
    data$cell_type_indices + 1L
  )

  alpha_true <- rep(NA_real_, n_cells)
  alpha_true[seq_len(n_real)] <- data$alpha_true

  obs <- data.table::data.table(
    cell_id = cell_ids,
    cell_grp = cell_grp,
    sample_id = "sample_01",
    is_empty = data$is_empty,
    alpha_true = alpha_true
  )

  var <- data.table::data.table(
    gene_id = gene_ids,
    ensembl_id = sprintf(
      sprintf("ens_%%0%dd", nchar(as.character(n_genes))),
      seq_len(n_genes)
    )
  )

  ambient_true <- data$ambient_true
  names(ambient_true) <- gene_ids

  celltype_profiles_true <- matrix(
    data$celltype_profiles_true,
    nrow = syn_data_params$n_celltypes,
    ncol = n_genes,
    byrow = TRUE,
    dimnames = list(
      sprintf("cell_type_%i", seq_len(syn_data_params$n_celltypes)),
      gene_ids
    )
  )

  list(
    counts = counts,
    obs = obs,
    var = var,
    ambient_true = ambient_true,
    celltype_profiles_true = celltype_profiles_true
  )
}

## demo objects ----------------------------------------------------------------

#' Ready-made `SingleCells` object for examples and tests
#'
#' @description
#' Wires [bixverse::generate_single_cell_test_data()] into a `SingleCells`
#' object on disk in one call, so examples do not have to repeat the whole
#' ingestion dance. The default is deliberately tiny (500 cells x 50 genes) and
#' the quality thresholds are loose enough that every cell survives. This is
#' synthetic data for demonstration and testing, not something to analyse.
#'
#' @param dir String. Directory to hold the object. Created if it does not
#' exist. Defaults to a fresh path under the session `tempdir()`. Remove it
#' with `unlink(dir, recursive = TRUE)` when you are done.
#' @param prepped Boolean. Run the standard HVG -> PCA -> kNN chain before
#' returning? Defaults to `TRUE`.
#' @param syn_data_params List. Parameters for the synthetic data, see
#' [bixverse::params_sc_synthetic_data()].
#' @param hvg_no Integer. Number of highly variable genes, `prepped` only.
#' @param no_pcs Integer. Number of principal components, `prepped` only.
#' @param k Integer. Number of nearest neighbours, `prepped` only.
#' @param seed Integer. Seed for the data generation.
#' @param .verbose Boolean. Controls verbosity of the function.
#'
#' @returns A `SingleCells` object backed by `dir`.
#'
#' @export
#'
#' @examples
#' # a prepped object, ready for clustering
#' sc <- demo_single_cells()
#' sc <- find_clusters_sc(sc, res = 1.0)
#' sc
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
demo_single_cells <- function(
  dir = tempfile("bixverse_demo"),
  prepped = TRUE,
  syn_data_params = params_sc_synthetic_data(
    n_cells = 500L,
    n_genes = 50L
  ),
  hvg_no = 30L,
  no_pcs = 10L,
  k = 15L,
  seed = 42L,
  .verbose = FALSE
) {
  # checks
  checkmate::qassert(dir, "S1")
  checkmate::qassert(prepped, "B1")
  assertScSyntheticDataParams(syn_data_params)
  checkmate::qassert(hvg_no, "I1")
  checkmate::qassert(no_pcs, "I1")
  checkmate::qassert(k, "I1")
  checkmate::qassert(seed, "I1")
  checkmate::qassert(.verbose, "B1")

  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  checkmate::assertDirectoryExists(dir)

  data <- generate_single_cell_test_data(
    syn_data_params = syn_data_params,
    seed = seed
  )

  object <- load_r_data(
    object = SingleCells(dir_data = dir),
    counts = data$counts,
    obs = data$obs,
    var = data$var,
    sc_qc_param = params_sc_min_quality(
      min_unique_genes = 5L,
      min_lib_size = 25L,
      min_cells = 5L
    ),
    .verbose = .verbose
  )

  if (!prepped) {
    return(object)
  }

  object <- find_hvg_sc(object, hvg_no = hvg_no, .verbose = .verbose)
  object <- calculate_pca_sc(object, no_pcs = no_pcs, .verbose = .verbose)

  find_neighbours_sc(
    object,
    neighbours_params = params_sc_neighbours(knn = list(k = k)),
    .verbose = .verbose
  )
}

## data saving -----------------------------------------------------------------

### write h5ad type formats ----------------------------------------------------

#### sparse --------------------------------------------------------------------

#' Helper function to write data to h5ad format
#'
#' @description This is a helper to write synthetic data to h5ad file. This
#' version will write the data into the common compressed sparse data format.
#'
#' @param f_path String. The filepath to which to save the data
#' @param counts Sparse matrix. Needs to be of class `dgRMatrix` or
#' `dgCMatrix`.
#' @param obs data.table. The observations. Needs to have
#' `nrow(obs) == nrow(counts)`.
#' @param var data.table. The variable data. Needs to have
#' `ncol(var) == ncol(counts)`.
#' @param overwrite Boolean. Shall any found h5ad file be overwritten.
#' @param .verbose Boolean. Controls verbosity of the function.
#'
#' @returns Returns invisible
#'
#' @export
#'
#' @examples
#' # round trip synthetic counts through a sparse h5ad
#' data <- generate_single_cell_test_data(
#'   syn_data_params = params_sc_synthetic_data(n_cells = 200L, n_genes = 40L)
#' )
#' f_path <- tempfile(fileext = ".h5ad")
#' write_h5ad_sc(f_path, data$counts, data$obs, data$var, .verbose = FALSE)
#' get_h5ad_dimensions(f_path)$dims
#'
#' unlink(f_path)
write_h5ad_sc <- function(
  f_path,
  counts,
  obs,
  var,
  overwrite = TRUE,
  .verbose = TRUE
) {
  # checks
  checkmate::assertPathForOutput(f_path, overwrite = TRUE)
  checkmate::assert(
    checkmate::testClass(counts, "dgRMatrix"),
    checkmate::testClass(counts, "dgCMatrix")
  )
  checkmate::assertDataTable(
    obs,
    min.rows = nrow(counts),
    max.rows = nrow(counts)
  )
  checkmate::assertDataTable(
    var,
    min.rows = ncol(counts),
    max.rows = ncol(counts)
  )
  checkmate::qassert(overwrite, "B1")
  checkmate::qassert(.verbose, "B1")

  if (file.exists(f_path) & !overwrite) {
    stop("The h5ad file already exists and overwrite = FALSE.")
  } else if (file.exists(f_path)) {
    file.remove(f_path)
  }

  if (.verbose) {
    message("Writing the h5ad file.")
  }

  is_csc <- inherits(counts, "dgCMatrix")
  rs_write_h5ad_plain(
    f_path = f_path,
    x_type = if (is_csc) "csc" else "csr",
    data = as.numeric(counts@x),
    indices = if (is_csc) counts@i else counts@j,
    indptr = counts@p,
    n_obs = nrow(counts),
    n_var = ncol(counts),
    obs = as.list(obs),
    var = as.list(var)
  )

  invisible()
}

#### dense ---------------------------------------------------------------------

#' Helper function to write data to a dense h5ad file
#'
#' @description Helper to write synthetic data to h5ad with `/X` stored as a
#' dense 2D dataset (cells x genes). Useful for exercising the dense ingestion
#' path.
#'
#' @param f_path String. The filepath to which to save the data
#' @param counts Matrix or sparse matrix; sparse input is densified.
#' @param obs data.table. The observations. Needs `nrow(obs) == nrow(counts)`.
#' @param var data.table. The variable data. Needs `nrow(var) == ncol(counts)`.
#' @param overwrite Boolean. Shall any found h5ad file be overwritten.
#' @param .verbose Boolean. Controls verbosity of the function.
#'
#' @returns Returns invisible
#'
#' @export
#'
#' @examples
#' # the same data with a dense /X, which reads back as DENSE_ROW
#' data <- generate_single_cell_test_data(
#'   syn_data_params = params_sc_synthetic_data(n_cells = 200L, n_genes = 40L)
#' )
#' f_path <- tempfile(fileext = ".h5ad")
#' write_h5ad_sc_dense(
#'   f_path, data$counts, data$obs, data$var, .verbose = FALSE
#' )
#' get_h5ad_dimensions(f_path)$type
#'
#' unlink(f_path)
write_h5ad_sc_dense <- function(
  f_path,
  counts,
  obs,
  var,
  overwrite = TRUE,
  .verbose = TRUE
) {
  checkmate::assertPathForOutput(f_path, overwrite = TRUE)
  checkmate::assertDataTable(
    obs,
    min.rows = nrow(counts),
    max.rows = nrow(counts)
  )
  checkmate::assertDataTable(
    var,
    min.rows = ncol(counts),
    max.rows = ncol(counts)
  )
  checkmate::qassert(overwrite, "B1")
  checkmate::qassert(.verbose, "B1")

  if (file.exists(f_path) && !overwrite) {
    stop("The h5ad file already exists and overwrite = FALSE.")
  } else if (file.exists(f_path)) {
    file.remove(f_path)
  }

  if (.verbose) {
    message("Writing the dense h5ad file.")
  }

  # t() so R's column-major data is the cells x genes row-major layout
  rs_write_h5ad_plain(
    f_path = f_path,
    x_type = "dense",
    data = as.numeric(t(as.matrix(counts))),
    indices = integer(),
    indptr = integer(),
    n_obs = nrow(counts),
    n_var = ncol(counts),
    obs = as.list(obs),
    var = as.list(var)
  )

  invisible()
}

### write cell ranger output ---------------------------------------------------

#' Helper function to write data to a cell ranger like output
#'
#' @description This is a helper to write synthetic data to cell ranger like
#' output, i.e., an .mtx file, an barcodes.csv (or .tsv) and a features.csv (or
#' .tsv).
#'
#' @param f_path String. The filepath to which to save the data
#' @param counts Sparse matrix. Needs to be of class `dgRMatrix` or
#' `dgCMatrix`.
#' @param obs data.table. The observations. Needs to have
#' `nrow(obs) == nrow(counts)`.
#' @param var data.table. The variable data. Needs to have
#' `ncol(var) == ncol(counts)`.
#' @param format_type String. One of `c("csv", "tsv")`. Shall the data be
#' saved in TSV or CSV.
#' @param rows String. One of `c("cells", "genes")`. Shall the rows represent
#' cells or genes in the .mtx file.
#' @param overwrite Boolean. Shall any found h5ad file be overwritten.
#' @param .verbose Boolean. Controls verbosity of the function.
#'
#' @returns Returns invisible
#'
#' @export
#'
#' @examples
#' # the 10x trio: an .mtx plus barcode and feature tables
#' data <- generate_single_cell_test_data(
#'   syn_data_params = params_sc_synthetic_data(n_cells = 200L, n_genes = 40L)
#' )
#' dir_out <- tempfile("cellranger")
#' dir.create(dir_out, recursive = TRUE)
#' write_cellranger_output(
#'   f_path = dir_out,
#'   counts = data$counts,
#'   obs = data$obs,
#'   var = data$var,
#'   rows = "cells",
#'   format_type = "csv",
#'   .verbose = FALSE
#' )
#' list.files(dir_out)
#'
#' unlink(dir_out, recursive = TRUE, force = TRUE)
write_cellranger_output <- function(
  f_path,
  counts,
  obs,
  var,
  format_type = c("csv", "tsv"),
  rows = c("cells", "genes"),
  overwrite = TRUE,
  .verbose = TRUE
) {
  format_type <- match.arg(format_type)
  rows <- match.arg(rows)

  # checks
  checkmate::assertPathForOutput(f_path, overwrite = TRUE)
  checkmate::assert(
    checkmate::testClass(counts, "dgRMatrix"),
    checkmate::testClass(counts, "dgCMatrix")
  )
  checkmate::assertDataTable(
    obs,
    min.rows = nrow(counts),
    max.rows = nrow(counts)
  )
  checkmate::assertDataTable(
    var,
    min.rows = ncol(counts),
    max.rows = ncol(counts)
  )
  checkmate::assertChoice(format_type, c("csv", "tsv"))
  checkmate::assertChoice(rows, c("cells", "genes"))

  # "matrix.mtx" is what Cell Ranger writes and what
  # get_cell_ranger_params() looks for
  f_path_mtx <- file.path(f_path, "matrix.mtx")
  f_path_obs <- file.path(f_path, sprintf("barcodes.%s", format_type))
  f_path_var <- file.path(f_path, sprintf("features.%s", format_type))

  if (
    (file.exists(f_path_mtx) ||
      file.exists(f_path_obs) ||
      file.exists(f_path_var)) &
      !overwrite
  ) {
    stop("The to be written files already exist and overwrite = FALSE.")
  }

  # extract triplets from dgRMatrix
  row_idx <- rep(seq_len(nrow(counts)), diff(counts@p))
  col_idx <- counts@j + 1L
  values <- counts@x

  if (rows == "cells") {
    rows_dim <- nrow(counts)
    cols_dim <- ncol(counts)
  } else {
    # swap for genes x cells
    rows_dim <- ncol(counts)
    cols_dim <- nrow(counts)
    temp <- row_idx
    row_idx <- col_idx
    col_idx <- temp
  }

  if (.verbose) {
    message("Writing the .mtx file to disk.")
  }

  # write matrix.mtx
  mtx_file <- file.path(f_path_mtx)
  con <- file(mtx_file, "w")
  writeLines("%%MatrixMarket matrix coordinate integer general", con)
  writeLines(
    sprintf(
      "%%Rows=%s (%d), Cols=%s (%d)",
      ifelse(rows == "cells", "cells", "genes"),
      rows_dim,
      ifelse(rows == "cells", "genes", "cells"),
      cols_dim
    ),
    con
  )
  writeLines(sprintf("%d %d %d", rows_dim, cols_dim, length(values)), con)
  writeLines(sprintf("%d %d %d", row_idx, col_idx, as.integer(values)), con)
  close(con)

  if (.verbose) {
    message("Writing the obs and var files to disk.")
  }

  # write barcodes / obs
  data.table::fwrite(
    x = obs,
    file = f_path_obs,
    sep = ifelse(format_type == "csv", ",", "\t")
  )

  # write features / var
  data.table::fwrite(
    x = var,
    file = f_path_var,
    sep = ifelse(format_type == "csv", ",", "\t")
  )

  invisible()
}

### write 10x h5 files ---------------------------------------------------------

#' Helper function to write data to a 10x CellRanger-style h5 file
#'
#' @param f_path String. Output path.
#' @param counts Sparse matrix (`dgRMatrix` or `dgCMatrix`), cells x features.
#' @param barcodes Character. Cell barcodes, length `nrow(counts)`.
#' @param features data.table with `id` and `name` of length `ncol(counts)`. For
#' v3 may include `feature_type`; defaults to `"Gene Expression"` if absent.
#' @param version One of `"v3"` or `"v2"`.
#' @param overwrite Boolean.
#'
#' @returns Invisible.
#'
#' @export
#'
#' @keywords internal
#'
#' @examples
#' # a CellRanger v3 style h5, ready for load_tenx_h5()
#' data <- generate_single_cell_test_data(
#'   syn_data_params = params_sc_synthetic_data(n_cells = 200L, n_genes = 40L)
#' )
#' f_path <- tempfile(fileext = ".h5")
#' write_tenx_h5_sc(
#'   f_path = f_path,
#'   counts = data$counts,
#'   barcodes = data$obs$cell_id,
#'   features = data.table::data.table(
#'     id = data$var$gene_id,
#'     name = data$var$ensembl_id
#'   )
#' )
#' read_tenx_h5_metadata(f_path)$dims
#'
#' unlink(f_path)
write_tenx_h5_sc <- function(
  f_path,
  counts,
  barcodes,
  features,
  version = c("v3", "v2"),
  overwrite = TRUE
) {
  version <- match.arg(version)

  checkmate::assertPathForOutput(f_path, overwrite = TRUE)
  checkmate::assert(
    checkmate::testClass(counts, "dgRMatrix"),
    checkmate::testClass(counts, "dgCMatrix")
  )
  checkmate::assertCharacter(barcodes, len = nrow(counts))
  checkmate::assertDataTable(features, nrows = ncol(counts))
  checkmate::assertSubset(c("id", "name"), names(features))
  checkmate::qassert(overwrite, "B1")

  if (file.exists(f_path) && !overwrite) {
    stop("The h5 file already exists and overwrite = FALSE.")
  } else if (file.exists(f_path)) {
    file.remove(f_path)
  }

  # cells x features dgRMatrix has the same slot layout as a
  # features x cells dgCMatrix (which is what 10x stores).
  counts_r <- if (inherits(counts, "dgRMatrix")) {
    counts
  } else {
    as(counts, "RsparseMatrix")
  }

  feature_types <- if ("feature_type" %in% names(features)) {
    as.character(features$feature_type)
  } else {
    NULL
  }

  rs_write_tenx_h5(
    f_path = f_path,
    version = version,
    indptr = as.integer(counts_r@p),
    indices = as.integer(counts_r@j),
    data = as.integer(counts_r@x),
    n_cells = nrow(counts),
    n_features = ncol(counts),
    barcodes = barcodes,
    feature_ids = as.character(features$id),
    feature_names = as.character(features$name),
    feature_types = feature_types
  )

  invisible()
}

## example data sets -----------------------------------------------------------

#' Resolve the download URLs for an example data file
#'
#' @description
#' GitHub releases first, Zenodo second. Zenodo holds the archival copy with
#' the DOI, but it is slow and drops connections often enough to fail a
#' vignette build outright.
#'
#' @param file String. File name, identical in both locations.
#' @param zenodo_record Optional string. Zenodo record holding the fallback
#' copy. `NULL` for datasets that only live in the GitHub release, which is the
#' case until they are archived.
#'
#' @returns Character vector of URLs, in the order they should be tried.
#'
#' @keywords internal
.data_urls <- function(file, zenodo_record = NULL) {
  checkmate::assertString(file)
  checkmate::assertString(zenodo_record, null.ok = TRUE)

  gh <- sprintf(
    "https://github.com/GregorLueg/bixverse-data/releases/download/%s/%s",
    .BIXVERSE_DATA_TAG,
    file
  )

  # not everything has an archival copy yet, and a dataset that only lives in
  # the release is still perfectly downloadable
  if (is.null(zenodo_record)) {
    return(gh)
  }

  c(
    gh,
    sprintf(
      "https://zenodo.org/records/%s/files/%s?download=1",
      zenodo_record,
      file
    )
  )
}

#' Release tag of the bixverse-data repository
#'
#' @description
#' Pinned rather than moving, so a given bixverse version always resolves the
#' same data.
#'
#' @keywords internal
.BIXVERSE_DATA_TAG <- "v1.0.0"

#' Download a file, retrying on failure
#'
#' @description
#' Zenodo drops connections often enough that a single `download.file()` call
#' is not reliable, which shows up as `cannot open URL` mid-vignette. Retries
#' with a linear backoff.
#'
#' @param urls Character vector. Mirrors to try, in order.
#' @param dest_file String. Path to write the file to.
#' @param quiet Boolean. If the download shall be quiet.
#' @param tries Integer. Attempts before giving up.
#'
#' @returns Invisibly, `dest_file`.
#'
#' @keywords internal
.download_with_retry <- function(urls, dest_file, quiet = FALSE, tries = 4L) {
  checkmate::assertCharacter(urls, min.len = 1, any.missing = FALSE)
  checkmate::assertString(dest_file)
  checkmate::assertFlag(quiet)
  checkmate::assertCount(tries, positive = TRUE)

  old_timeout <- getOption("timeout")
  options(timeout = max(300, old_timeout))
  on.exit(options(timeout = old_timeout))

  for (i in seq_len(tries)) {
    for (url in urls) {
      ok <- tryCatch(
        {
          download.file(url, dest_file, mode = "wb", quiet = quiet)
          TRUE
        },
        error = function(e) FALSE,
        warning = function(w) FALSE
      )

      if (ok && file.exists(dest_file) && file.size(dest_file) > 0) {
        return(invisible(dest_file))
      }

      unlink(dest_file)
    }

    if (i < tries) {
      cli::cli_alert_warning("Download failed ({i}/{tries}), retrying.")
      Sys.sleep(5 * i)
    }
  }

  cli::cli_abort("Download failed after {tries} attempts: {.url {urls[[1]]}}")
}


### pbmc3k ---------------------------------------------------------------------

#' Download PBMC3K data from Zenodo
#'
#' @description
#' This function downloads the PBMC3K dataset from 10x Genomics (uploaded on
#' Zenodo) and extracts it and returns the (temporary) paths.
#'
#' @param quiet Boolean. If the download shall be quiet.
#'
#' @returns String. The path to the extracted PBMC3K data.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # pulls the archive into the session tempdir()
#' path <- download_pbmc3k()
#' list.files(path)
#' }
download_pbmc3k <- function(quiet = FALSE) {
  temp_dir <- tempdir()
  dest_file <- file.path(temp_dir, "pbmc3k.tar.gz")
  urls <- .data_urls("pbmc3k_filtered_gene_bc_matrices.tar.gz", "20977604")

  .download_with_retry(urls, dest_file, quiet = quiet)
  untar(dest_file, exdir = temp_dir)

  # add headers to genes.tsv
  data_path <- file.path(temp_dir, "filtered_gene_bc_matrices", "hg19")

  data_path
}

### pbmc8k ---------------------------------------------------------------------

#' Download PBMC8K data from Zenodo
#'
#' @description
#' This function downloads the PBMC8k dataset from 10x Genomics (uploaded on
#' Zenodo) and extracts it and returns the (temporary) paths.
#'
#' @param quiet Boolean. If the download shall be quiet.
#'
#' @returns String. The path to the extracted PBMC8K data.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # pulls the archive into the session tempdir()
#' path <- download_pbmc8k()
#' list.files(path)
#' }
download_pbmc8k <- function(quiet = FALSE) {
  temp_dir <- tempdir()
  dest_file <- file.path(temp_dir, "pmbc-8k.tar.gz")
  urls <- .data_urls("pmbc-8k.tar.gz", "20977604")

  .download_with_retry(urls, dest_file, quiet = quiet)
  untar(dest_file, exdir = temp_dir)

  # add headers to genes.tsv
  data_path <- file.path(temp_dir, "pmbc-8k")

  data_path
}

### pbmc 1k 5 prime -----------------------------------------------------------

#' Download the raw PBMC 1k 5' matrix from 10x Genomics
#'
#' @description
#' Downloads the unfiltered `raw_feature_bc_matrix.h5` of the 10x Genomics 5'
#' PBMC 1k run, straight from the 10x CDN rather than the bixverse-data mirror.
#' All 737,280 barcodes are in there, empty droplets included, which is what
#' [bixverse::cellsweep_sc()] needs. The file also carries 19 Antibody Capture
#' features next to the 36,601 genes, so load it with
#' `load_tenx_h5(feature_type = "Gene Expression")`.
#'
#' @param quiet Boolean. If the download shall be quiet.
#'
#' @returns String. The path to the downloaded h5 file.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # pulls roughly 17MB into the session tempdir()
#' h5_path <- download_pbmc_1k_5p()
#' read_tenx_h5_metadata(h5_path)$dims
#' }
download_pbmc_1k_5p <- function(quiet = FALSE) {
  file <- "sc5p_v2_hs_PBMC_1k_raw_feature_bc_matrix.h5"
  dest_file <- file.path(tempdir(), file)
  urls <- sprintf(
    paste0(
      "https://cf.10xgenomics.com/samples/cell-vdj/4.0.0/",
      "sc5p_v2_hs_PBMC_1k/%s"
    ),
    file
  )

  .download_with_retry(urls, dest_file, quiet = quiet)

  dest_file
}

### pbmc with demuxlet ---------------------------------------------------------

#' Download PBMCs with demuxlet doublet information
#'
#' @description
#' This function downloads a PBMC data set with demuxlet information to test
#' doublet detection methods.
#'
#' @param quiet Boolean. If the download shall be quiet.
#'
#' @returns String. The path to the extracted doublet detection data.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # pulls the archive into the session tempdir()
#' path <- download_demuxlet_pbmc()
#' list.files(path)
#' }
download_demuxlet_pbmc <- function(quiet = FALSE) {
  temp_dir <- tempdir()
  dest_file <- file.path(temp_dir, "demuxlet_PBMCs.tar.gz")
  urls <- .data_urls("demuxlet_PBMCs.tar.gz", "20977604")

  .download_with_retry(urls, dest_file, quiet = quiet)
  untar(dest_file, exdir = temp_dir)

  data_path <- file.path(temp_dir, "demuxlet_PBMCs")

  data_path
}

### pbmc batches ---------------------------------------------------------------

#' Download two different PBMC data sets for batch correction testing
#'
#' @description
#' This function downloads two different h5ad files for testing batch correction
#' methods into the temporary directory.
#'
#' @param quiet Boolean. If the download shall be quiet.
#'
#' @returns String. The path to the directory with the PBMC h5ad files.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # pulls the archive into the session tempdir()
#' path <- download_pbmc_batches()
#' list.files(path)
#' }
download_pbmc_batches <- function(quiet = FALSE) {
  temp_dir <- tempdir()
  dest_file <- file.path(temp_dir, "pbmc_batches.tar.gz")
  urls <- .data_urls("pbmc_batches.tar.gz", "20977604")

  .download_with_retry(urls, dest_file, quiet = quiet)
  untar(dest_file, exdir = temp_dir)

  # add headers to genes.tsv
  data_path <- file.path(temp_dir, "pbmc_batches")

  data_path
}

### cd34 example data sets -----------------------------------------------------

#' Download the CD34 example data from SEACells
#'
#' @description
#' This function downloads the CD34 data set from the SEACells paper into the
#' temperorary directory.
#'
#' @param quiet Boolean. If the download shall be quiet.
#'
#' @returns String. The path to CD34 SEACells data set.
#'
#' @export
#'
#' @references Persad, et al., Nat. Biotechnol., 2023
#'
#' @examples
#' \dontrun{
#' # pulls the archive into the session tempdir()
#' path <- download_cd34_data()
#' get_h5ad_dimensions(path)$dims
#' }
download_cd34_data <- function(quiet = FALSE) {
  temp_dir <- tempdir()
  dest_file <- file.path(temp_dir, "cd34_multiome_rna.h5ad.gz")
  urls <- .data_urls("cd34_multiome_rna.h5ad.gz", "20977604")

  .download_with_retry(urls, dest_file, quiet = quiet)
  R.utils::gunzip(dest_file, remove = TRUE)

  file.path(temp_dir, "cd34_multiome_rna.h5ad")
}

### dialogue ulcerative colitis ------------------------------------------------

#' Download the ulcerative colitis example data for DIALOGUE
#'
#' @description
#' This function downloads the ulcerative colitis subset used by the DIALOGUE
#' paper into the temporary directory. 5,374 cells across five cell subtypes
#' and 30 donors, with the inflammation status per biopsy. Enough samples per
#' cell type for [bixverse::dialogue_sc()], which most single sample example
#' data sets are not.
#'
#' @details
#' The published matrix holds `log2(TPM / 10 + 1)`, which is what Smillie, et
#' al. released; the raw counts were never published. The file served here has
#' been linearised back to the TPM/10 scale and rounded, so it loads through
#' [bixverse::load_h5ad()] like any count matrix and gets bixverse's own log
#' CPM on the way in. See `data-raw/dialogue_uc.R` for the preparation.
#'
#' @param quiet Boolean. If the download shall be quiet.
#'
#' @returns String. The path to the ulcerative colitis h5ad file.
#'
#' @export
#'
#' @references Smillie, et al., Cell, 2019; Jerby-Arnon and Regev, Nat.
#' Biotechnol., 2022
#'
#' @examples
#' \dontrun{
#' # pulls the archive into the session tempdir()
#' path <- download_dialogue_uc()
#' get_h5ad_dimensions(path)$dims
#' }
download_dialogue_uc <- function(quiet = FALSE) {
  temp_dir <- tempdir()
  dest_file <- file.path(temp_dir, "dialogue_uc.h5ad.gz")
  urls <- .data_urls("dialogue_uc.h5ad.gz", "22105703")

  .download_with_retry(urls, dest_file, quiet = quiet)
  R.utils::gunzip(dest_file, remove = TRUE)

  file.path(temp_dir, "dialogue_uc.h5ad")
}

### marrow cd34 example data set -----------------------------------------------

#' Download the marrow CD34 example data from Palantir
#'
#' @description
#' This function downloads the bone marrow CD34 data set from the Palantir
#' paper into the temporary directory.
#'
#' @param quiet Boolean. If the download shall be quiet.
#'
#' @returns String. The path to the marrow CD34 data set.
#'
#' @export
#'
#' @references Setty, et al., Nat. Biotechnol., 2019
#'
#' @examples
#' \dontrun{
#' # pulls the archive into the session tempdir()
#' path <- download_marrow_cd34()
#' get_h5ad_dimensions(path)$dims
#' }
download_marrow_cd34 <- function(quiet = FALSE) {
  temp_dir <- tempdir()
  dest_file <- file.path(temp_dir, "marrow_sample_scseq_counts.h5ad.gz")
  urls <- .data_urls("marrow_sample_scseq_counts.h5ad.gz", "21892320")

  .download_with_retry(urls, dest_file, quiet = quiet)
  R.utils::gunzip(dest_file, remove = TRUE)

  file.path(temp_dir, "marrow_sample_scseq_counts.h5ad")
}

### pbmc totalseq --------------------------------------------------------------

#' Download the PBMC TotalSeq data with ADT counts
#'
#' @description
#' This function downloads the PBMC TotalSeq data set.
#'
#' @param quiet Boolean. If the download shall be quiet.
#'
#' @returns String. The path to the TotalSeq data.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # pulls the archive into the session tempdir()
#' path <- download_pbmc_totalseq_data()
#' read_tenx_h5_metadata(path)$feature_types
#' }
download_pbmc_totalseq_data <- function(quiet = FALSE) {
  temp_dir <- tempdir()
  dest_file <- file.path(temp_dir, "10k_Human_PBMC_TotalSeqB.h5")
  urls <- .data_urls("10k_Human_PBMC_TotalSeqB.h5", "20977604")

  .download_with_retry(urls, dest_file, quiet = quiet)

  file.path(temp_dir, "10k_Human_PBMC_TotalSeqB.h5")
}

### pbmc multiome --------------------------------------------------------------

#' Download the 10x PBMC unsorted 3k multiome data
#'
#' @description
#' The 10x PBMC unsorted 3k multiome (Cell Ranger ARC 2.0): the filtered
#' feature barcode matrix (RNA and Cell Ranger's peak counts in one h5), the
#' fragment file with its tabix index, Cell Ranger's peaks, the GENCODE v32
#' annotation its GRCh38 reference was built from, and the ENCODE hg38
#' blacklist (v2, Amemiya et al. 2019). 10x Genomics data, CC BY 4.0. Files
#' already in `dir_out` are not downloaded again.
#'
#' @param dir_out Optional string. Where to put the files. `NULL` uses
#' `pbmc_multiome` in the session `tempdir()`.
#' @param quiet Boolean. If the download shall be quiet.
#'
#' @returns String. The directory with the files under their 10x names.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # pulls the files into the session tempdir()
#' path <- download_pbmc_multiome()
#' list.files(path)
#' }
download_pbmc_multiome <- function(dir_out = NULL, quiet = FALSE) {
  checkmate::qassert(dir_out, c("0", "S1"))
  checkmate::qassert(quiet, "B1")

  root <- dir_out %||% file.path(tempdir(), "pbmc_multiome")
  dir.create(root, showWarnings = FALSE, recursive = TRUE)
  files <- c(
    "pbmc_unsorted_3k_filtered_feature_bc_matrix.h5",
    "pbmc_unsorted_3k_atac_fragments.tsv.gz",
    "pbmc_unsorted_3k_atac_fragments.tsv.gz.tbi",
    "pbmc_unsorted_3k_atac_peaks.bed",
    "gencode.v32.primary_assembly.annotation.gtf.gz",
    "hg38-blacklist.v2.bed.gz"
  )
  for (file in files) {
    dest <- file.path(root, file)
    if (file.exists(dest) && file.size(dest) > 0) {
      next
    }
    urls <- .data_urls(file)
    if (file == "hg38-blacklist.v2.bed.gz") {
      # upstream copy while the release one is missing
      urls <- c(
        urls,
        paste0(
          "https://github.com/Boyle-Lab/Blacklist/raw/master/lists/",
          "hg38-blacklist.v2.bed.gz"
        )
      )
    }
    .download_with_retry(urls, dest, quiet = quiet)
  }

  root
}

### kang pbmc ------------------------------------------------------------------

#' Download the Kang, et al. IFN-beta stimulated PBMC data
#'
#' @description
#' Downloads the Kang, et al. demultiplexed PBMC experiment as a
#' `SingleCellExperiment`. 8 lupus donors, PBMCs, control against IFN-beta
#' stimulated in vitro, roughly 29k cells before quality control.
#'
#' The design is paired within donor, which is what makes it the example for
#' [bixverse::nebula_sc()]: the donor is a genuine random effect and every donor
#' contributes to both arms. Load it with [bixverse::load_sce()].
#'
#' @details
#' Sourced from the `muscData` Bioconductor package, itself from GEO accession
#' `GSE96583`. See `data-raw/zenodo_sce_datasets.R` for the preparation. The
#' `multiplets` column marks doublets and ambiguous droplets, which are worth
#' dropping before any modelling.
#'
#' Served from the `bixverse-data` GitHub release. There is no Zenodo fallback
#' for this one yet.
#'
#' @param quiet Boolean. If the download shall be quiet.
#'
#' @returns String. The path to the qs2 file holding the
#' `SingleCellExperiment`.
#'
#' @export
#'
#' @references Kang, et al., Nat. Biotechnol., 2018
#'
#' @examples
#' \dontrun{
#' # pulls the archive into the session tempdir()
#' path <- download_kang_pbmc()
#' sce <- qs2::qs_read(path)
#' }
download_kang_pbmc <- function(quiet = FALSE) {
  temp_dir <- tempdir()
  dest_file <- file.path(temp_dir, "kang18_8vs8.qs2")
  urls <- .data_urls("kang18_8vs8.qs2")

  .download_with_retry(urls, dest_file, quiet = quiet)

  dest_file
}

### ageing thymus --------------------------------------------------------------

#' Download the Baran-Gale, et al. ageing thymus data
#'
#' @description
#' Downloads the mouse ageing thymus droplet experiment as a
#' `SingleCellExperiment`. Roughly 69k thymic epithelial cells across three
#' ages, with real change in cell type proportions between them.
#'
#' That compositional change is what makes it the example for
#' [bixverse::get_miloR_abundances_sc()] and [bixverse::meld_sc()]. A
#' stimulation experiment moves cells in embedding space without moving the
#' proportions, so almost every neighbourhood comes out significant and the
#' result says nothing. Load it with [bixverse::load_sce()].
#'
#' @details
#' Sourced from the `MouseThymusAgeing` Bioconductor package. See
#' `data-raw/zenodo_sce_datasets.R` for the preparation. The object carries no
#' gene names, so [bixverse::load_sce()] falls back to the Ensembl identifiers
#' in the `rowData`, and 336 genes with no annotation at all get a generated
#' identifier.
#'
#' Served from the `bixverse-data` GitHub release. There is no Zenodo fallback
#' for this one yet. At 430 MB it is the largest of the example datasets, so
#' expect the first call to take a while.
#'
#' @param quiet Boolean. If the download shall be quiet.
#'
#' @returns String. The path to the qs2 file holding the
#' `SingleCellExperiment`.
#'
#' @export
#'
#' @references Baran-Gale, et al., Development, 2020
#'
#' @examples
#' \dontrun{
#' # pulls the archive into the session tempdir()
#' path <- download_thymus_ageing()
#' sce <- qs2::qs_read(path)
#' }
download_thymus_ageing <- function(quiet = FALSE) {
  temp_dir <- tempdir()
  dest_file <- file.path(temp_dir, "thymus_ageing_droplet.qs2")
  urls <- .data_urls("thymus_ageing_droplet.qs2")

  .download_with_retry(urls, dest_file, quiet = quiet)

  dest_file
}

#' Download the COVID-19 PBMC data of the scSLIDE vignette
#'
#' @description
#' The 104k cell PBMC subset of Ahern, et al. that the scSLIDE authors use: raw
#' counts of 40 donors, ten healthy and ten each with mild, severe and critical
#' COVID-19, with donor-level metadata (disease, age, sex, time since symptom
#' onset). Load it with [bixverse::load_h5ad()].
#'
#' @param quiet Boolean. If the download shall be quiet.
#'
#' @returns String. The path to the h5ad file.
#'
#' @export
#'
#' @references Ahern, et al., Cell, 2022; Jiang, et al., Cell, 2026
#'
#' @examples
#' \dontrun{
#' # pulls the archive into the session tempdir()
#' path <- download_ahern_covid()
#' }
download_ahern_covid <- function(quiet = FALSE) {
  temp_dir <- tempdir()
  dest_file <- file.path(temp_dir, "ahern_covid.h5ad.gz")
  urls <- .data_urls("ahern_covid.h5ad.gz")

  .download_with_retry(urls, dest_file, quiet = quiet)
  R.utils::gunzip(dest_file, remove = TRUE)

  file.path(temp_dir, "ahern_covid.h5ad")
}
