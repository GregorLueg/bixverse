# meta cell analysis methods ---------------------------------------------------

## aucell ----------------------------------------------------------------------

#' @method aucell_sc MetaCells
#'
#' @export
S7::method(aucell_sc, MetaCells) <- function(
  object,
  gs_list,
  aucell_params = params_sc_aucell(),
  streaming = NULL,
  .verbose = TRUE
) {
  # checks
  checkmate::assertTRUE(S7::S7_inherits(object, MetaCells))
  signed <- .assert_gene_sets(gs_list)
  assertScAucellParams(aucell_params)
  checkmate::qassert(streaming, c("B1", "0"))
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  sparse_data <- mc_counts_to_list(object)

  auc_res <- if (signed) {
    rs_mc_aucell_signed(
      sparse_data = sparse_data,
      gs_list = .signature_indices(object, gs_list),
      aucell_params = aucell_params,
      verbose = parse_verbosity(.verbose)
    )
  } else {
    rs_mc_aucell(
      sparse_data = sparse_data,
      gs_list = purrr::map(gs_list, \(e) {
        get_gene_indices(x = object, gene_ids = e, rust_index = TRUE)
      }),
      aucell_params = aucell_params,
      verbose = parse_verbosity(.verbose)
    )
  }

  colnames(auc_res) <- names(gs_list)
  rownames(auc_res) <- S7::prop(object, "obs_table")$meta_cell_id

  return(auc_res)
}

## ucell -----------------------------------------------------------------------

# generics found in base_generics_sc.R

#' @method ucell_sc MetaCells
#'
#' @export
S7::method(ucell_sc, MetaCells) <- function(
  object,
  gs_list,
  ucell_params = params_sc_ucell(),
  streaming = NULL,
  .verbose = TRUE
) {
  # checks
  checkmate::assertTRUE(S7::S7_inherits(object, MetaCells))
  .assert_gene_sets(gs_list)
  assertScUcellParams(ucell_params)
  checkmate::qassert(streaming, c("B1", "0"))
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  ucell_res <- rs_mc_ucell(
    sparse_data = mc_counts_to_list(object),
    gs_list = .signature_indices(object, gs_list),
    ucell_params = ucell_params,
    verbose = parse_verbosity(.verbose)
  )

  colnames(ucell_res) <- names(gs_list)
  rownames(ucell_res) <- S7::prop(object, "obs_table")$meta_cell_id

  ucell_res
}

## vision ----------------------------------------------------------------------

### calculate the scores -------------------------------------------------------

# generics found in base_generics_sc.R

#' @method vision_sc MetaCells
#'
#' @export
S7::method(vision_sc, MetaCells) <- function(
  object,
  gs_list,
  streaming = NULL,
  .verbose = TRUE
) {
  # checks
  checkmate::assertTRUE(S7::S7_inherits(object, MetaCells))
  checkmate::assertList(gs_list, types = "list", names = "named")
  checkmate::qassert(streaming, c("B1", "0"))
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  vision_gs_clean <- purrr::map(gs_list, \(ls) {
    lapply(ls, FUN = get_gene_indices, x = object, rust_index = TRUE)
  })

  vision_res <- rs_mc_vision(
    sparse_data = mc_counts_to_list(object),
    gs_list = vision_gs_clean,
    verbose = parse_verbosity(.verbose)
  )

  colnames(vision_res) <- names(gs_list)
  rownames(vision_res) <- S7::prop(object, "obs_table")$meta_cell_id

  return(vision_res)
}

### ulm / mlm ------------------------------------------------------------------

# generics found in base_generics_sc.R

#' @method lm_activity_sc MetaCells
#'
#' @export
S7::method(lm_activity_sc, MetaCells) <- function(
  object,
  net,
  lm_params = params_lm_activity(),
  .verbose = TRUE
) {
  # checks
  checkmate::assertTRUE(S7::S7_inherits(object, MetaCells))
  checkmate::assertDataFrame(net)
  assertLmActivityParams(lm_params)
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  gs_list <- prep_lm_network(
    net = net,
    features = S7::prop(object, "var_table")$gene_id,
    tmin = lm_params$tmin
  )
  if (is.null(gs_list)) {
    return(NULL)
  }

  res <- rs_mc_lm_activity(
    sparse_data = mc_counts_to_list(object),
    gs_list = gs_list,
    lm_params = lm_params,
    verbose = parse_verbosity(.verbose)
  )

  dim_names <- list(
    S7::prop(object, "obs_table")$meta_cell_id,
    names(gs_list)
  )
  dimnames(res$es) <- dim_names

  if (is.null(res$p_values)) {
    return(res$es)
  }

  dimnames(res$p_values) <- dim_names
  list(
    es = res$es,
    pvals = res$p_values,
    fdr = lm_padj_per_obs(res$p_values)
  )
}

### vision with auto-correlation -----------------------------------------------

# generics found in base_generics_sc.R

#' @method vision_w_autocor_sc MetaCells
#'
#' @export
S7::method(vision_w_autocor_sc, MetaCells) <- function(
  object,
  gs_list,
  embd_to_use,
  no_embd_to_use = NULL,
  use_knn = TRUE,
  vision_params = params_sc_vision(),
  streaming = NULL,
  random_seed = 42L,
  .verbose = TRUE
) {
  # checks
  checkmate::assertTRUE(S7::S7_inherits(object, MetaCells))
  checkmate::assertList(gs_list, types = "list", names = "named")
  checkmate::qassert(embd_to_use, "S1")
  checkmate::qassert(no_embd_to_use, c("I1", "0"))
  checkmate::qassert(use_knn, "B1")
  assertScVisionParams(vision_params)
  checkmate::qassert(streaming, c("B1", "0"))
  checkmate::qassert(random_seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  # scores cover every meta cell and every gene, so only the embedding and the
  # kNN are taken off the prep
  prepped <- .prep_mc_embd_knn(
    object = object,
    embd_to_use = embd_to_use,
    use_knn = use_knn,
    no_embd_to_use = no_embd_to_use,
    cells_to_take = NULL,
    genes_to_take = NULL
  )

  vision_gs_clean <- purrr::map(gs_list, \(ls) {
    lapply(ls, FUN = get_gene_indices, x = object, rust_index = TRUE)
  })

  if (.verbose) {
    message(sprintf(
      "Generating %i random gene set clusters with a total of %s permutations.",
      vision_params$n_cluster,
      vision_params$n_perm
    ))
  }

  c(random_gs, cluster_membership) %<-%
    with(
      vision_params,
      .generate_null_perm_gs(
        gs_list = gs_list,
        expr_genes = S7::prop(object, "var_table")$gene_id,
        n_perm = n_perm,
        n_comp = n_cluster,
        random_seed = random_seed
      )
    )

  random_gs_clean <- purrr::map(random_gs, \(rs) {
    lapply(
      rs,
      FUN = function(ls) {
        lapply(ls, FUN = get_gene_indices, x = object, rust_index = TRUE)
      }
    )
  })

  vision_res <- rs_mc_vision_with_autocorrelation(
    sparse_data = mc_counts_to_list(object),
    embd = prepped$embd,
    knn_data = prepped$knn_data,
    gs_list = vision_gs_clean,
    random_gs_list = random_gs_clean,
    vision_params = vision_params,
    cluster_membership = as.integer(cluster_membership),
    verbose = parse_verbosity(.verbose),
    seed = random_seed
  )

  auto_cor_dt <- data.table::as.data.table(vision_res$autocor_res)[,
    gene_set_name := names(vision_gs_clean)
  ][, c("gene_set_name", "auto_cor", "p_val", "fdr"), with = FALSE]

  vision_matrix <- vision_res$vision_mat

  colnames(vision_matrix) <- names(gs_list)
  rownames(vision_matrix) <- S7::prop(object, "obs_table")$meta_cell_id

  result <- list(vision_matrix = vision_matrix, auto_cor_dt = auto_cor_dt)

  return(result)
}

## hotspot ---------------------------------------------------------------------

### auto-correlation -----------------------------------------------------------

# generics found in methods_sc_pathways.R

#' @method hotspot_autocor_sc MetaCells
#'
#' @export
S7::method(hotspot_autocor_sc, MetaCells) <- function(
  object,
  embd_to_use = "pca",
  use_knn = TRUE,
  hotspot_params = params_sc_hotspot(),
  no_embd_to_use = NULL,
  cells_to_take = NULL,
  genes_to_take = NULL,
  streaming = NULL,
  random_seed = 42L,
  .verbose = TRUE
) {
  # checks
  checkmate::assertTRUE(S7::S7_inherits(object, MetaCells))
  checkmate::qassert(embd_to_use, "S1")
  checkmate::qassert(use_knn, "B1")
  assertScHotspotParams(hotspot_params)
  checkmate::qassert(no_embd_to_use, c("0", "I1"))
  checkmate::qassert(cells_to_take, c("S+", "0"))
  checkmate::qassert(genes_to_take, c("S+", "0"))
  checkmate::qassert(streaming, c("B1", "0"))
  checkmate::qassert(random_seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  c(embd, cells_to_take, genes_to_take, knn_data) %<-%
    .prep_mc_embd_knn(
      object = object,
      embd_to_use = embd_to_use,
      use_knn = use_knn,
      no_embd_to_use = no_embd_to_use,
      cells_to_take = cells_to_take,
      genes_to_take = genes_to_take
    )

  hotspot_auto_cor <- rs_mc_hotspot_autocor(
    sparse_data = mc_counts_to_list(object),
    embd = embd,
    knn_data = knn_data,
    hotspot_params = hotspot_params,
    cells_to_keep = get_cell_indices(
      object,
      cell_ids = cells_to_take,
      rust_index = TRUE
    ),
    genes_to_use = get_gene_indices(
      object,
      gene_ids = genes_to_take,
      rust_index = TRUE
    ),
    verbose = parse_verbosity(.verbose),
    seed = random_seed
  )

  gene_ids <- S7::prop(object, "var_table")$gene_id[
    as.integer(hotspot_auto_cor$gene_idx) + 1L
  ]

  hotspot_auto_cor_dt <- data.table::as.data.table(hotspot_auto_cor)[,
    gene_id := gene_ids
  ][, c("gene_id", "gearys_c", "z_score", "pval", "fdr")]

  return(hotspot_auto_cor_dt)
}

### gene <> gene local correlations --------------------------------------------

#' @method hotspot_gene_cor_sc MetaCells
#'
#' @export
S7::method(hotspot_gene_cor_sc, MetaCells) <- function(
  object,
  embd_to_use = "pca",
  use_knn = TRUE,
  hotspot_params = params_sc_hotspot(),
  no_embd_to_use = NULL,
  cells_to_take = NULL,
  genes_to_take = NULL,
  streaming = NULL,
  working_mem_gb = 4,
  random_seed = 42L,
  .verbose = TRUE
) {
  # checks
  checkmate::assertTRUE(S7::S7_inherits(object, MetaCells))
  checkmate::qassert(embd_to_use, "S1")
  checkmate::qassert(use_knn, "B1")
  assertScHotspotParams(hotspot_params)
  checkmate::qassert(no_embd_to_use, c("0", "I1"))
  checkmate::qassert(cells_to_take, c("S+", "0"))
  checkmate::qassert(genes_to_take, c("S+", "0"))
  checkmate::qassert(streaming, c("B1", "0"))
  checkmate::qassert(random_seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  c(embd, cells_to_take, genes_to_take, knn_data) %<-%
    .prep_mc_embd_knn(
      object = object,
      embd_to_use = embd_to_use,
      use_knn = use_knn,
      no_embd_to_use = no_embd_to_use,
      cells_to_take = cells_to_take,
      genes_to_take = genes_to_take
    )
  # unknown genes would be dropped by get_gene_indices() and shift the labels
  genes_to_take <- .match_features(genes_to_take, get_gene_names(object))

  hotspot_gene_cor <- rs_mc_hotspot_gene_cor(
    sparse_data = mc_counts_to_list(object),
    embd = embd,
    knn_data = knn_data,
    hotspot_params = hotspot_params,
    cells_to_keep = get_cell_indices(
      object,
      cell_ids = cells_to_take,
      rust_index = TRUE
    ),
    genes_to_use = get_gene_indices(
      object,
      gene_ids = genes_to_take,
      rust_index = TRUE
    ),
    verbose = parse_verbosity(.verbose),
    seed = random_seed
  )

  hotspot_obj <- new_sc_hotspot_res(
    hotspot_res = hotspot_gene_cor,
    used_genes = genes_to_take,
    used_cells = cells_to_take
  )

  return(hotspot_obj)
}

## scenic ----------------------------------------------------------------------

### filtering ------------------------------------------------------------------

#' @method scenic_gene_filter_sc MetaCells
#'
#' @export
S7::method(scenic_gene_filter_sc, MetaCells) <- function(
  object,
  scenic_params = params_scenic(),
  cells_to_take = NULL,
  .verbose = TRUE
) {
  # checks
  checkmate::assertTRUE(S7::S7_inherits(object, MetaCells))
  assertScenicParams(scenic_params)
  checkmate::qassert(cells_to_take, c("S+", "0"))
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  cell_indices <- if (is.null(cells_to_take)) {
    NULL
  } else {
    get_cell_indices(object, cell_ids = cells_to_take, rust_index = FALSE)
  }

  counts <- get_sc_counts(
    object,
    assay = "raw",
    cell_indices = cell_indices
  )

  total_counts <- Matrix::colSums(counts)
  expressed_frac <- Matrix::colSums(counts != 0) / nrow(counts)

  passing <- which(
    total_counts >= scenic_params$min_counts &
      expressed_frac >= scenic_params$min_cells
  )

  if (.verbose) {
    message(sprintf(
      "SCENIC gene filter: %d / %d genes pass.",
      length(passing),
      ncol(counts)
    ))
  }

  passing_gene_ids <- S7::prop(object, "var_table")$gene_id[passing]

  return(passing_gene_ids)
}

### scenic grn -----------------------------------------------------------------

#' @method scenic_grn_sc MetaCells
#'
#' @export
S7::method(scenic_grn_sc, MetaCells) <- function(
  object,
  tf_ids,
  scenic_params = params_scenic(),
  genes_to_take = NULL,
  cells_to_take = NULL,
  streaming = NULL,
  random_seed = 42L,
  .verbose = TRUE
) {
  # checks
  checkmate::assertTRUE(S7::S7_inherits(object, MetaCells))
  checkmate::qassert(tf_ids, "S+")
  assertScenicParams(scenic_params)
  checkmate::qassert(genes_to_take, c("S+", "0"))
  checkmate::qassert(cells_to_take, c("S+", "0"))
  checkmate::qassert(streaming, c("B1", "0"))
  checkmate::qassert(random_seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  # resolve cells
  cell_indices <- if (is.null(cells_to_take)) {
    NULL
  } else {
    get_cell_indices(object, cell_ids = cells_to_take, rust_index = FALSE)
  }

  # reduce this here for meta cells...
  if (scenic_params$min_samples_leaf >= 20) {
    if (.verbose) {
      message(paste(
        "The mean leafs per sample is set quite high for meta cells.",
        "Reducing to 10L."
      ))
    }
    scenic_params$min_samples_leaf <- 10L
  }

  # resolve target genes
  if (is.null(genes_to_take)) {
    if (.verbose) {
      message("No target genes supplied, running gene filter...")
    }
    genes_to_take <- scenic_gene_filter_sc(
      object,
      scenic_params = scenic_params,
      cells_to_take = cells_to_take,
      .verbose = .verbose
    )
  }

  all_gene_names <- S7::prop(object, "var_table")$gene_id

  # a supplied `genes_to_take` can name genes the object does not hold.
  # `get_gene_indices()` drops those silently, which would leave the row labels
  # of the importance matrix below one longer than the matrix itself
  genes_to_take <- .match_features(genes_to_take, all_gene_names)

  gene_idx <- get_gene_indices(
    object,
    gene_ids = genes_to_take,
    rust_index = FALSE
  )

  # resolve TFs
  tf_found <- tf_ids[tf_ids %in% all_gene_names]
  n_dropped <- length(tf_ids) - length(tf_found)
  if (n_dropped > 0 && .verbose) {
    warning(sprintf(
      "%d TF identifier(s) not found in the object and dropped.",
      n_dropped
    ))
  }

  if (length(tf_found) == 0) {
    stop("No provided TF identifiers match genes in the object.")
  }

  # TFs that survived the gene filter
  tf_in_targets <- intersect(tf_found, genes_to_take)

  if (length(tf_in_targets) == 0) {
    stop(
      "No TFs remain after intersecting with target gene indices. ",
      "Consider relaxing min_counts / min_cells thresholds."
    )
  }

  # subset matrix to filter-passing genes (and selected cells if any)
  sparse_data <- mc_counts_to_list(
    object,
    cell_indices = cell_indices,
    gene_indices = gene_idx
  )

  # 0-indexed positions within the filtered matrix
  gene_indices_rust <- seq_along(genes_to_take) - 1L
  tf_indices_rust <- match(tf_in_targets, genes_to_take) - 1L

  if (.verbose) {
    n_cells <- if (is.null(cell_indices)) {
      S7::prop(object, "dims")[1]
    } else {
      length(cell_indices)
    }
    message(sprintf(
      "SCENIC: %d target genes, %d TFs, %d cells",
      length(gene_indices_rust),
      length(tf_indices_rust),
      n_cells
    ))
  }

  importance_matrix <- rs_mc_scenic(
    sparse_data = sparse_data,
    tf_indices = as.integer(tf_indices_rust),
    scenic_params = scenic_params,
    seed = random_seed,
    verbose = parse_verbosity(.verbose)
  )

  rownames(importance_matrix) <- genes_to_take
  colnames(importance_matrix) <- tf_in_targets

  result <- new_scenic_grn(
    importance_matrix = importance_matrix,
    gene_ids = genes_to_take,
    tf_ids = tf_in_targets,
    params = scenic_params
  )

  return(result)
}

## nmf -------------------------------------------------------------------------

### helpers --------------------------------------------------------------------

#' Resolve cell and gene selection for NMF on MetaCells
#'
#' @param object `MetaCells` class.
#' @param cell_ids Optional string vector. The cells to include.
#' @param gene_ids Optional string vector. The genes to include.
#'
#' @returns A list with the following items:
#' \itemize{
#'  \item cell_indices - The Rust-based cell indices.
#'  \item gene_indices - The Rust-based gene indices.
#'  \item cell_ids - The cell identifiers (1-based)
#'  \item gene_ids - The gene identifiers (1-based).
#' }
#'
#' @keywords internal
#'
#' @keywords internal
.resolve_mc_nmf_selection <- function(object, cell_ids, gene_ids) {
  checkmate::assertTRUE(S7::S7_inherits(object, MetaCells))
  checkmate::qassert(cell_ids, c("S+", "0"))
  checkmate::qassert(gene_ids, c("S+", "0"))

  obs_table <- S7::prop(object, "obs_table")
  var_table <- S7::prop(object, "var_table")

  cell_indices_1b <- if (is.null(cell_ids)) {
    seq_len(nrow(obs_table))
  } else {
    get_cell_indices(object, cell_ids = cell_ids, rust_index = FALSE)
  }

  gene_indices_1b <- if (is.null(gene_ids)) {
    get_hvg(object) + 1L
  } else {
    get_gene_indices(object, gene_ids = gene_ids, rust_index = FALSE)
  }

  resolved_cell_ids <- obs_table$meta_cell_id[cell_indices_1b]
  resolved_gene_ids <- var_table$gene_id[gene_indices_1b]

  list(
    cell_indices_1b = as.integer(cell_indices_1b),
    gene_indices_1b = as.integer(gene_indices_1b),
    # Rust-side 0-based for storage on the result class
    cell_indices_rust = as.integer(cell_indices_1b - 1L),
    cell_ids = resolved_cell_ids,
    gene_ids = resolved_gene_ids
  )
}

### methods --------------------------------------------------------------------

#' @method nmf_sc MetaCells
#'
#' @export
S7::method(nmf_sc, MetaCells) <- function(
  object,
  k,
  cell_ids = NULL,
  gene_ids = NULL,
  preprocessing = "none",
  use_second_layer = TRUE,
  nmf_hals_params = params_nmf_hals(),
  seed = 42L,
  .verbose = TRUE
) {
  checkmate::assertTRUE(S7::S7_inherits(object, MetaCells))
  checkmate::qassert(k, "I1[1,)")
  checkmate::qassert(cell_ids, c("0", "S+"))
  checkmate::qassert(gene_ids, c("0", "S+"))
  checkmate::assertChoice(preprocessing, c("none", "sd", "sqrt_sd"))
  checkmate::qassert(use_second_layer, "B1")
  assertNmfHalsParams(nmf_hals_params)
  checkmate::qassert(seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  sel <- .resolve_mc_nmf_selection(object, cell_ids, gene_ids)

  count_list <- mc_counts_to_list(
    object = object,
    cell_indices = sel$cell_indices_1b,
    gene_indices = sel$gene_indices_1b
  )

  nmf_res <- rs_nmf_single_mc(
    sparse_data = count_list,
    k = k,
    preprocessing = preprocessing,
    use_second_layer = use_second_layer,
    nmf_hals_params = nmf_hals_params,
    seed = seed,
    verbose = parse_verbosity(.verbose)
  )

  params <- c(
    nmf_hals_params,
    list(
      k = k,
      preprocessing = preprocessing,
      use_second_layer = use_second_layer,
      seed = seed
    )
  )

  new_nmf_result(
    nmf_res = nmf_res,
    gene_ids = sel$gene_ids,
    cell_ids = sel$cell_ids,
    cell_indices = sel$cell_indices_rust,
    source_class = "MetaCells",
    params = params
  )
}


#' @method stabilised_nmf_sc MetaCells
#'
#' @export
S7::method(stabilised_nmf_sc, MetaCells) <- function(
  object,
  k,
  cell_ids = NULL,
  gene_ids = NULL,
  preprocessing = "none",
  use_second_layer = TRUE,
  nmf_hals_params = params_nmf_hals(),
  n_runs = 30L,
  seed = 42L,
  .verbose = TRUE
) {
  checkmate::assertTRUE(S7::S7_inherits(object, MetaCells))
  checkmate::qassert(k, "I1[1,)")
  checkmate::qassert(cell_ids, c("0", "S+"))
  checkmate::qassert(gene_ids, c("0", "S+"))
  checkmate::assertChoice(preprocessing, c("none", "sd", "sqrt_sd"))
  checkmate::qassert(use_second_layer, "B1")
  assertNmfHalsParams(nmf_hals_params)
  checkmate::qassert(n_runs, "I1[1,)")
  checkmate::qassert(seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  sel <- .resolve_mc_nmf_selection(object, cell_ids, gene_ids)

  count_list <- mc_counts_to_list(
    object = object,
    cell_indices = sel$cell_indices_1b,
    gene_indices = sel$gene_indices_1b
  )

  nmf_res <- rs_nmf_multi_mc(
    sparse_data = count_list,
    k = k,
    preprocessing = preprocessing,
    use_second_layer = use_second_layer,
    nmf_hals_params = nmf_hals_params,
    n_runs = n_runs,
    seed = seed,
    verbose = parse_verbosity(.verbose)
  )

  params <- c(
    nmf_hals_params,
    list(
      k = k,
      preprocessing = preprocessing,
      use_second_layer = use_second_layer,
      n_runs = n_runs,
      seed = seed
    )
  )

  new_stabilised_nmf_result(
    nmf_res = nmf_res,
    gene_ids = sel$gene_ids,
    cell_ids = sel$cell_ids,
    cell_indices = sel$cell_indices_rust,
    source_class = "MetaCells",
    params = params
  )
}

#' @method consensus_nmf_sc MetaCells
#'
#' @export
S7::method(consensus_nmf_sc, MetaCells) <- function(
  object,
  k,
  cell_ids = NULL,
  gene_ids = NULL,
  preprocessing = "none",
  use_second_layer = TRUE,
  nmf_hals_params = params_nmf_hals(),
  nmf_consensus_params = params_nmf_consensus(),
  n_runs = 30L,
  seed = 42L,
  .verbose = TRUE
) {
  checkmate::assertTRUE(S7::S7_inherits(object, MetaCells))
  checkmate::qassert(k, "I1[2,)")
  checkmate::qassert(cell_ids, c("0", "S+"))
  checkmate::qassert(gene_ids, c("0", "S+"))
  checkmate::assertChoice(preprocessing, c("none", "sd", "sqrt_sd"))
  checkmate::qassert(use_second_layer, "B1")
  assertNmfHalsParams(nmf_hals_params)
  assertNmfConsensusParams(nmf_consensus_params)
  checkmate::qassert(n_runs, "I1[2,)")
  checkmate::qassert(seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  sel <- .resolve_mc_nmf_selection(object, cell_ids, gene_ids)

  .warn_consensus_target_w(
    nmf_consensus_params,
    n_samples = length(sel$cell_indices_1b),
    k = k,
    n_runs = n_runs
  )

  count_list <- mc_counts_to_list(
    object = object,
    cell_indices = sel$cell_indices_1b,
    gene_indices = sel$gene_indices_1b
  )

  nmf_res <- .run_consensus_nmf(
    .rs_call = rs_nmf_consensus_mc,
    nmf_consensus_params = nmf_consensus_params,
    seed = seed,
    sparse_data = count_list,
    k = k,
    preprocessing = preprocessing,
    use_second_layer = use_second_layer,
    nmf_hals_params = nmf_hals_params,
    n_runs = n_runs,
    verbose = parse_verbosity(.verbose)
  )

  params <- c(
    nmf_hals_params,
    list(
      k = k,
      preprocessing = preprocessing,
      use_second_layer = use_second_layer,
      nmf_consensus_params = nmf_consensus_params,
      n_runs = n_runs,
      seed = seed
    )
  )

  new_consensus_nmf_result(
    nmf_res = nmf_res,
    gene_ids = sel$gene_ids,
    cell_ids = sel$cell_ids,
    cell_indices = sel$cell_indices_rust,
    source_class = "MetaCells",
    params = params
  )
}

#' @method nmf_k_sweep_sc MetaCells
#'
#' @export
S7::method(nmf_k_sweep_sc, MetaCells) <- function(
  object,
  k_range,
  cell_ids = NULL,
  gene_ids = NULL,
  preprocessing = "none",
  use_second_layer = TRUE,
  nmf_hals_params = params_nmf_hals(),
  nmf_consensus_params = params_nmf_consensus(),
  n_runs = 30L,
  seed = 42L,
  .verbose = TRUE
) {
  checkmate::assertTRUE(S7::S7_inherits(object, MetaCells))
  k_range <- .assert_nmf_k_range(k_range)
  checkmate::qassert(cell_ids, c("0", "S+"))
  checkmate::qassert(gene_ids, c("0", "S+"))
  checkmate::assertChoice(preprocessing, c("none", "sd", "sqrt_sd"))
  checkmate::qassert(use_second_layer, "B1")
  assertNmfHalsParams(nmf_hals_params)
  assertNmfConsensusParams(nmf_consensus_params)
  checkmate::qassert(n_runs, "I1[2,)")
  checkmate::qassert(seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  sel <- .resolve_mc_nmf_selection(object, cell_ids, gene_ids)

  .warn_consensus_target_w(
    nmf_consensus_params,
    n_samples = length(sel$cell_indices_1b),
    k = max(k_range),
    n_runs = n_runs
  )

  count_list <- mc_counts_to_list(
    object = object,
    cell_indices = sel$cell_indices_1b,
    gene_indices = sel$gene_indices_1b
  )

  sweep_res <- rs_nmf_k_sweep_mc(
    sparse_data = count_list,
    k_range = k_range,
    preprocessing = preprocessing,
    use_second_layer = use_second_layer,
    nmf_hals_params = nmf_hals_params,
    nmf_consensus_params = .inject_consensus_seed(nmf_consensus_params, seed),
    n_runs = n_runs,
    seed = seed,
    verbose = parse_verbosity(.verbose)
  )

  new_nmf_k_sweep_result(
    sweep_res = sweep_res,
    source_class = "MetaCells",
    params = c(
      nmf_hals_params,
      list(
        k_range = k_range,
        preprocessing = preprocessing,
        use_second_layer = use_second_layer,
        nmf_consensus_params = nmf_consensus_params,
        n_runs = n_runs,
        seed = seed
      )
    )
  )
}

## dialogue --------------------------------------------------------------------

# generic found in base_generics_sc.R

#' @method dialogue_sc MetaCells
#'
#' @export
S7::method(dialogue_sc, MetaCells) <- function(
  object,
  cell_type_col,
  sample_col,
  features,
  quality_col = NULL,
  gene_ids = NULL,
  pmd_params = params_dialogue_pmd(),
  hlm_params = params_dialogue_hlm(),
  refine_params = params_dialogue_refine(),
  .verbose = TRUE
) {
  # checks
  checkmate::assertTRUE(S7::S7_inherits(object, MetaCells))
  checkmate::qassert(cell_type_col, "S1")
  checkmate::qassert(sample_col, "S1")
  checkmate::assertList(features, names = "named")
  checkmate::qassert(quality_col, c("S1", "0"))
  checkmate::qassert(gene_ids, c("S+", "0"))
  assertDialoguePmdParams(pmd_params)
  assertDialogueHlmParams(hlm_params)
  assertDialogueRefineParams(refine_params)
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  obs <- S7::prop(object, "obs_table")

  prepped <- .prep_dialogue_inputs(
    object = object,
    obs = obs,
    cell_type_col = cell_type_col,
    sample_col = sample_col,
    features = features,
    quality_col = quality_col,
    cell_id_col = "meta_cell_id",
    # meta cells carry no `lib_size`, but the raw counts are in memory
    default_quality = as.numeric(Matrix::rowSums(
      S7::prop(object, "data")[["raw"]]
    ))
  )

  dialogue_res <- rs_mc_dialogue(
    sparse_data = mc_counts_to_list(object),
    cell_type_indices = prepped$cell_type_indices,
    features = prepped$features,
    sample_ids = prepped$sample_ids,
    cell_quality = prepped$cell_quality,
    gene_indices = .resolve_dialogue_genes(object, gene_ids),
    dialogue_params = c(pmd_params, hlm_params, refine_params),
    verbose = parse_verbosity(.verbose)
  )

  new_dialogue_result(
    dialogue_res = dialogue_res,
    prepped = prepped,
    gene_names = S7::prop(object, "var_table")$gene_id,
    source_class = "MetaCells",
    params = list(
      cell_type_col = cell_type_col,
      sample_col = sample_col,
      quality_col = quality_col,
      pmd_params = pmd_params,
      hlm_params = hlm_params,
      refine_params = refine_params
    )
  )
}

## nebula ----------------------------------------------------------------------

#' Run NEBULA on meta cells
#'
#' @description
#' Fits NEBULA's negative binomial gamma mixed model over aggregated counts.
#' The arithmetic is [bixverse::nebula_sc()] verbatim, only the counts come out
#' of memory rather than the streamed store, and the fit is much cheaper
#' because there are far fewer rows.
#'
#' What changes is the interpretation, not the numerics. The cell-level
#' overdispersion becomes the spread between aggregates within a subject rather
#' than between cells, so it is smaller and it absorbs whatever the aggregation
#' smoothed away. The subject-level term keeps its meaning. Read the two as a
#' variance decomposition over meta cells and do not compare them against a
#' single cell run.
#'
#' @param object `MetaCells` class.
#' @param subject_col String. The column in the obs table holding the subject
#' (donor) identifier. This is what the random effect is over.
#' @param design Formula. The experimental design, evaluated against the obs
#' table, e.g. `~ condition` or `~ condition + age`. Include the intercept.
#' @param coef Optional integer or character. Which coefficient of the design
#' the Wald test reports, as a 1-based column position or a column name.
#' Defaults to the last column.
#' @param contrast Optional numeric vector. One weight per design column.
#' Mutually exclusive with `coef`.
#' @param genes_to_use Optional character vector. The genes to fit. Defaults to
#' every gene in the object.
#' @param cells_to_use Optional character vector. Meta cell identifiers
#' (`meta_cell_id`) to fit. Defaults to every meta cell. Identifiers that cannot
#' be matched are dropped with a warning.
#' @param offset Optional numeric vector. Strictly positive scaling factor per
#' meta cell, aligned to the meta cells that survive the design. Defaults to
#' `NULL`, which uses the aggregated library sizes.
#' @param nebula_params A list, see [bixverse::params_nebula()]. See
#' [bixverse::nebula_sc()] for the individual elements.
#' @param .verbose Boolean or integer. Controls verbosity and returns run
#' times. `FALSE` -> quiet, `TRUE` or `1L` -> normal verbosity, `2L` ->
#' detailed verbosity.
#'
#' @returns A `ScNebula` class, see `new_sc_nebula_res()`.
#'
#' @references He, et al., Commun Biol, 2021
#'
#' @export
#'
#' @examples
#' # differential expression over meta cells with a donor random effect
#' sc <- demo_single_cells(
#'   syn_data_params = params_sc_synthetic_data(
#'     n_cells = 2000L,
#'     n_genes = 50L,
#'     n_samples = 6L,
#'     sample_bias = "even"
#'   )
#' )
#' mc <- generate_bt_meta_cells_sc(
#'   sc,
#'   sc_meta_cell_params = params_sc_bt_metacells(target_no_metacells = 100L),
#'   .verbose = FALSE
#' )
#' # the meta cell obs carries no donor labels, so vote them over
#' sample_id <- sc[["sample_id"]]$sample_id
#' mc[["sample_id"]] <- vapply(
#'   mc[[]]$original_cell_idx,
#'   function(idx) names(which.max(table(sample_id[idx]))),
#'   character(1)
#' )
#' mc[["condition"]] <- ifelse(
#'   mc[["sample_id"]]$sample_id %in% c("sample_1", "sample_2", "sample_3"),
#'   "ctr",
#'   "trt"
#' )
#' res <- nebula_mc(
#'   mc,
#'   subject_col = "sample_id",
#'   design = ~condition,
#'   .verbose = FALSE
#' )
#' head(res$results)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
nebula_mc <- S7::new_generic(
  name = "nebula_mc",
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

#' @method nebula_mc MetaCells
#'
#' @export
S7::method(nebula_mc, MetaCells) <- function(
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
  checkmate::assertTRUE(S7::S7_inherits(object, MetaCells))
  checkmate::qassert(subject_col, "S1")
  checkmate::assertFormula(design)
  checkmate::qassert(genes_to_use, c("0", "S+"))
  checkmate::qassert(cells_to_use, c("0", "S+"))
  checkmate::qassert(offset, c("0", "N+"))
  assertNebulaParams(nebula_params)
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  obs <- get_sc_obs(object)

  # subject_ids below is sized off the full table, so filter a copy
  obs_fit <- if (is.null(cells_to_use)) {
    obs
  } else {
    .nebula_select_rows(obs, id_col = "meta_cell_id", ids = cells_to_use)
  }

  inputs <- .nebula_design(
    obs = obs_fit,
    design = design,
    subject_col = subject_col
  )
  tested <- .resolve_tested_sc(
    design = inputs$design_mat,
    coef = coef,
    contrast = contrast
  )

  # meta_cell_idx is 1-based and matches the row order of the count matrix
  metacells_to_keep <- as.integer(inputs$obs$meta_cell_idx - 1L)

  if (!is.null(offset)) {
    checkmate::assertNumeric(
      offset,
      len = length(metacells_to_keep),
      lower = .Machine$double.eps,
      any.missing = FALSE
    )
  }

  # one subject label per row of the matrix, not per selected meta cell
  subject_ids <- integer(nrow(obs))
  subject_ids[inputs$obs$meta_cell_idx] <- as.integer(inputs$subject_fct) - 1L

  gene_names <- S7::prop(object, "var_table")$gene_id

  gene_indices <- if (is.null(genes_to_use)) {
    seq_along(gene_names) - 1L
  } else {
    get_gene_indices(x = object, gene_ids = genes_to_use, rust_index = TRUE)
  }

  res <- rs_nebula_mc(
    sparse_data = mc_counts_to_list(object),
    metacells_to_keep = metacells_to_keep,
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
    n_cells = length(metacells_to_keep),
    n_subjects = nlevels(inputs$subject_fct),
    n_genes_requested = length(gene_indices),
    nebula_params = nebula_params
  )

  .nebula_res_to_class(
    res = res,
    gene_names = gene_names,
    design_mat = inputs$design_mat,
    params = params
  )
}
