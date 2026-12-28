# methods that work with signatures and/or generate them -----------------------

## module scoring --------------------------------------------------------------

#' Calculate module activity scores
#'
#' @description
#' Implements the approach from Tirosh et al into bixverse, i.e., the
#' AddModuleScore functionality from Seurat. For each module (gene set),
#' computes the average expression of genes in the set minus the average
#' expression of randomly selected control genes from the same expression bins.
#' Genes are binned based on their average expression across cells to ensure
#' controls are expression-matched.
#'
#' @param object `SingleCells` class.
#' @param gs_list Named list. The elements have the gene identifiers of the
#' respective gene sets.
#' @param n_bins Integer. Number of bins to use. Defaults to `24L`.
#' @param n_ctrl Integer. Number of control genes to use per gene for each gene
#' set. Defaults to `100L`.
#' @param seed Integer. The random seed.
#' @param streaming Optional Boolean. Shall the data be streamed in. Useful for
#' larger data sets where you wish to avoid loading in the whole data. If
#' `NULL`, will automatically detect.
#' @param .verbose Boolean or integer. Controls verbosity and returns run times.
#' `FALSE` -> quiet, `TRUE` or `1L` -> normal verbosity, `2L` -> detailed
#' verbosity.
#'
#' @returns Returns a `ScMatrixRes` with the module scores.
#'
#' @references
#' Tirosh et al, Science (2016)
#'
#' @export
#'
#' @examples
#' # score the three planted marker programmes per cell
#' sc <- demo_single_cells()
#' gs_list <- list(
#'   type_1 = sprintf("gene_%02d", 1:10),
#'   type_2 = sprintf("gene_%02d", 11:20),
#'   type_3 = sprintf("gene_%02d", 21:30)
#' )
#' res <- module_scores_sc(sc, gs_list = gs_list, n_ctrl = 5L, .verbose = FALSE)
#' dim(res)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
module_scores_sc <- S7::new_generic(
  name = "module_scores_sc",
  dispatch_args = "object",
  fun = function(
    object,
    gs_list,
    n_bins = 24L,
    n_ctrl = 100L,
    seed = 42L,
    streaming = NULL,
    .verbose = TRUE
  ) {
    S7::S7_dispatch()
  }
)

#' @method module_scores_sc SingleCells
#'
#' @export
S7::method(module_scores_sc, SingleCells) <- function(
  object,
  gs_list,
  n_bins = 24L,
  n_ctrl = 100L,
  seed = 42L,
  streaming = NULL,
  .verbose = TRUE
) {
  # checks
  checkmate::assertTRUE(S7::S7_inherits(object, SingleCells))
  checkmate::assertList(gs_list, types = "character", names = "named")
  checkmate::qassert(n_bins, "I1")
  checkmate::qassert(n_ctrl, "I1")
  checkmate::qassert(seed, "I1")
  checkmate::qassert(streaming, c("B1", "0"))
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  streaming <- auto_streaming(
    n_cells = nrow(object),
    streaming = streaming,
    .verbose = .verbose
  )

  # get the gene indices
  gs_list <- purrr::map(gs_list, \(e) {
    get_gene_indices(x = object, gene_ids = e, rust_index = TRUE)
  })

  # let's get rusty...
  module_res <- rs_module_scoring(
    f_path_cells = get_rust_count_cell_f_path(object),
    f_path_genes = get_rust_count_gene_f_path(object),
    gs_list = gs_list,
    cells_to_keep = get_cells_to_keep(object),
    nbin = n_bins,
    ctrl = n_ctrl,
    seed = seed,
    streaming = streaming,
    verbose = parse_verbosity(.verbose)
  )

  colnames(module_res) <- names(gs_list)
  rownames(module_res) <- get_cell_names(object, filtered = TRUE)

  module_res <- new_sc_matrix(
    res = module_res,
    cell_indices = get_cells_to_keep(object)
  )

  return(module_res)
}

## signed gene sets ------------------------------------------------------------

#' Check a list of plain or signed gene sets
#'
#' @param gs_list Named list. Character vectors, or lists with `pos` and/or
#' `neg`.
#'
#' @returns Boolean. Is any of the gene sets signed.
#'
#' @keywords internal
.assert_gene_sets <- function(gs_list) {
  checkmate::assertList(
    gs_list,
    types = c("character", "list"),
    names = "named",
    min.len = 1L
  )
  signed <- purrr::map_lgl(gs_list, is.list)
  purrr::iwalk(gs_list[signed], \(gs, name) {
    checkmate::assertList(gs, types = c("character", "null"), .var.name = name)
    checkmate::assertNames(
      names(gs),
      type = "unique",
      subset.of = c("pos", "neg"),
      .var.name = name
    )
  })

  any(signed)
}

#' Resolve plain or signed gene sets to 0-indexed genes
#'
#' @param object The object with the genes.
#' @param gs_list Named list, see [.assert_gene_sets()]. A plain gene set
#' becomes the positive half. Duplicated genes count once.
#'
#' @returns A list per gene set with `pos`, `neg` (0-indexed integers),
#' `n_missing_pos` and `n_missing_neg`. Genes that are not in the data warn, a
#' gene set without any gene in the data errors.
#'
#' @keywords internal
.signature_indices <- function(object, gs_list) {
  all_genes <- get_gene_names(object)

  res <- purrr::imap(gs_list, \(gs, name) {
    if (!is.list(gs)) {
      gs <- list(pos = gs)
    }
    pos <- match(unique(gs$pos), all_genes)
    neg <- match(unique(gs$neg), all_genes)
    if (all(is.na(c(pos, neg)))) {
      stop(sprintf("None of the genes of `%s` are in the data.", name))
    }
    list(
      pos = pos[!is.na(pos)] - 1L,
      neg = neg[!is.na(neg)] - 1L,
      n_missing_pos = sum(is.na(pos)),
      n_missing_neg = sum(is.na(neg))
    )
  })

  n_missing <- sum(purrr::map_int(res, \(x) x$n_missing_pos + x$n_missing_neg))
  if (n_missing > 0) {
    warning(sprintf(
      "A total of %i genes in the gene sets could not be matched.",
      n_missing
    ))
  }

  res
}

## aucell ----------------------------------------------------------------------

#' @method aucell_sc ScOrScSubset
#'
S7::method(aucell_sc, ScOrScSubset) <- function(
  object,
  gs_list,
  aucell_params = params_sc_aucell(),
  streaming = NULL,
  .verbose = TRUE
) {
  .check_rna_counts(object, "aucell_sc()", refuse = FALSE)
  # checks
  checkmate::assertTRUE(
    S7::S7_inherits(object, SingleCells) ||
      S7::S7_inherits(object, SingleCellsSubset)
  )
  signed <- .assert_gene_sets(gs_list)
  assertScAucellParams(aucell_params)
  checkmate::qassert(streaming, c("B1", "0"))
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  streaming <- auto_streaming(
    n_cells = nrow(object),
    streaming = streaming,
    .verbose = .verbose
  )

  auc_res <- if (signed) {
    rs_aucell_signed(
      f_path = get_rust_count_cell_f_path(object),
      gs_list = .signature_indices(object, gs_list),
      cells_to_keep = get_cells_to_keep(object),
      aucell_params = aucell_params,
      streaming = streaming,
      verbose = parse_verbosity(.verbose)
    )
  } else {
    rs_aucell(
      f_path = get_rust_count_cell_f_path(object),
      gs_list = purrr::map(gs_list, \(e) {
        get_gene_indices(x = object, gene_ids = e, rust_index = TRUE)
      }),
      cells_to_keep = get_cells_to_keep(object),
      aucell_params = aucell_params,
      streaming = streaming,
      verbose = parse_verbosity(.verbose)
    )
  }

  colnames(auc_res) <- names(gs_list)
  rownames(auc_res) <- get_cell_names(object, filtered = TRUE)

  auc_res <- new_sc_matrix(
    res = auc_res,
    cell_indices = get_cells_to_keep(object)
  )

  return(auc_res)
}

## ucell -----------------------------------------------------------------------

#' @method ucell_sc ScOrScSubset
#'
S7::method(ucell_sc, ScOrScSubset) <- function(
  object,
  gs_list,
  ucell_params = params_sc_ucell(),
  streaming = NULL,
  .verbose = TRUE
) {
  .check_rna_counts(object, "ucell_sc()", refuse = FALSE)
  # checks
  checkmate::assertTRUE(
    S7::S7_inherits(object, SingleCells) ||
      S7::S7_inherits(object, SingleCellsSubset)
  )
  .assert_gene_sets(gs_list)
  assertScUcellParams(ucell_params)
  checkmate::qassert(streaming, c("B1", "0"))
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  streaming <- auto_streaming(
    n_cells = nrow(object),
    streaming = streaming,
    .verbose = .verbose
  )

  ucell_res <- rs_ucell(
    f_path = get_rust_count_cell_f_path(object),
    gs_list = .signature_indices(object, gs_list),
    cells_to_keep = get_cells_to_keep(object),
    ucell_params = ucell_params,
    streaming = streaming,
    verbose = parse_verbosity(.verbose)
  )

  colnames(ucell_res) <- names(gs_list)
  rownames(ucell_res) <- get_cell_names(object, filtered = TRUE)

  new_sc_matrix(
    res = ucell_res,
    cell_indices = get_cells_to_keep(object)
  )
}

## smoothing -------------------------------------------------------------------

#' Smooth per-cell scores over the kNN graph
#'
#' @description
#' UCell's kNN smoothing, for any score matrix (UCell, AUCell, VISION, module
#' scores, ULM). Each cell becomes the weighted mean of itself and its `k`
#' nearest neighbours, the r-th neighbour weighted `(1 - decay)^r` and the cell
#' itself 1. Run [bixverse::find_neighbours_sc()] first.
#'
#' @param object `SingleCells`, `SingleCellsSubset` or `MetaCells` class. The
#' one the scores came from.
#' @param scores The scores, as returned by e.g. [bixverse::ucell_sc()].
#' @param k Integer. Neighbours to use, at most the ones in the kNN graph.
#' @param decay Numeric. Weight decay per neighbour rank, in `[0, 1]`. `0` is
#' the plain mean over the neighbourhood, `1` leaves the scores alone.
#' @param up_only Boolean. Keep the larger of the original and the smoothed
#' score.
#' @param suffix String. Appended to the column names, so that both versions
#' can sit in the obs table.
#'
#' @returns The smoothed scores, same class and shape as `scores`.
#'
#' @references Andreatta and Carmona, Bioinformatics, 2026
#'
#' @export
#'
#' @examples
#' # borrow signal from the neighbouring cells
#' sc <- demo_single_cells()
#' res <- ucell_sc(
#'   sc,
#'   gs_list = list(type_1 = get_gene_names(sc)[1:10]),
#'   ucell_params = params_sc_ucell(max_rank = 50L),
#'   .verbose = FALSE
#' )
#' head(get_data(smooth_scores_sc(sc, res)))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
smooth_scores_sc <- function(
  object,
  scores,
  k = 10L,
  decay = 0.1,
  up_only = FALSE,
  suffix = "_knn"
) {
  # checks
  is_mc <- S7::S7_inherits(object, MetaCells)
  checkmate::assertTRUE(
    is_mc ||
      S7::S7_inherits(object, SingleCells) ||
      S7::S7_inherits(object, SingleCellsSubset)
  )
  checkmate::qassert(k, "I1[1,)")
  checkmate::qassert(decay, "N1[0,1]")
  checkmate::qassert(up_only, "B1")
  checkmate::qassert(suffix, "S1")

  if (is_mc) {
    checkmate::assertMatrix(scores, mode = "numeric", col.names = "named")
    cells_match <- nrow(scores) == nrow(S7::prop(object, "obs_table"))
  } else {
    checkmate::assertClass(scores, "ScMatrixRes")
    assert_sc_state(object, artefacts = "knn")
    cells_match <- identical(
      as.integer(attr(scores, "cell_indices")),
      as.integer(get_cells_to_keep(object))
    )
  }
  if (!cells_match) {
    stop(paste(
      "The scores do not cover the current cells of `object`.",
      "Score again after changing the cell filter."
    ))
  }

  knn_mat <- get_knn_mat(object)
  if (is.null(knn_mat)) {
    stop("No kNN data found. Run find_neighbours_sc() first.")
  }
  checkmate::assertInt(k, upper = ncol(knn_mat))

  res <- rs_smooth_scores_knn(
    scores = matrix(as.numeric(scores), nrow = nrow(scores)),
    knn_mat = knn_mat,
    k = k,
    decay = decay,
    up_only = up_only
  )
  dimnames(res) <- list(rownames(scores), paste0(colnames(scores), suffix))

  if (is_mc) {
    return(res)
  }
  new_sc_matrix(res = res, cell_indices = attr(scores, "cell_indices"))
}

## vision ----------------------------------------------------------------------

### helper ---------------------------------------------------------------------

#' Generate random gene sets for VISION p-value calculations
#'
#' @description
#' This function will generate random gene sets given the provided gs_list.
#' Under the hood, it uses the same approach as in DeTomaso, et al. and does
#' not generate a random signature per given signature, but `n_comp`
#' representative ones based on size and balance (positive and negative genes)
#' via k-means clustering. The original gene sets are than matched to the
#' closest cluster. The authors observed that this sufficed to estimate
#' significance, see DeTomaso, et al.
#'
#' @param gs_list Named nested list for which to calculate the local
#' auto-correlations. The elements have the gene identifiers of the respective
#' gene sets and have the option to have a `"pos"` and `"neg"` gene sets. The
#' names need to be part of the variables of the `SingleCells` class.
#' @param expr_genes Character vector. Represents the genes expressed in the
#' experiment.
#' @param n_perm Integer. Number of random permutations to generate.
#' @param n_comp Integer. Number of k-means cluster to identify.
#' @param random_seed Integer. For reproducibility purposes.
#'
#' @returns A list with the following elements:
#' \itemize{
#'   \item random_signatures - Nested list representing the random permutations.
#'   \item clusters - Association of original gene set to random permutation
#'   set.
#' }
#'
#' @keywords internal
.generate_null_perm_gs <- function(
  gs_list,
  expr_genes,
  n_perm = 500L,
  n_comp = 5L,
  random_seed = 42L
) {
  # checks
  checkmate::assertList(gs_list, types = "list", names = "named")
  checkmate::qassert(expr_genes, "S+")
  checkmate::qassert(n_perm, "I1")
  checkmate::qassert(n_comp, "I1")
  checkmate::qassert(random_seed, "I1")

  # function
  sig_data_signed <- purrr::map(gs_list, \(gs) {
    all_genes <- c(gs$pos, gs$neg)
    signs <- c(rep(1, length(gs$pos)), rep(-1, length(gs$neg)))
    signs
  })

  sig_sizes <- purrr::map_dbl(sig_data_signed, length)
  sig_sizes <- log10(sig_sizes)

  sig_balance <- purrr::map_dbl(sig_data_signed, \(sig) {
    sum(sig == 1) / length(sig)
  })

  sig_vars <- cbind(sig_sizes, sig_balance)

  if (nrow(sig_vars) <= n_comp) {
    n_comp <- nrow(sig_vars)
    centers <- sig_vars
    clusters <- as.factor(seq_len(nrow(sig_vars)))
    names(clusters) <- rownames(sig_vars)
  } else {
    if (nrow(unique(sig_vars)) <= n_comp) {
      n_comp <- nrow(unique(sig_vars))
    }

    set.seed(random_seed)
    km <- kmeans(sig_vars, n_comp)
    centers <- km$centers

    levels <- as.character(seq(n_comp))
    clusters <- factor(km$cluster, levels = levels)
  }

  centers[, "sig_sizes"] <- round(10**centers[, "sig_sizes"])

  set.seed(random_seed)

  random_sigs <- lapply(seq_len(nrow(centers)), function(i) {
    size <- centers[i, "sig_sizes"]
    balance <- centers[i, "sig_balance"]
    n_pos_genes <- ceiling(balance * size)
    n_neg_genes <- size - n_pos_genes

    lapply(seq_len(n_perm), function(iter) {
      genes <- sample(expr_genes, size)
      if (n_pos_genes == size) {
        list(pos = genes)
      } else if (n_neg_genes == size) {
        list(neg = genes)
      } else {
        list(
          pos = genes[1:n_pos_genes],
          neg = genes[(n_pos_genes + 1):size]
        )
      }
    })
  })

  res <- list(
    random_signatures = random_sigs,
    clusters = clusters
  )

  return(res)
}

### calculate the scores -------------------------------------------------------

# generics found in base_generics_sc.R

#' @method vision_sc ScOrScSubset
#'
S7::method(vision_sc, ScOrScSubset) <- function(
  object,
  gs_list,
  streaming = NULL,
  .verbose = TRUE
) {
  # checks
  checkmate::assertTRUE(
    S7::S7_inherits(object, SingleCells) ||
      S7::S7_inherits(object, SingleCellsSubset)
  )
  checkmate::assertList(gs_list, types = "list", names = "named")
  checkmate::qassert(streaming, c("B1", "0"))
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  streaming <- auto_streaming(
    n_cells = nrow(object),
    streaming = streaming,
    .verbose = .verbose
  )

  # no one sees this...
  vision_gs_clean <- purrr::map(gs_list, \(ls) {
    lapply(ls, FUN = get_gene_indices, x = object, rust_index = TRUE)
  })

  vision_res <- rs_vision(
    f_path = get_rust_count_cell_f_path(object),
    gs_list = vision_gs_clean,
    cells_to_keep = get_cells_to_keep(object),
    streaming = streaming,
    verbose = parse_verbosity(.verbose)
  )

  colnames(vision_res) <- names(gs_list)
  rownames(vision_res) <- get_cell_names(object, filtered = TRUE)

  vision_res <- new_sc_matrix(
    res = vision_res,
    cell_indices = get_cells_to_keep(object)
  )

  return(vision_res)
}

### ulm / mlm ------------------------------------------------------------------

# generics found in base_generics_sc.R

#' @method lm_activity_sc SingleCells
#'
#' @export
S7::method(lm_activity_sc, SingleCells) <- function(
  object,
  net,
  lm_params = params_lm_activity(),
  .verbose = TRUE
) {
  .check_rna_counts(object, "lm_activity_sc()", refuse = FALSE)
  # checks
  checkmate::assertTRUE(S7::S7_inherits(object, SingleCells))
  checkmate::assertDataFrame(net)
  assertLmActivityParams(lm_params)
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  gs_list <- prep_lm_network(
    net = net,
    features = get_gene_names(object),
    tmin = lm_params$tmin
  )
  if (is.null(gs_list)) {
    return(NULL)
  }

  res <- rs_lm_activity_sc(
    f_path = get_rust_count_cell_f_path(object),
    gs_list = gs_list,
    cells_to_keep = get_cells_to_keep(object),
    lm_params = lm_params,
    verbose = parse_verbosity(.verbose)
  )

  dim_names <- list(get_cell_names(object, filtered = TRUE), names(gs_list))
  to_sc_matrix <- \(m) {
    dimnames(m) <- dim_names
    new_sc_matrix(res = m, cell_indices = get_cells_to_keep(object))
  }

  if (is.null(res$p_values)) {
    return(to_sc_matrix(res$es))
  }

  list(
    es = to_sc_matrix(res$es),
    pvals = to_sc_matrix(res$p_values),
    fdr = to_sc_matrix(lm_padj_per_obs(res$p_values))
  )
}

### vision with auto-correlation -----------------------------------------------

# generics found in base_generics_sc.R

#' @method vision_w_autocor_sc ScOrScSubset
#'
S7::method(vision_w_autocor_sc, ScOrScSubset) <- function(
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
  checkmate::assertTRUE(
    S7::S7_inherits(object, SingleCells) ||
      S7::S7_inherits(object, SingleCellsSubset)
  )
  checkmate::assertList(gs_list, types = "list", names = "named")
  checkmate::qassert(embd_to_use, "S1")
  checkmate::qassert(no_embd_to_use, c("I1", "0"))
  checkmate::qassert(use_knn, "B1")
  assertScVisionParams(vision_params)
  checkmate::qassert(streaming, c("B1", "0"))
  checkmate::qassert(random_seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  streaming <- auto_streaming(
    n_cells = nrow(object),
    streaming = streaming,
    .verbose = .verbose
  )

  # get the embedding
  checkmate::assertTRUE(embd_to_use %in% get_available_embeddings(object))
  embd <- get_embedding(x = object, embd_name = embd_to_use)

  if (!is.null(no_embd_to_use)) {
    to_take <- min(c(no_embd_to_use, ncol(embd)))
    embd <- embd[, 1:to_take, drop = FALSE]
  }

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
        expr_genes = get_gene_names(object),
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

  knn_data <- if (use_knn) {
    get_knn_obj(object)
  } else {
    NULL
  }

  vision_res <- rs_vision_with_autocorrelation(
    f_path = get_rust_count_cell_f_path(object),
    embd = embd,
    knn_data = knn_data,
    gs_list = vision_gs_clean,
    random_gs_list = random_gs_clean,
    vision_params = vision_params,
    cells_to_keep = get_cells_to_keep(object),
    cluster_membership = as.integer(cluster_membership),
    streaming = streaming,
    verbose = parse_verbosity(.verbose),
    seed = random_seed
  )

  auto_cor_dt <- data.table::as.data.table(vision_res$autocor_res)[,
    gene_set_name := names(vision_gs_clean)
  ][, c("gene_set_name", "auto_cor", "p_val", "fdr"), with = FALSE]

  vision_matrix <- vision_res$vision_mat

  colnames(vision_matrix) <- names(gs_list)
  rownames(vision_matrix) <- get_cell_names(object, filtered = TRUE)

  result <- list(vision_matrix = vision_matrix, auto_cor_dt = auto_cor_dt)

  return(result)
}

## hotspot ---------------------------------------------------------------------

### gene auto-correlations -----------------------------------------------------

# generics found in base_generics_sc.R

#' @method hotspot_autocor_sc ScOrScSubset
#'
S7::method(hotspot_autocor_sc, ScOrScSubset) <- function(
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
  checkmate::assertTRUE(
    S7::S7_inherits(object, SingleCells) ||
      S7::S7_inherits(object, SingleCellsSubset)
  )
  checkmate::qassert(embd_to_use, "S1")
  assertScHotspotParams(hotspot_params)
  checkmate::qassert(no_embd_to_use, c("0", "I1"))
  checkmate::qassert(cells_to_take, c("S+", "0"))
  checkmate::qassert(genes_to_take, c("S+", "0"))
  checkmate::qassert(streaming, c("B1", "0"))
  checkmate::qassert(random_seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  # get the embedding
  checkmate::assertTRUE(embd_to_use %in% get_available_embeddings(object))
  embd <- get_embedding(x = object, embd_name = embd_to_use)

  if (!is.null(no_embd_to_use)) {
    to_take <- min(c(no_embd_to_use, ncol(embd)))
    embd <- embd[, 1:to_take, drop = FALSE]
  }

  if (is.null(cells_to_take)) {
    cells_to_take <- get_cell_names(object, filtered = TRUE)
  } else {
    # if the user overwrites this specifically, recreate the kNN data internally
    use_knn <- FALSE
  }

  streaming <- auto_streaming(
    n_cells = length(cells_to_take),
    streaming = streaming,
    .verbose = .verbose
  )

  if (is.null(genes_to_take)) {
    genes_to_take <- get_gene_names(object)
  }
  # unknown genes would be dropped by get_gene_indices() and shift the labels
  genes_to_take <- .match_features(genes_to_take, get_gene_names(object))

  if (length(intersect(rownames(embd), cells_to_take)) == 0) {
    stop(
      paste(
        "There is no intersection in the provided cell names and embedding",
        "space. Please double check your parameters!"
      )
    )
  }

  knn_data <- if (use_knn) {
    get_knn_obj(object)
  } else {
    NULL
  }

  hotspot_auto_cor <- rs_hotspot_autocor(
    f_path_genes = get_rust_count_gene_f_path(object),
    f_path_cells = get_rust_count_cell_f_path(object),
    embd = embd[cells_to_take, ],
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
    streaming = streaming,
    verbose = parse_verbosity(.verbose),
    seed = random_seed
  )

  hotspot_auto_cor_dt <- data.table::as.data.table(hotspot_auto_cor)[,
    gene_id := get_gene_names_from_idx(
      object,
      gene_idx = as.integer(hotspot_auto_cor$gene_idx),
      rust_based = TRUE
    )
  ][, c("gene_id", "gearys_c", "z_score", "pval", "fdr")]

  return(hotspot_auto_cor_dt)
}

### gene <> gene local correlations --------------------------------------------

# generics found in base_generics_sc.R

#' @method hotspot_gene_cor_sc ScOrScSubset
#'
S7::method(hotspot_gene_cor_sc, ScOrScSubset) <- function(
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
  .check_rna_counts(object, "hotspot_gene_cor_sc()", refuse = FALSE)
  # checks
  checkmate::assertTRUE(
    S7::S7_inherits(object, SingleCells) ||
      S7::S7_inherits(object, SingleCellsSubset)
  )
  checkmate::qassert(embd_to_use, "S1")
  assertScHotspotParams(hotspot_params)
  checkmate::qassert(no_embd_to_use, c("0", "I1"))
  checkmate::qassert(cells_to_take, c("S+", "0"))
  checkmate::qassert(genes_to_take, c("S+", "0"))
  checkmate::qassert(streaming, c("B1", "0"))
  checkmate::qassert(random_seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  # get the embedding
  checkmate::assertTRUE(embd_to_use %in% get_available_embeddings(object))
  embd <- get_embedding(x = object, embd_name = embd_to_use)

  if (!is.null(no_embd_to_use)) {
    to_take <- min(c(no_embd_to_use, ncol(embd)))
    embd <- embd[, 1:to_take, drop = FALSE]
  }

  if (is.null(cells_to_take)) {
    cells_to_take <- get_cell_names(object, filtered = TRUE)
  } else {
    # if the user overwrites this specifically, recreate the kNN data internally
    use_knn <- FALSE
  }

  streaming <- auto_streaming(
    n_cells = length(cells_to_take),
    streaming = streaming,
    .verbose = .verbose
  )

  if (is.null(genes_to_take)) {
    genes_to_take <- get_gene_names(object)
  }
  # unknown genes would be dropped by get_gene_indices() and shift the labels
  genes_to_take <- .match_features(genes_to_take, get_gene_names(object))

  if (length(intersect(rownames(embd), cells_to_take)) == 0) {
    stop(
      paste(
        "There is no intersection in the provided cell names and embedding",
        "space. Please double check your parameters!"
      )
    )
  }

  knn_data <- if (use_knn) {
    get_knn_obj(object)
  } else {
    NULL
  }

  hotspot_gene_cor <- rs_hotspot_gene_cor(
    f_path_genes = get_rust_count_gene_f_path(object),
    f_path_cells = get_rust_count_cell_f_path(object),
    embd = embd[cells_to_take, ],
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
    streaming = streaming,
    working_mem_gb = working_mem_gb,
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

### scenic gene filter ---------------------------------------------------------

# generics found in base_generics_sc.R

S7::method(scenic_gene_filter_sc, SingleCells) <- function(
  object,
  scenic_params = params_scenic(),
  cells_to_take = NULL,
  .verbose = TRUE
) {
  # checks
  checkmate::assertTRUE(S7::S7_inherits(object, SingleCells))
  assertScenicParams(scenic_params)
  checkmate::qassert(cells_to_take, c("S+", "0"))
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  if (is.null(cells_to_take)) {
    cells_to_take <- get_cell_names(object, filtered = TRUE)
  }

  cell_indices <- get_cell_indices(
    object,
    cell_ids = cells_to_take,
    rust_index = TRUE
  )

  passing_indices <- rs_scenic_gene_filter(
    f_path_genes = get_rust_count_gene_f_path(object),
    cell_indices = cell_indices,
    scenic_params = scenic_params,
    verbose = parse_verbosity(.verbose)
  )

  passing_gene_ids <- get_gene_names_from_idx(
    object,
    gene_idx = as.integer(passing_indices),
    rust_based = TRUE
  )

  return(passing_gene_ids)
}

### scenic GRN inference -------------------------------------------------------

#' @method scenic_grn_sc SingleCells
#'
#' @export
S7::method(scenic_grn_sc, SingleCells) <- function(
  object,
  tf_ids,
  scenic_params = params_scenic(),
  genes_to_take = NULL,
  cells_to_take = NULL,
  streaming = NULL,
  random_seed = 42L,
  .verbose = TRUE
) {
  .check_rna_counts(object, "scenic_grn_sc()", refuse = FALSE)
  # checks
  checkmate::assertTRUE(S7::S7_inherits(object, SingleCells))
  checkmate::qassert(tf_ids, "S+")
  assertScenicParams(scenic_params)
  checkmate::qassert(genes_to_take, c("S+", "0"))
  checkmate::qassert(cells_to_take, c("S+", "0"))
  checkmate::qassert(streaming, c("B1", "0"))
  checkmate::qassert(random_seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  # resolve cells
  if (is.null(cells_to_take)) {
    cells_to_take <- get_cell_names(object, filtered = TRUE)
  }

  streaming <- auto_streaming(
    n_cells = length(cells_to_take),
    streaming = streaming,
    .verbose = .verbose
  )

  cell_indices <- get_cell_indices(
    object,
    cell_ids = cells_to_take,
    rust_index = TRUE
  )

  # resolve target genes
  if (is.null(genes_to_take)) {
    if (.verbose) {
      message("No target genes supplied, running gene filter...")
    }
    genes_to_take <- scenic_gene_filter_sc(
      object,
      scenic_params = scenic_params,
      cells_to_take = cells_to_take,
      .verbose = parse_verbosity(.verbose)
    )
  }

  all_gene_names <- get_gene_names(object)

  # a supplied `genes_to_take` can name genes the object does not hold.
  # `get_gene_indices()` drops those silently, which would leave the row labels
  # of the importance matrix below one longer than the matrix itself
  genes_to_take <- .match_features(genes_to_take, all_gene_names)

  gene_indices <- get_gene_indices(
    object,
    gene_ids = genes_to_take,
    rust_index = TRUE
  )

  # resolve TF indices, dropping any not found in the object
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

  tf_all_indices <- get_gene_indices(
    object,
    gene_ids = tf_found,
    rust_index = TRUE
  )

  # intersect TFs with target genes so only TFs passing the gene filter
  # are used as predictors
  tf_indices_red <- intersect(tf_all_indices, gene_indices)

  if (length(tf_indices_red) == 0) {
    stop(
      "No TFs remain after intersecting with target gene indices. ",
      "Consider relaxing min_counts / min_cells thresholds."
    )
  }

  if (.verbose) {
    message(sprintf(
      "SCENIC: %d target genes, %d TFs, %d cells",
      length(gene_indices),
      length(tf_indices_red),
      length(cell_indices)
    ))
  }

  # run inference
  scenic_fn <- if (streaming) rs_scenic_grn_streaming else rs_scenic_grn
  importance_matrix <- scenic_fn(
    f_path_genes = get_rust_count_gene_f_path(object),
    cell_indices = cell_indices,
    gene_indices = gene_indices,
    tf_indices = as.integer(tf_indices_red),
    scenic_params = scenic_params,
    seed = random_seed,
    verbose = parse_verbosity(.verbose)
  )

  # label the matrix
  tf_names <- get_gene_names_from_idx(
    object,
    gene_idx = as.integer(tf_indices_red),
    rust_based = TRUE
  )
  rownames(importance_matrix) <- genes_to_take
  colnames(importance_matrix) <- tf_names

  # wrap in results class
  result <- new_scenic_grn(
    importance_matrix = importance_matrix,
    gene_ids = genes_to_take,
    tf_ids = tf_names,
    params = scenic_params
  )

  return(result)
}

## nmf -------------------------------------------------------------------------

### helpers --------------------------------------------------------------------

#' Resolve cell and gene selection for NMF on SingleCells
#'
#' @param object `SingleCells` class.
#' @param cell_ids Optional string vector. The cells to include.
#' @param gene_ids Optional string vector. The genes to include.
#'
#' @returns A list with the following items:
#' \itemize{
#'  \item cell_indices - The Rust-based cell indices.
#'  \item gene_indices - The Rust-based gene indices.
#'  \item cell_ids - The cell identifiers.
#'  \item gene_ids - The gene identifiers.
#' }
#'
#' @keywords internal
.resolve_sc_nmf_selection <- function(object, cell_ids, gene_ids) {
  checkmate::assertTRUE(S7::S7_inherits(object, SingleCells))
  checkmate::qassert(cell_ids, c("S+", "0"))
  checkmate::qassert(gene_ids, c("S+", "0"))

  cell_indices <- if (is.null(cell_ids)) {
    get_cells_to_keep(object)
  } else {
    get_cell_indices(object, cell_ids = cell_ids, rust_index = TRUE)
  }

  gene_indices <- if (is.null(gene_ids)) {
    get_hvg(object)
  } else {
    get_gene_indices(object, gene_ids = gene_ids, rust_index = TRUE)
  }

  resolved_cell_ids <- get_cell_names(object)[cell_indices + 1L]
  resolved_gene_ids <- get_gene_names(object)[gene_indices + 1L]

  list(
    cell_indices = as.integer(cell_indices),
    gene_indices = as.integer(gene_indices),
    cell_ids = resolved_cell_ids,
    gene_ids = resolved_gene_ids
  )
}

### methods --------------------------------------------------------------------

#' @method nmf_sc SingleCells
#'
#' @export
S7::method(nmf_sc, SingleCells) <- function(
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
  .check_rna_counts(object, "nmf_sc()", refuse = FALSE)
  checkmate::assertTRUE(S7::S7_inherits(object, SingleCells))
  checkmate::qassert(k, "I1[1,)")
  checkmate::qassert(cell_ids, c("0", "S+"))
  checkmate::qassert(gene_ids, c("0", "S+"))
  checkmate::assertChoice(preprocessing, c("none", "sd", "sqrt_sd"))
  checkmate::qassert(use_second_layer, "B1")
  assertNmfHalsParams(nmf_hals_params)
  checkmate::qassert(seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  sel <- .resolve_sc_nmf_selection(object, cell_ids, gene_ids)

  nmf_res <- rs_nmf_single_sc(
    f_path_gene = get_rust_count_gene_f_path(object),
    gene_indices = sel$gene_indices,
    cell_indices = sel$cell_indices,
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
    cell_indices = sel$cell_indices,
    source_class = "SingleCells",
    params = params
  )
}

#' @method stabilised_nmf_sc SingleCells
#'
#' @export
S7::method(stabilised_nmf_sc, SingleCells) <- function(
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
  .check_rna_counts(object, "stabilised_nmf_sc()", refuse = FALSE)
  checkmate::assertTRUE(S7::S7_inherits(object, SingleCells))
  checkmate::qassert(k, "I1[1,)")
  checkmate::qassert(cell_ids, c("0", "S+"))
  checkmate::qassert(gene_ids, c("0", "S+"))
  checkmate::assertChoice(preprocessing, c("none", "sd", "sqrt_sd"))
  checkmate::qassert(use_second_layer, "B1")
  assertNmfHalsParams(nmf_hals_params)
  checkmate::qassert(n_runs, "I1[1,)")
  checkmate::qassert(seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  sel <- .resolve_sc_nmf_selection(object, cell_ids, gene_ids)

  nmf_res <- rs_nmf_multi_sc(
    f_path_gene = get_rust_count_gene_f_path(object),
    gene_indices = sel$gene_indices,
    cell_indices = sel$cell_indices,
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
    cell_indices = sel$cell_indices,
    source_class = "SingleCells",
    params = params
  )
}

#' @method consensus_nmf_sc SingleCells
#'
#' @export
S7::method(consensus_nmf_sc, SingleCells) <- function(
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
  .check_rna_counts(object, "consensus_nmf_sc()", refuse = FALSE)
  checkmate::assertTRUE(S7::S7_inherits(object, SingleCells))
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

  sel <- .resolve_sc_nmf_selection(object, cell_ids, gene_ids)

  .warn_consensus_target_w(
    nmf_consensus_params,
    n_samples = length(sel$cell_indices),
    k = k,
    n_runs = n_runs
  )

  nmf_res <- .run_consensus_nmf(
    .rs_call = rs_nmf_consensus_sc,
    nmf_consensus_params = nmf_consensus_params,
    seed = seed,
    f_path_gene = get_rust_count_gene_f_path(object),
    gene_indices = sel$gene_indices,
    cell_indices = sel$cell_indices,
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
    cell_indices = sel$cell_indices,
    source_class = "SingleCells",
    params = params
  )
}

#' @method nmf_k_sweep_sc SingleCells
#'
#' @export
S7::method(nmf_k_sweep_sc, SingleCells) <- function(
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
  .check_rna_counts(object, "nmf_k_sweep_sc()", refuse = FALSE)
  checkmate::assertTRUE(S7::S7_inherits(object, SingleCells))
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

  sel <- .resolve_sc_nmf_selection(object, cell_ids, gene_ids)

  .warn_consensus_target_w(
    nmf_consensus_params,
    n_samples = length(sel$cell_indices),
    k = max(k_range),
    n_runs = n_runs
  )

  sweep_res <- rs_nmf_k_sweep_sc(
    f_path_gene = get_rust_count_gene_f_path(object),
    gene_indices = sel$gene_indices,
    cell_indices = sel$cell_indices,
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
    source_class = "SingleCells",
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
