# cell type reference and annotation methods -----------------------------------

## sc type ---------------------------------------------------------------------

#' Calculate ScType scores per cell
#'
#' @description
#' Implements the approach from
#'
#' @param object `SingleCells` or `SingleCellsMultiModal`
#' @param cell_marker_list A list, see [prepare_cell_markers()].
#' @param sensitivity Boolean. Shall shared marker genes be downweighted (like
#' in the original reference). Defaults to `TRUE`.
#' @param weight_floor Optional numeric. A value between 0 to 1 and sets the
#' floor for the weights if `sensitivity = TRUE`. If not provided, defaults to
#' `0.1`.
#' @param .verbose Boolean or integer. Controls verbosity and returns run times.
#' `FALSE` -> quiet, `TRUE` or `1L` -> normal verbosity, `2L` -> detailed
#' verbosity.
#'
#' @returns An `ScTypeResults` results class
#'
#' @export
#'
#' @examples
#' # ScType scores against the planted marker genes
#' sc <- demo_single_cells()
#' markers <- data.table::data.table(
#'   cell_type = rep(sprintf("cell_type_%i", 1:3), each = 10),
#'   gene_id = sprintf("gene_%02d", 1:30)
#' )
#' cell_markers <- prepare_cell_markers(obj = sc, marker_df = markers)
#' res <- calc_sc_type_scores(
#'   sc,
#'   cell_marker_list = cell_markers,
#'   .verbose = FALSE
#' )
#' dim(get_scores(res))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
calc_sc_type_scores <- S7::new_generic(
  name = "calc_sc_type_scores",
  dispatch_args = "object",
  fun = function(
    object,
    cell_marker_list,
    sensitivity = TRUE,
    weight_floor = NULL,
    .verbose = TRUE
  ) {
    S7::S7_dispatch()
  }
)

#' @method calc_sc_type_scores SingleCells
S7::method(calc_sc_type_scores, SingleCells) <- function(
  object,
  cell_marker_list,
  sensitivity = TRUE,
  weight_floor = NULL,
  .verbose = TRUE
) {
  .check_rna_counts(object, "calc_sc_type_scores()", refuse = FALSE)
  # checks
  checkmate::assertTRUE(S7::S7_inherits(object, SingleCells))
  assertCellMarkerList(cell_marker_list)
  checkmate::qassert(sensitivity, "B1")
  checkmate::qassert(weight_floor, c("0", "N1[0,1]"))
  checkmate::qassert(.verbose, c("I1", "B1"))

  res <- rs_sc_type(
    f_path = get_rust_count_gene_f_path(object),
    cell_indices = get_cells_to_keep(object),
    cell_markers = cell_marker_list,
    sensitivity = sensitivity,
    weight_floor = weight_floor,
    verbose = parse_verbosity(.verbose)
  )

  class(res) <- "ScTypeResults"

  return(res)
}

#' Assign cell types per cell based on ScType
#'
#' @description
#' The cluster-level ScType path ([score_clusters()]) stamps one label on every
#' cell of a cluster, so a minority population sharing a Leiden community with a
#' bigger one gets absorbed without anything flagging it. This runs the scoring
#' per cell instead: the score matrix is smoothed over the neighbour graph via label
#' spreading (Zhou et al.), then each cell takes its own argmax. Cells whose best
#' score falls below `score_floor` come back as `NA`.
#'
#' Pass `cluster_col` to also get the per-cluster composition (purity, entropy,
#' runner-up cell type) and the hybrid assignment, where clusters at or above
#' `purity_threshold` keep the blanket cluster-level call and mixed clusters fall
#' back to the per-cell calls.
#'
#' @param object `SingleCells`.
#' @param sc_type_res `ScTypeResults`, see [calc_sc_type_scores()].
#' @param cluster_col Optional string. Name of the obs column with the cluster
#' assignment. If provided, the composition and hybrid assignment are returned
#' on top of the per-cell calls.
#' @param sctype_cell_params List. Output of [params_sctype_cells()].
#' @param .verbose Boolean or integer. Controls verbosity.
#'
#' @returns An `ScTypeCellResults` results class.
#'
#' @references Ianevski et al., Nat Comm, 2022. Zhou et al., NIPS, 2004.
#'
#' @export
#'
#' @examples
#' # per cell calls from the ScType scores
#' sc <- demo_single_cells()
#' markers <- data.table::data.table(
#'   cell_type = rep(sprintf("cell_type_%i", 1:3), each = 10),
#'   gene_id = sprintf("gene_%02d", 1:30)
#' )
#' cell_markers <- prepare_cell_markers(obj = sc, marker_df = markers)
#' scores <- calc_sc_type_scores(
#'   sc,
#'   cell_marker_list = cell_markers,
#'   .verbose = FALSE
#' )
#' res <- assign_sc_type(sc, sc_type_res = scores, .verbose = FALSE)
#' table(res$assignments)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
assign_sc_type <- S7::new_generic(
  name = "assign_sc_type",
  dispatch_args = "object",
  fun = function(
    object,
    sc_type_res,
    cluster_col = NULL,
    sctype_cell_params = params_sctype_cells(),
    .verbose = TRUE
  ) {
    S7::S7_dispatch()
  }
)

#' @method assign_sc_type SingleCells
S7::method(assign_sc_type, SingleCells) <- function(
  object,
  sc_type_res,
  cluster_col = NULL,
  sctype_cell_params = params_sctype_cells(),
  .verbose = TRUE
) {
  # checks
  checkmate::assertTRUE(S7::S7_inherits(object, SingleCells))
  checkmate::assertClass(sc_type_res, "ScTypeResults")
  checkmate::qassert(cluster_col, c("0", "S1"))
  assertSctypeCellParams(sctype_cell_params)
  checkmate::qassert(.verbose, c("I1", "B1"))

  connectivities <- get_connectivities(object)
  if (is.null(connectivities)) {
    warning(paste(
      "No neighbour graph found. Did you run find_neighbours_sc()?",
      "Scoring without smoothing."
    ))
  } else if (connectivities$n != sc_type_res$n_cells) {
    stop(sprintf(
      "The neighbour graph has %d nodes, but the ScType results %d cells.",
      connectivities$n,
      sc_type_res$n_cells
    ))
  }

  cluster_labels <- NULL
  if (!is.null(cluster_col)) {
    cluster_labels <- .read_label_columns(object, cluster_col)[[cluster_col]]
    checkmate::assertIntegerish(cluster_labels, len = sc_type_res$n_cells)
    # Rust expects 0-based cluster ids, matching find_clusters_sc()
    cluster_labels <- as.integer(cluster_labels)
  }

  if (.verbose) {
    message(sprintf(
      "Assigning cell types per cell (smoothing: %s).",
      !is.null(connectivities)
    ))
  }

  res <- if (is.null(connectivities)) {
    rs_sc_type_assign_cells(
      sc_type_res = sc_type_res,
      from = NULL,
      to = NULL,
      weights = NULL,
      cluster_labels = cluster_labels,
      params = sctype_cell_params
    )
  } else {
    rs_sc_type_assign_cells_graph(
      sc_type_res = sc_type_res,
      graph = .connectivity_ptr(connectivities),
      cluster_labels = cluster_labels,
      params = sctype_cell_params
    )
  }

  new_sc_type_cell_results(res)
}

## symphony --------------------------------------------------------------------

### internal helpers -----------------------------------------------------------

#' Read named obs columns in cells_to_keep order, return a data.table.
#'
#' @param sc_object `SingleCells` class
#' @param columns String. The columns to extract
#'
#' @returns A data.table with the desired columns.
#'
#' @keywords internal
.read_label_columns <- function(sc_object, columns) {
  label_obs <- get_sc_obs(sc_object, cols = columns, filtered = TRUE)
  data.table::as.data.table(
    stats::setNames(
      lapply(columns, function(col) unlist(label_obs[[col]])),
      columns
    )
  )
}

### build symphony reference ---------------------------------------------------

#' Build a Symphony reference from a SingleCells object
#'
#' @description
#' Runs sparse PCA over the provided HVGs, runs Harmony for batch correction,
#' and compresses the result into the cached terms used at query time. The
#' Harmony version is auto-detected from the class of `harmony_params`.
#' Optionally snapshots one or more obs columns (e.g. cell type annotations)
#' into the reference's `labels` slot for downstream label transfer.
#'
#' @param object `SingleCells` (the reference).
#' @param batch_column String. Primary batch column in the obs table.
#' @param additional_batch_columns Optional character vector.
#' @param hvg Integer vector. R-style 1-based HVG indices into the gene
#' universe of `object`. Must be provided explicitly.
#' @param harmony_params List. Output of [bixverse::params_sc_harmony_v2()]
#' (Harmony v2, the default) or [bixverse::params_sc_harmony()] (v1).
#' @param pca_params List. Output of [bixverse::params_sc_pca()].
#' @param no_pcs Integer. Number of principal components.
#' @param slim Boolean. If `TRUE`, drops `z_orig` and `r` from the returned
#' reference. `z_corr` is always kept (needed for kNN label transfer).
#' @param label_columns Optional character vector of obs column names to
#' snapshot into the reference. Read in cell index order of the kept cells,
#' which is the row order of `z_corr`. Required for [transfer_labels_symphony()] unless populated
#' later via [add_symphony_labels()].
#' @param seed Integer.
#' @param .verbose Boolean or integer.
#'
#' @returns A [SymphonyReference] object.
#'
#' @export
#'
#' @examples
#' # two batch reference, cell type labels snapshotted along the way
#' ref <- demo_single_cells(
#'   syn_data_params = params_sc_synthetic_data(
#'     n_cells = 500L,
#'     n_genes = 50L,
#'     n_batches = 2L,
#'     batch_effect_strength = "medium"
#'   )
#' )
#' symphony_ref <- build_symphony_ref(
#'   ref,
#'   batch_column = "batch_index",
#'   hvg = get_hvg(ref) + 1L,
#'   harmony_params = params_sc_harmony_v2(k = 10L),
#'   no_pcs = 10L,
#'   label_columns = "cell_grp",
#'   .verbose = FALSE
#' )
#' symphony_ref
#'
#' unlink(ref@dir_data, recursive = TRUE, force = TRUE)
build_symphony_ref <- S7::new_generic(
  name = "build_symphony_ref",
  dispatch_args = "object",
  fun = function(
    object,
    batch_column,
    additional_batch_columns = NULL,
    hvg,
    harmony_params = params_sc_harmony_v2(),
    pca_params = params_sc_pca(),
    no_pcs = 30L,
    slim = FALSE,
    label_columns = NULL,
    seed = 42L,
    .verbose = TRUE
  ) {
    S7::S7_dispatch()
  }
)

#' @method build_symphony_ref SingleCells
#'
#' @export
S7::method(build_symphony_ref, SingleCells) <- function(
  object,
  batch_column,
  additional_batch_columns = NULL,
  hvg,
  harmony_params = params_sc_harmony_v2(),
  pca_params = params_sc_pca(),
  no_pcs = 30L,
  slim = FALSE,
  label_columns = NULL,
  seed = 42L,
  .verbose = TRUE
) {
  checkmate::assertTRUE(S7::S7_inherits(object, SingleCells))
  checkmate::qassert(batch_column, "S1")
  checkmate::qassert(additional_batch_columns, c("S+", "0"))
  checkmate::qassert(hvg, "I+")
  assertScPcaParams(pca_params)
  checkmate::qassert(no_pcs, "I1[1,)")
  checkmate::qassert(slim, "B1")
  checkmate::qassert(label_columns, c("S+", "0"))
  checkmate::qassert(seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  # detect harmony backend from class attribute
  harmony_version <- if (inherits(harmony_params, "params_sc_harmony_v2")) {
    assertScHarmonyV2Params(harmony_params)
    "v2"
  } else if (inherits(harmony_params, "params_sc_harmony")) {
    assertScHarmonyParams(harmony_params)
    "v1"
  } else {
    stop(
      paste(
        "harmony_params must come from params_sc_harmony()",
        "or params_sc_harmony_v2()"
      )
    )
  }

  # resolve HVG names from the reference's gene universe
  gene_names <- get_gene_names(object)
  if (any(hvg < 1L) || any(hvg > length(gene_names))) {
    stop("hvg contains out-of-range indices.")
  }
  hvg_gene_names <- gene_names[hvg]
  hvg_rust <- as.integer(hvg) - 1L

  # batch labels (same pattern as harmony_sc)
  batch_columns_all <- c(batch_column, additional_batch_columns)
  batch_index_ls <- lapply(batch_columns_all, function(col) {
    .group_codes(object[[col]], col)
  })

  cells_to_keep <- get_cells_to_keep(object)
  checkmate::assertTRUE(all(
    purrr::map_dbl(batch_index_ls, length) == length(cells_to_keep)
  ))

  # auto-determine harmony k
  if (is.null(harmony_params$k)) {
    harmony_params$k <- as.integer(min(round(length(cells_to_keep) / 30), 100L))
    if (.verbose) {
      message(sprintf(
        " Auto-determined number of Harmony clusters: %d",
        harmony_params$k
      ))
    }
  }

  ref_rs <- rs_build_symphony_ref(
    f_path_gene = get_rust_count_gene_f_path(object),
    f_path_cell = get_rust_count_cell_f_path(object),
    cell_indices = cells_to_keep,
    hvg_indices = hvg_rust,
    batch_labels = batch_index_ls,
    pca_params = pca_params,
    no_pcs = as.integer(no_pcs),
    harmony_params = harmony_params,
    harmony_version = harmony_version,
    seed = as.integer(seed),
    verbose = parse_verbosity(.verbose)
  )

  z_orig <- if (slim) NULL else ref_rs$z_orig
  r_field <- if (slim) NULL else ref_rs$r

  # snapshot labels in cells_to_keep order to match z_corr
  labels_dt <- if (is.null(label_columns)) {
    NULL
  } else {
    dt <- .read_label_columns(object, label_columns)
    checkmate::assertTRUE(nrow(dt) == length(cells_to_keep))
    dt
  }

  SymphonyReference(
    hvg_gene_names = hvg_gene_names,
    gene_means = as.numeric(ref_rs$gene_means),
    gene_sds = as.numeric(ref_rs$gene_sds),
    loadings = ref_rs$loadings,
    z_orig = z_orig,
    z_corr = ref_rs$z_corr,
    r = r_field,
    centroids = ref_rs$centroids,
    nr = as.numeric(ref_rs$nr),
    c_cache = ref_rs$c,
    no_pcs = as.integer(no_pcs),
    harmony_backend = harmony_version,
    batch_vars = batch_columns_all,
    slim = slim,
    labels = labels_dt
  )
}

### add labels post-hoc --------------------------------------------------------

#' Add labels to a Symphony reference post-hoc
#'
#' @description
#' Reads one or more obs columns from a `SingleCells` object and stores them
#' in the reference's `labels` slot for use by [transfer_labels_symphony()].
#' The provided `sc_object` must have `cells_to_keep` matching the cells used
#' at reference-build time; this is enforced by a length check against
#' `nrow(z_corr)`.
#'
#' @param reference `SymphonyReference`.
#' @param sc_object `SingleCells` to read labels from. Typically the same
#' object passed to [build_symphony_ref()].
#' @param columns Character vector of obs column names.
#' @param overwrite Boolean. If `TRUE`, existing label columns of the same
#' name are replaced; otherwise an error is raised on collision.
#'
#' @returns The `reference` with updated `labels`.
#'
#' @export
#'
#' @examples
#' # attach obs labels to a reference built without them
#' ref <- demo_single_cells(
#'   syn_data_params = params_sc_synthetic_data(
#'     n_cells = 500L,
#'     n_genes = 50L,
#'     n_batches = 2L
#'   )
#' )
#' symphony_ref <- build_symphony_ref(
#'   ref,
#'   batch_column = "batch_index",
#'   hvg = get_hvg(ref) + 1L,
#'   harmony_params = params_sc_harmony_v2(k = 10L),
#'   no_pcs = 10L,
#'   .verbose = FALSE
#' )
#' symphony_ref <- add_symphony_labels(
#'   symphony_ref,
#'   sc_object = ref,
#'   columns = "cell_grp"
#' )
#' head(get_symphony_labels(symphony_ref))
#'
#' unlink(ref@dir_data, recursive = TRUE, force = TRUE)
add_symphony_labels <- S7::new_generic(
  name = "add_symphony_labels",
  dispatch_args = "reference",
  fun = function(reference, sc_object, columns, overwrite = FALSE) {
    S7::S7_dispatch()
  }
)

#' @method add_symphony_labels SymphonyReference
#'
#' @export
S7::method(add_symphony_labels, SymphonyReference) <- function(
  reference,
  sc_object,
  columns,
  overwrite = FALSE
) {
  checkmate::assertTRUE(S7::S7_inherits(sc_object, SingleCells))
  checkmate::qassert(columns, "S+")
  checkmate::qassert(overwrite, "B1")

  z_corr <- S7::prop(reference, "z_corr")
  if (is.null(z_corr)) {
    stop("Reference has no z_corr; cannot store labels.")
  }

  new_dt <- .read_label_columns(sc_object, columns)

  if (nrow(new_dt) != nrow(z_corr)) {
    stop(sprintf(
      paste(
        "z_corr has %d rows but sc_object provides %d labels;",
        "cells_to_keep on the sc_object may have changed",
        "since the reference was built."
      ),
      nrow(z_corr),
      nrow(new_dt)
    ))
  }

  existing <- S7::prop(reference, "labels")
  combined <- if (is.null(existing)) {
    new_dt
  } else {
    overlap <- intersect(columns, names(existing))
    if (length(overlap) > 0L && !overwrite) {
      stop(sprintf(
        "Label column(s) already present: %s. Use overwrite = TRUE to replace.",
        paste(overlap, collapse = ", ")
      ))
    }
    # copy: avoid mutating the data.table held by the input reference
    existing <- data.table::copy(existing)
    if (length(overlap) > 0L) {
      existing[, (overlap) := NULL]
    }
    cbind(existing, new_dt)
  }

  S7::prop(reference, "labels") <- combined
  reference
}

### map symphony query ---------------------------------------------------------

#' Map a SingleCells query onto a Symphony reference
#'
#' @description
#' Projects query cells through the reference's PCA loadings and applies the
#' cached MoE batch correction. Gene matching is by name against the
#' reference's stored HVG names; unmatched HVGs become zero columns. Results
#' are attached to the query as embeddings.
#'
#' @param reference `SymphonyReference`.
#' @param query `SingleCells` query.
#' @param batch_column Optional string. If `NULL`, no batch correction is
#' applied (z_corr = z_pca).
#' @param additional_batch_columns Optional character vector.
#' @param params List. Output of [bixverse::params_symphony_map()].
#' @param .verbose Boolean or integer.
#'
#' @returns The `query` object with embeddings `"symphony"` (z_corr),
#' `"symphony_pca"` (z_pca) and `"symphony_r"` (soft cluster assignments,
#' transposed to N_q x K).
#'
#' @export
#'
#' @examples
#' # project a second data set into the reference embedding
#' ref <- demo_single_cells(
#'   syn_data_params = params_sc_synthetic_data(
#'     n_cells = 500L,
#'     n_genes = 50L,
#'     n_batches = 2L
#'   )
#' )
#' symphony_ref <- build_symphony_ref(
#'   ref,
#'   batch_column = "batch_index",
#'   hvg = get_hvg(ref) + 1L,
#'   harmony_params = params_sc_harmony_v2(k = 10L),
#'   no_pcs = 10L,
#'   .verbose = FALSE
#' )
#' query <- demo_single_cells(prepped = FALSE, seed = 7L)
#' query <- map_symphony_query(symphony_ref, query = query, .verbose = FALSE)
#' dim(get_embedding(query, "symphony"))
#'
#' unlink(c(ref@dir_data, query@dir_data), recursive = TRUE, force = TRUE)
map_symphony_query <- S7::new_generic(
  name = "map_symphony_query",
  dispatch_args = "reference",
  fun = function(
    reference,
    query,
    batch_column = NULL,
    additional_batch_columns = NULL,
    params = params_symphony_map(),
    .verbose = TRUE
  ) {
    S7::S7_dispatch()
  }
)

#' @method map_symphony_query SymphonyReference
#'
#' @export
S7::method(map_symphony_query, SymphonyReference) <- function(
  reference,
  query,
  batch_column = NULL,
  additional_batch_columns = NULL,
  params = params_symphony_map(),
  .verbose = TRUE
) {
  checkmate::assertTRUE(S7::S7_inherits(query, SingleCells))
  checkmate::qassert(batch_column, c("S1", "0"))
  checkmate::qassert(additional_batch_columns, c("S+", "0"))
  assertSymphonyMapParams(params)
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  # gene matching: reference HVG names -> query gene index (0-based, NA if absent)
  query_gene_names <- get_gene_names(query)
  hvg_names <- S7::prop(reference, "hvg_gene_names")
  query_idx_1based <- match(hvg_names, query_gene_names)
  n_missing <- sum(is.na(query_idx_1based))
  if (n_missing == length(hvg_names)) {
    stop("None of the reference HVGs are in the query. Check the gene ids.")
  }
  if (n_missing > 0L) {
    warning(sprintf(
      "%d / %d reference HVGs not found in query; treated as zero columns.",
      n_missing,
      length(hvg_names)
    ))
  }
  ref_to_query_gene_map <- as.integer(query_idx_1based - 1L) # NA preserved

  # query batch labels
  batch_index_ls <- if (is.null(batch_column)) {
    list()
  } else {
    batch_columns_all <- c(batch_column, additional_batch_columns)
    lapply(batch_columns_all, function(col) {
      .group_codes(query[[col]], col)
    })
  }

  cells_to_keep <- get_cells_to_keep(query)
  if (length(batch_index_ls) > 0L) {
    checkmate::assertTRUE(all(
      purrr::map_dbl(batch_index_ls, length) == length(cells_to_keep)
    ))
  }

  res <- rs_symphony_map_query(
    f_path_query = get_rust_count_gene_f_path(query),
    cell_indices_query = cells_to_keep,
    gene_means = S7::prop(reference, "gene_means"),
    gene_sds = S7::prop(reference, "gene_sds"),
    loadings = S7::prop(reference, "loadings"),
    centroids = S7::prop(reference, "centroids"),
    nr = S7::prop(reference, "nr"),
    c_cache = S7::prop(reference, "c_cache"),
    ref_to_query_gene_map = ref_to_query_gene_map,
    batch_labels_query = batch_index_ls,
    params_symphony = params,
    verbose = parse_verbosity(.verbose)
  )

  z_corr <- res$z_corr
  colnames(z_corr) <- sprintf("symphony_%s", seq_len(ncol(z_corr)))

  z_pca <- res$z_pca
  colnames(z_pca) <- sprintf("symphony_pca_%s", seq_len(ncol(z_pca)))

  r_embd <- t(res$r) # Rust returns K x N_q; transpose to N_q x K
  colnames(r_embd) <- sprintf("symphony_r_%s", seq_len(ncol(r_embd)))

  query <- set_embedding(query, embd = z_corr, name = "symphony")
  query <- set_embedding(query, embd = z_pca, name = "symphony_pca")
  query <- set_embedding(query, embd = r_embd, name = "symphony_r")

  return(query)
}

### label transfer -------------------------------------------------------------

#' Transfer labels from a Symphony reference to a query via kNN majority vote
#'
#' @description
#' kNN majority vote on the Harmony-corrected embeddings. The reference's
#' `z_corr` is the searchable index; the query's `"symphony"` embedding is
#' what gets queried. Reference labels come from the reference's stored
#' `labels` slot. Populate it via the `label_columns` argument to
#' [build_symphony_ref()] or post-hoc via [add_symphony_labels()].
#'
#' Distances on `z_corr` are typically Euclidean, so set `knn_params$ann_dist`
#' to `"euclidean"` unless you have a reason to use cosine.
#'
#' @param reference `SymphonyReference` (must have `z_corr` and stored
#' labels).
#' @param query `SingleCells` with a `"symphony"` embedding attached.
#' @param label_column String. Name of a column in the reference's stored
#' labels. `NA` labels are treated as their own class, so query cells can
#' come back `NA`.
#' @param knn_params List. Output of [params_sc_knn()].
#' @param seed Integer.
#' @param .verbose Boolean or integer.
#'
#' @returns A data.table with columns `predicted_<label_column>` and
#' `confidence_<label_column>`, in `get_cells_to_keep(query)` order.
#'
#' @export
#'
#' @examples
#' # kNN label transfer from the reference onto a mapped query
#' ref <- demo_single_cells(
#'   syn_data_params = params_sc_synthetic_data(
#'     n_cells = 500L,
#'     n_genes = 50L,
#'     n_batches = 2L
#'   )
#' )
#' symphony_ref <- build_symphony_ref(
#'   ref,
#'   batch_column = "batch_index",
#'   hvg = get_hvg(ref) + 1L,
#'   harmony_params = params_sc_harmony_v2(k = 10L),
#'   no_pcs = 10L,
#'   label_columns = "cell_grp",
#'   .verbose = FALSE
#' )
#' query <- demo_single_cells(prepped = FALSE, seed = 7L)
#' query <- map_symphony_query(symphony_ref, query = query, .verbose = FALSE)
#' labels <- transfer_labels_symphony(
#'   symphony_ref,
#'   query = query,
#'   label_column = "cell_grp",
#'   .verbose = FALSE
#' )
#' head(labels)
#'
#' unlink(c(ref@dir_data, query@dir_data), recursive = TRUE, force = TRUE)
transfer_labels_symphony <- S7::new_generic(
  name = "transfer_labels_symphony",
  dispatch_args = "reference",
  fun = function(
    reference,
    query,
    label_column,
    knn_params = params_sc_knn(),
    seed = 42L,
    .verbose = TRUE
  ) {
    S7::S7_dispatch()
  }
)

#' @method transfer_labels_symphony SymphonyReference
#'
#' @export
S7::method(transfer_labels_symphony, SymphonyReference) <- function(
  reference,
  query,
  label_column,
  knn_params = params_sc_knn(),
  seed = 42L,
  .verbose = TRUE
) {
  checkmate::assertTRUE(S7::S7_inherits(query, SingleCells))
  checkmate::qassert(label_column, "S1")
  assertScKnnParams(knn_params)
  checkmate::qassert(seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  ref_z_corr <- S7::prop(reference, "z_corr")
  if (is.null(ref_z_corr)) {
    stop("SymphonyReference has no z_corr. Rebuild with slim = FALSE.")
  }

  labels <- S7::prop(reference, "labels")
  if (is.null(labels)) {
    stop(
      paste(
        "SymphonyReference has no stored labels.",
        "Use `label_columns` in build_symphony_ref()",
        "or attach them via add_symphony_labels()."
      )
    )
  }
  if (!label_column %in% names(labels)) {
    stop(sprintf(
      "Label column '%s' not found in reference. Available: %s",
      label_column,
      paste(names(labels), collapse = ", ")
    ))
  }

  query_embd <- get_embedding(query, "symphony")
  if (is.null(query_embd)) {
    stop("Query has no 'symphony' embedding. Run map_symphony_query first.")
  }

  ref_labels_raw <- unlist(labels[[label_column]])
  # NA (e.g. scType Unknown) becomes its own class, otherwise it reaches Rust
  # as NA_integer_ and panics as an out of bounds index
  ref_label_factor <- factor(
    ref_labels_raw,
    levels = sort(
      unique(as.character(ref_labels_raw)),
      method = "radix",
      na.last = TRUE
    ),
    exclude = NULL
  )
  ref_label_idx <- as.integer(ref_label_factor) - 1L

  res <- rs_transfer_labels_symphony(
    reference_z_corr = ref_z_corr,
    query_z_corr = query_embd,
    reference_labels = ref_label_idx,
    n_labels = as.integer(nlevels(ref_label_factor)),
    knn_params = knn_params,
    seed = as.integer(seed),
    verbose = parse_verbosity(.verbose)
  )

  predicted <- levels(ref_label_factor)[res$predicted + 1L]

  out <- data.table::data.table(
    predicted = predicted,
    confidence = res$confidence
  )
  data.table::setnames(
    out,
    c("predicted", "confidence"),
    c(paste0("predicted_", label_column), paste0("confidence_", label_column))
  )
  out
}

## seurat label transfer -------------------------------------------------------

#' Seurat label transfer
#'
#' @description
#' Seurat's `FindTransferAnchors(reduction = "cca")` between the kept cells of
#' both experiments on shared genes, then `TransferData()`: the anchor labels
#' weighted per query cell in `weight_embedding`. For RNA to ATAC the query is
#' the gene activity from [bixverse::gene_activity_sc()] and the weights come
#' from the ATAC LSI, as in the Signac vignette; RNA to RNA works the same with
#' the query PCA.
#'
#' The predictions and their confidence are written to the query's obs as
#' `predicted_<label_column>` and `confidence_<label_column>`.
#'
#' @param reference `SingleCells` class. The annotated experiment (RNA).
#' @param query `SingleCells` class. The experiment to label (RNA or gene
#' activity), matched to the reference on `gene_id`.
#' @param label_column String. Reference obs column with the labels. Missing
#' labels form a level of their own.
#' @param weight_embedding Numeric matrix. Kept query cells x dimensions for
#' the weights, e.g. the `"lsi"` embedding of the ATAC side. Rows are matched
#' to the query by position; with row names, those are checked against the
#' kept query cells.
#' @param features Optional character vector. Gene ids to anchor on. `NULL`
#' uses the reference HVGs. Only those in both experiments are used.
#' @param transfer_params List. Output of
#' [bixverse::params_sc_seurat_transfer()].
#' @param seed Integer. Seed of the kNN backend.
#' @param .verbose Boolean or integer. Controls verbosity.
#'
#' @returns A data.table, one row per kept query cell, with `cell_id`,
#' `predicted_<label_column>`, `confidence_<label_column>` (the top score) and
#' one `score_<label>` column per label.
#'
#' @export
#'
#' @references Stuart, et al., Cell, 2019
transfer_labels_seurat_sc <- S7::new_generic(
  name = "transfer_labels_seurat_sc",
  dispatch_args = "reference",
  fun = function(
    reference,
    query,
    label_column,
    weight_embedding,
    features = NULL,
    transfer_params = params_sc_seurat_transfer(),
    seed = 42L,
    .verbose = TRUE
  ) {
    S7::S7_dispatch()
  }
)

#' @method transfer_labels_seurat_sc SingleCells
#'
#' @export
S7::method(transfer_labels_seurat_sc, SingleCells) <- function(
  reference,
  query,
  label_column,
  weight_embedding,
  features = NULL,
  transfer_params = params_sc_seurat_transfer(),
  seed = 42L,
  .verbose = TRUE
) {
  # checks
  checkmate::assertTRUE(S7::S7_inherits(reference, SingleCells))
  checkmate::assertTRUE(S7::S7_inherits(query, SingleCells))
  checkmate::qassert(label_column, "S1")
  checkmate::assertMatrix(weight_embedding, mode = "numeric")
  checkmate::qassert(features, c("0", "S+"))
  assertScSeuratTransferParams(transfer_params)
  checkmate::qassert(seed, "I1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  # function body
  query_cells <- get_cells_to_keep(query)
  if (nrow(weight_embedding) != length(query_cells)) {
    stop(sprintf(
      "weight_embedding needs %i rows, one per kept query cell, got %i.",
      length(query_cells),
      nrow(weight_embedding)
    ))
  }
  if (
    !is.null(rownames(weight_embedding)) &&
      !identical(rownames(weight_embedding), get_cell_names(query, TRUE))
  ) {
    stop(paste(
      "The rows of weight_embedding are not the kept query cells. Set the",
      "same filter on both (get_gene_activity() syncs it)."
    ))
  }

  ref_ids <- get_gene_names(reference)
  if (is.null(features)) {
    hvg <- get_hvg(reference)
    if (length(hvg) == 0L) {
      stop("Pass features or run find_hvg_sc() on the reference.")
    }
    features <- ref_ids[hvg + 1L]
  }
  query_ids <- get_gene_names(query)
  shared <- features[features %in% ref_ids & features %in% query_ids]
  if (length(shared) == 0L) {
    stop("No feature is in both the reference and the query.")
  }

  obs <- get_sc_obs(reference, cols = label_column, filtered = TRUE)
  if (!label_column %in% names(obs)) {
    stop(sprintf("Reference obs has no column '%s'.", label_column))
  }
  labels <- factor(obs[[label_column]], exclude = NULL)
  label_levels <- levels(labels)

  knn_params <- transfer_params[
    setdiff(
      names(transfer_params),
      c("n_cc", "k_anchor", "k_score", "scale_max", "l2_norm", "k_weight", "sd")
    )
  ]
  scores <- rs_transfer_labels_seurat(
    ref_genes = get_rust_count_gene_f_path(reference),
    ref_cells = get_cells_to_keep(reference),
    ref_features = match(shared, ref_ids) - 1L,
    query_genes = get_rust_count_gene_f_path(query),
    query_cells = query_cells,
    query_features = match(shared, query_ids) - 1L,
    ref_labels = as.integer(labels) - 1L,
    n_labels = length(label_levels),
    weight_embedding = unname(weight_embedding),
    n_cc = transfer_params$n_cc,
    k_anchor = transfer_params$k_anchor,
    k_score = transfer_params$k_score,
    scale_max = transfer_params$scale_max,
    l2_norm = transfer_params$l2_norm,
    k_weight = transfer_params$k_weight,
    sd = transfer_params$sd,
    knn_params = knn_params,
    seed = seed,
    verbose = parse_verbosity(.verbose)
  )

  pred_col <- sprintf("predicted_%s", label_column)
  conf_col <- sprintf("confidence_%s", label_column)
  top <- max.col(scores, ties.method = "first")
  out <- data.table::data.table(
    cell_id = get_cell_names(query, filtered = TRUE),
    predicted = label_levels[top],
    confidence = scores[cbind(seq_len(nrow(scores)), top)]
  )
  data.table::setnames(out, c("predicted", "confidence"), c(pred_col, conf_col))

  new_obs <- data.table::data.table(cell_idx = query_cells + 1L)
  new_obs[[pred_col]] <- out[[pred_col]]
  new_obs[[conf_col]] <- out[[conf_col]]
  get_sc_duckdb(query)$join_data_obs(new_obs)

  colnames(scores) <- sprintf("score_%s", label_levels)

  cbind(out, data.table::as.data.table(scores))
}
