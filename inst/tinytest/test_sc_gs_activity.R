# sc processing ----------------------------------------------------------------

source("helper_sc.R", local = TRUE)

library(magrittr)

test_temp_dir <- sc_test_dir("gs_activitiy")

## testing parameters ----------------------------------------------------------

# thresholds
min_lib_size <- 300L
min_genes_exp <- 45L
min_cells_exp <- 500L
# hvg
hvg_to_keep <- 30L
# pca
no_pcs <- 10L

## synthetic test data ---------------------------------------------------------

single_cell_test_data <- sc_test_fixture(
  min_lib_size = min_lib_size,
  min_genes_exp = min_genes_exp,
  min_cells_exp = min_cells_exp,
  hvg_to_keep = hvg_to_keep,
  no_pcs = no_pcs
)

genes_pass <- single_cell_test_data$genes_pass
cells_pass <- single_cell_test_data$cells_pass

## underlying class ------------------------------------------------------------

sc_object <- sc_test_object(test_temp_dir, single_cell_test_data)

sc_object <- find_hvg_sc(
  object = sc_object,
  hvg_no = hvg_to_keep,
  .verbose = FALSE
)

sc_object <- calculate_pca_sc(sc_object, no_pcs = no_pcs, .verbose = FALSE)

# tests ------------------------------------------------------------------------

## aucell ----------------------------------------------------------------------

auc_gene_sets <- list(
  markers_cell_type_1 = sprintf("gene_%03d", 1:10),
  markers_cell_type_2 = sprintf("gene_%03d", 11:20),
  markers_cell_type_3 = sprintf("gene_%03d", 21:30)
)

bad_list <- list(markers = sample(letters, 10))

auc_methods <- c("wilcox", "recovery", "ap")

auc_res <- purrr::map(auc_methods, \(m) {
  aucell_sc(
    object = sc_object,
    gs_list = auc_gene_sets,
    aucell_params = params_sc_aucell(auc_type = m),
    .verbose = FALSE
  )
})
names(auc_res) <- auc_methods

obs_table_red <- sc_object[[c("cell_id", "cell_grp")]]

cells_per_cluster <- split(
  obs_table_red$cell_id,
  obs_table_red$cell_grp
)

expect_error(
  current = suppressWarnings(aucell_sc(
    object = sc_object,
    gs_list = bad_list,
    .verbose = FALSE
  )),
  info = paste("aucell: error when provided a list where nothing matches.")
)

expect_error(
  current = params_sc_aucell(auc_type = "auroc"),
  info = "aucell: the removed auroc statistic errors"
)

for (m in auc_methods) {
  expect_true(
    current = checkmate::testMatrix(
      auc_res[[m]],
      mode = "numeric",
      ncols = length(auc_gene_sets),
      nrows = length(get_cells_to_keep(sc_object)),
      col.names = "named",
      row.names = "named"
    ),
    info = sprintf("aucell %s - correct matrix shape and naming", m)
  )

  for (ct in names(cells_per_cluster)) {
    cells_out <- setdiff(
      get_cell_names(sc_object, filtered = TRUE),
      cells_per_cluster[[ct]]
    )
    marker_col <- sprintf("markers_%s", ct)

    expect_true(
      current = mean(auc_res[[m]][cells_per_cluster[[ct]], marker_col]) >=
        mean(auc_res[[m]][cells_out, marker_col]),
      info = sprintf(
        "aucell %s - %s markers score higher in the matching cells",
        m,
        ct
      )
    )
  }
}

# standardisation z-scores each gene set across the cells
auc_res_std <- aucell_sc(
  object = sc_object,
  gs_list = auc_gene_sets,
  aucell_params = params_sc_aucell(auc_type = "ap", standardise = TRUE),
  .verbose = FALSE
)

expect_true(
  current = all(abs(colMeans(auc_res_std)) < 1e-3) &&
    all(abs(apply(auc_res_std, 2, sd) - 1) < 1e-2),
  info = "aucell standardise - the gene set columns are z-scored"
)

# max_rank only bites on the recovery curve
auc_res_recovery_wide <- aucell_sc(
  object = sc_object,
  gs_list = auc_gene_sets,
  aucell_params = params_sc_aucell(auc_type = "recovery", max_rank = 50),
  .verbose = FALSE
)

expect_false(
  current = isTRUE(all.equal(
    auc_res_recovery_wide,
    auc_res[["recovery"]],
    check.attributes = FALSE
  )),
  info = "aucell max_rank - changes the recovery scores"
)

auc_res_wilcox_wide <- aucell_sc(
  object = sc_object,
  gs_list = auc_gene_sets,
  aucell_params = params_sc_aucell(auc_type = "wilcox", max_rank = 50),
  .verbose = FALSE
)

expect_equivalent(
  current = auc_res_wilcox_wide,
  target = auc_res[["wilcox"]],
  info = "aucell max_rank - ignored by the wilcox statistic"
)

# the streamed path chunks the cells, the results must not care
auc_res_streamed <- aucell_sc(
  object = sc_object,
  gs_list = auc_gene_sets,
  aucell_params = params_sc_aucell(auc_type = "wilcox"),
  streaming = TRUE,
  .verbose = FALSE
)

expect_equivalent(
  current = auc_res_streamed,
  target = auc_res[["wilcox"]],
  info = "aucell - streamed and in-memory paths agree"
)

expect_equal(
  current = params_sc_aucell()$auc_type,
  target = "recovery",
  info = "aucell: the SCENIC recovery statistic is the default"
)

### signed gene sets -----------------------------------------------------------

signed_gene_sets <- list(
  signed = list(
    pos = auc_gene_sets$markers_cell_type_1,
    neg = auc_gene_sets$markers_cell_type_2
  ),
  plain = auc_gene_sets$markers_cell_type_3
)

auc_res_signed <- aucell_sc(
  object = sc_object,
  gs_list = signed_gene_sets,
  aucell_params = params_sc_aucell(auc_type = "wilcox", w_neg = 0.5),
  .verbose = FALSE
)

auc_plain <- unclass(auc_res[[which(auc_methods == "wilcox")]])

expect_equal(
  current = unname(auc_res_signed[, "signed"]),
  target = unname(pmax(auc_plain[, 1] - 0.5 * auc_plain[, 2], 0)),
  tolerance = 1e-6,
  info = "aucell signed - the clamped difference of the two halves"
)

expect_equal(
  current = unname(auc_res_signed[, "plain"]),
  target = unname(auc_plain[, 3]),
  tolerance = 1e-6,
  info = "aucell signed - a plain set next to a signed one is unchanged"
)

expect_error(
  current = aucell_sc(
    object = sc_object,
    gs_list = signed_gene_sets,
    aucell_params = params_sc_aucell(standardise = TRUE),
    .verbose = FALSE
  ),
  info = "aucell signed - refuses standardise"
)

expect_error(
  current = aucell_sc(
    object = sc_object,
    gs_list = list(a = list(up = "gene_001")),
    .verbose = FALSE
  ),
  info = "aucell signed - only pos and neg are allowed"
)

## ucell -----------------------------------------------------------------------

ucell_params <- params_sc_ucell(max_rank = 30L)

ucell_res <- ucell_sc(
  object = sc_object,
  gs_list = signed_gene_sets,
  ucell_params = ucell_params,
  .verbose = FALSE
)

# the definition, on the raw counts
raw_counts <- as.matrix(sc_object[,, assay = "raw", return_format = "cell"])

ucell_ref <- function(genes, n_missing = 0L, max_rank = 30) {
  n <- length(genes) + n_missing
  apply(raw_counts, 1, \(x) {
    ranks <- rep(max_rank, length(x))
    names(ranks) <- colnames(raw_counts)
    detected <- x > 0
    ranks[detected] <- pmin(rank(-x[detected]), max_rank)
    u <- sum(ranks[genes]) + n_missing * max_rank - n * (n + 1) / 2
    1 - u / (n * max_rank - n * (n + 1) / 2)
  })
}

expect_equal(
  current = unname(ucell_res[, "plain"]),
  target = unname(ucell_ref(signed_gene_sets$plain)),
  tolerance = 1e-6,
  info = "ucell - matches the definition"
)

expect_equal(
  current = unname(ucell_res[, "signed"]),
  target = unname(pmax(
    ucell_ref(signed_gene_sets$signed$pos) -
      ucell_ref(signed_gene_sets$signed$neg),
    0
  )),
  tolerance = 1e-6,
  info = "ucell - signed gene sets give the delta score"
)

duplicated_sets <- list(
  signed = purrr::map(signed_gene_sets$signed, \(x) rep(x, 3)),
  plain = rep(signed_gene_sets$plain, 3)
)

expect_equal(
  current = ucell_sc(
    object = sc_object,
    gs_list = duplicated_sets,
    ucell_params = ucell_params,
    .verbose = FALSE
  ),
  target = ucell_res,
  info = "ucell - duplicated genes count once"
)

# UCell ranks the undetected genes too, which only sit at the cap once their
# average rank is past it
if (requireNamespace("UCell", quietly = TRUE)) {
  n_det <- rowSums(raw_counts > 0)
  at_cap <- n_det + (ncol(raw_counts) - n_det + 1) / 2 >= 30
  ref <- UCell::ScoreSignatures_UCell(
    methods::as(t(raw_counts), "CsparseMatrix"),
    features = list(
      signed = c(
        paste0(signed_gene_sets$signed$pos, "+"),
        paste0(signed_gene_sets$signed$neg, "-")
      ),
      plain = signed_gene_sets$plain
    ),
    maxRank = 30
  )
  expect_true(
    current = any(at_cap) &&
      max(abs(unclass(ucell_res)[at_cap, ] - ref[at_cap, ])) < 1e-6,
    info = "ucell - matches UCell"
  )
}

expect_equal(
  current = ucell_sc(
    object = sc_object,
    gs_list = signed_gene_sets,
    ucell_params = ucell_params,
    streaming = TRUE,
    .verbose = FALSE
  ),
  target = ucell_res,
  info = "ucell - streamed and in-memory paths agree"
)

gs_missing <- list(a = c("gene_001", "gene_002", "not_a_gene"))

expect_warning(
  current = ucell_sc(sc_object, gs_missing, ucell_params, .verbose = FALSE),
  pattern = "1 genes",
  info = "ucell - genes that are not in the data warn"
)

expect_equal(
  current = unname(suppressWarnings(ucell_sc(
    object = sc_object,
    gs_list = gs_missing,
    ucell_params = ucell_params,
    .verbose = FALSE
  ))[, 1]),
  target = unname(ucell_ref(gs_missing$a[1:2], n_missing = 1L)),
  tolerance = 1e-6,
  info = "ucell - missing genes are imputed at the cap"
)

expect_equal(
  current = unname(suppressWarnings(ucell_sc(
    object = sc_object,
    gs_list = gs_missing,
    ucell_params = params_sc_ucell(max_rank = 30L, missing_genes = "skip"),
    .verbose = FALSE
  ))[, 1]),
  target = unname(ucell_ref(gs_missing$a[1:2])),
  tolerance = 1e-6,
  info = "ucell - missing genes can be skipped"
)

expect_error(
  current = ucell_sc(sc_object, bad_list, .verbose = FALSE),
  pattern = "markers",
  info = "ucell - a gene set without any gene in the data errors"
)

## smoothing -------------------------------------------------------------------

expect_error(
  current = smooth_scores_sc(sc_object, ucell_res),
  info = "smoothing - needs a kNN graph"
)

sc_object_knn <- find_neighbours_sc(sc_object, .verbose = FALSE)

smoothed <- smooth_scores_sc(sc_object_knn, ucell_res, k = 5L, decay = 0.2)

knn_ref <- get_knn_mat(sc_object_knn)[, 1:5] + 1L
weights <- 0.8^(0:5)
scores_ref <- ucell_res[, "plain"]

expect_equal(
  current = unname(smoothed[, "plain_knn"]),
  target = unname(
    (scores_ref +
      as.vector(
        matrix(scores_ref[knn_ref], ncol = 5) %*% weights[-1]
      )) /
      sum(weights)
  ),
  tolerance = 1e-6,
  info = "smoothing - weighted mean over the neighbours"
)

expect_true(
  current = all(
    unclass(smooth_scores_sc(sc_object_knn, ucell_res, up_only = TRUE)) >=
      unclass(ucell_res) - 1e-12
  ),
  info = "smoothing - up_only never lowers a score"
)

expect_equal(
  current = unname(unclass(smooth_scores_sc(
    sc_object_knn,
    ucell_res,
    decay = 1
  ))),
  target = unname(unclass(ucell_res)),
  info = "smoothing - full decay leaves the scores alone"
)

expect_error(
  current = smooth_scores_sc(sc_object_knn, ucell_res, k = 1000L),
  info = "smoothing - k cannot exceed the kNN graph"
)


## module scores ---------------------------------------------------------------

module_scores <- module_scores_sc(
  object = sc_object,
  gs_list = auc_gene_sets,
  .verbose = FALSE
)

module_scores_streaming <- module_scores_sc(
  object = sc_object,
  gs_list = auc_gene_sets,
  .verbose = FALSE,
  streaming = TRUE
)

expect_error(
  current = suppressWarnings(module_scores_sc(
    object = sc_object,
    gs_list = bad_list,
    .verbose = FALSE
  )),
  info = paste(
    "module-scores: error when provided a list where nothing matches."
  )
)

expect_true(
  current = checkmate::testMatrix(
    module_scores,
    mode = "numeric",
    ncols = length(auc_gene_sets),
    nrows = length(get_cells_to_keep(sc_object)),
    col.names = "named",
    row.names = "named"
  ),
  info = paste(
    "module scores what you'd expect"
  )
)

expect_true(
  current = checkmate::testMatrix(
    module_scores_streaming,
    mode = "numeric",
    ncols = length(auc_gene_sets),
    nrows = length(get_cells_to_keep(sc_object)),
    col.names = "named",
    row.names = "named"
  ),
  info = paste(
    "module scores what you'd expect (streaming version)"
  )
)

expect_equivalent(
  current = module_scores,
  target = module_scores_streaming,
  info = paste(
    "the two versions are equivalent"
  )
)

expect_true(
  current = mean(module_scores[
    cells_per_cluster$cell_type_1,
    "markers_cell_type_1"
  ]) >=
    mean(module_scores[
      setdiff(
        get_cell_names(sc_object, filtered = TRUE),
        cells_per_cluster$cell_type_1
      ),
      "markers_cell_type_1"
    ]),
  info = paste(
    "modules score values of expected cells",
    "with expected genes is higher (cell type 1)"
  )
)

expect_true(
  current = mean(module_scores[
    cells_per_cluster$cell_type_2,
    "markers_cell_type_2"
  ]) >=
    mean(module_scores[
      setdiff(
        get_cell_names(sc_object, filtered = TRUE),
        cells_per_cluster$cell_type_2
      ),
      "markers_cell_type_2"
    ]),
  info = paste(
    "modules score values of expected cells",
    "with expected genes is higher (cell type 2)"
  )
)

expect_true(
  current = mean(module_scores[
    cells_per_cluster$cell_type_3,
    "markers_cell_type_3"
  ]) >=
    mean(module_scores[
      setdiff(
        get_cell_names(sc_object, filtered = TRUE),
        cells_per_cluster$cell_type_3
      ),
      "markers_cell_type_3"
    ]),
  info = paste(
    "modules score values of expected cells",
    "with expected genes is higher (cell type 3)"
  )
)

## vision pathway score --------------------------------------------------------

set.seed(42L)

vision_gs <- list(
  gs_1 = list(
    pos = sprintf("gene_%03d", 1:10),
    neg = sprintf("gene_%03d", 11:30)
  ),
  gs_2 = list(
    pos = sprintf("gene_%03d", 11:20),
    neg = sprintf("gene_%03d", c(1:10, 21:40))
  ),
  gs_3 = list(
    pos = sprintf("gene_%03d", 21:30)
  ),
  gs_4 = list(
    pos = sample(get_gene_names(sc_object)[30:80], 11),
    neg = sample(get_gene_names(sc_object)[30:80], 9)
  ),
  gs_5 = list(
    pos = sample(get_gene_names(sc_object)[30:80], 6),
    neg = sample(get_gene_names(sc_object)[30:80], 14)
  ),
  gs_6 = list(
    pos = sample(get_gene_names(sc_object)[30:80], 2),
    neg = sample(get_gene_names(sc_object)[30:80], 8)
  )
)

available <- get_gene_names(sc_object)

vision_gs <- lapply(vision_gs, function(gs) {
  lapply(gs, intersect, available)
})

vision_res <- vision_sc(
  object = sc_object,
  gs_list = vision_gs,
  .verbose = FALSE
)

expect_true(
  current = checkmate::testMatrix(
    vision_res,
    mode = "numeric",
    ncols = length(vision_gs),
    nrows = length(get_cells_to_keep(sc_object)),
    col.names = "named",
    row.names = "named"
  ),
  info = paste(
    "vision (matrix) outputs what you'd expect"
  )
)

expect_true(
  current = sign(mean(vision_res[, 1])) == -1,
  info = "vision - delta gene set v1 has negative avg scores"
)

expect_true(
  current = sign(mean(vision_res[, 2])) == -1,
  info = "vision - delta gene set v2 has negative avg scores"
)

expect_true(
  current = sign(mean(vision_res[, 3])) == 1,
  info = "vision - gene set withou delta has positive signs"
)

### vision with auto-correlation -----------------------------------------------

vision_res_auto <- vision_w_autocor_sc(
  object = sc_object,
  gs_list = vision_gs,
  embd_to_use = "pca",
  vision_params = params_sc_vision(n_perm = 100L),
  .verbose = FALSE
)

expect_equivalent(
  current = vision_res_auto$vision_matrix,
  target = unclass(vision_res),
  info = "vision w autocor - matrix is still sensible"
)

expect_true(
  current = checkmate::testDataTable(
    vision_res_auto$auto_cor_dt,
    nrows = length(vision_gs)
  ),
  info = "vision w autocor - autocor data.table is correct"
)

expect_equivalent(
  current = vision_res_auto$auto_cor_dt$p_val < 0.05,
  target = c(rep(TRUE, 3), rep(FALSE, 3)),
  info = "vision w autocor - correct gene sets are significant"
)

vision_res_auto_v2 <- vision_w_autocor_sc(
  object = sc_object,
  gs_list = vision_gs[1:4],
  embd_to_use = "pca",
  vision_params = params_sc_vision(n_perm = 100L),
  .verbose = FALSE
)

expect_true(
  current = checkmate::testMatrix(
    vision_res_auto_v2$vision_matrix,
    mode = "numeric",
    ncols = 4, # reduced
    nrows = length(get_cells_to_keep(sc_object)),
    col.names = "named",
    row.names = "named"
  ),
  info = paste(
    "vision (matrix) outputs with 4 gene sets what you'd expect"
  )
)

## hotspots --------------------------------------------------------------------

### auto-correlations ----------------------------------------------------------

hotspot_autocor_danb_res <- hotspot_autocor_sc(
  object = sc_object,
  .verbose = FALSE
)

expect_true(
  current = checkmate::testDataTable(hotspot_autocor_danb_res, nrows = 81L),
  info = "hotspot - local correlation expected outputs"
)

expect_true(
  current = all(hotspot_autocor_danb_res$fdr[1:30] <= 0.05),
  info = "hotspot - local correlations significant were expected - DANB"
)

expect_true(
  current = mean(hotspot_autocor_danb_res$gearys_c[1:30]) >=
    mean(hotspot_autocor_danb_res$gearys_c[31:nrow(hotspot_autocor_danb_res)]),
  info = "hotspot - average Geary's C higher in expected genes - DANB"
)

hotspot_autocor_normal_res <- hotspot_autocor_sc(
  object = sc_object,
  hotspot_params = params_sc_hotspot(model = "normal"),
  .verbose = FALSE
)

expect_true(
  current = all(hotspot_autocor_normal_res$fdr[1:30] <= 0.05),
  info = "hotspot - local correlations significant were expected - normal"
)

expect_true(
  current = mean(hotspot_autocor_normal_res$gearys_c[1:30]) >=
    mean(hotspot_autocor_normal_res$gearys_c[
      31:nrow(hotspot_autocor_normal_res)
    ]),
  info = "hotspot - average Geary's C higher in expected genes - normal"
)

#### weighted graph ------------------------------------------------------------

# The Gaussian kernel is the one hotspot path that reads the raw distance
# magnitudes, so it is the one that moved when the kNN graph stopped handing
# back squared Euclidean distances.
hotspot_autocor_weighted_res <- hotspot_autocor_sc(
  object = sc_object,
  hotspot_params = params_sc_hotspot(weighted_graph = TRUE),
  .verbose = FALSE
)

expect_true(
  current = all(hotspot_autocor_weighted_res$fdr[1:30] <= 0.05),
  info = "hotspot - local correlations significant were expected - weighted"
)

expect_true(
  current = mean(hotspot_autocor_weighted_res$gearys_c[1:30]) >=
    mean(hotspot_autocor_weighted_res$gearys_c[
      31:nrow(hotspot_autocor_weighted_res)
    ]),
  info = "hotspot - average Geary's C higher in expected genes - weighted"
)

#### streaming -----------------------------------------------------------------

hotspot_autocor_danb_res_streaming <- hotspot_autocor_sc(
  object = sc_object,
  streaming = TRUE,
  .verbose = FALSE
)

expect_equal(
  current = hotspot_autocor_danb_res_streaming,
  target = hotspot_autocor_danb_res,
  info = "hotspot - streaming engine behaves for auto-correlations"
)

#### gene subset ---------------------------------------------------------------

hotspot_autocor_danb_res_small <- hotspot_autocor_sc(
  object = sc_object,
  genes_to_take = get_gene_names(sc_object)[1:50],
  .verbose = FALSE
)

expect_true(
  current = checkmate::testDataTable(
    hotspot_autocor_danb_res_small,
    nrows = 50L
  ),
  info = "hotspot - local correlation expected outputs - reduced genes"
)

#### cell subset ---------------------------------------------------------------

cells_to_take <- sc_object[[]][cell_grp != "cell_type_1", cell_id]

hotspot_autocor_danb_res_cell_subset <- hotspot_autocor_sc(
  object = sc_object,
  cells_to_take = cells_to_take,
  .verbose = FALSE
)

# the first 10 genes should have much lower spatial correlation and Z-scores

expect_true(
  current = mean(hotspot_autocor_danb_res$gearys_c[1:10]) >
    mean(hotspot_autocor_danb_res_cell_subset$gearys_c[1:10]),
  info = "hotspot - local corr: sample removal as expected impact on gaery's c"
)

expect_true(
  current = mean(hotspot_autocor_danb_res$z_score[1:10]) >
    mean(hotspot_autocor_danb_res_cell_subset$z_score[1:10]),
  info = "hotspot - local corr: sample removal as expected impact on z scores"
)

### gene-gene correlations -----------------------------------------------------

hotspot_gene_gene_cor <- hotspot_gene_cor_sc(
  object = sc_object,
  genes_to_take = hotspot_autocor_danb_res[fdr <= 0.05, gene_id],
  .verbose = FALSE
)

hotspot_gene_gene_cor_streaming <- hotspot_gene_cor_sc(
  object = sc_object,
  genes_to_take = hotspot_autocor_danb_res[fdr <= 0.05, gene_id],
  streaming = TRUE,
  .verbose = FALSE
)

expect_equal(
  current = hotspot_gene_gene_cor$z,
  target = hotspot_gene_gene_cor_streaming$z,
  # tiny differences due to the batch-wise calculations here
  tolerance = 1e-5,
  info = paste(
    "hotspot - gene-gene corr:",
    "streaming and in-memory z matrix equivalence"
  )
)

expect_equal(
  current = hotspot_gene_gene_cor$cor,
  target = hotspot_gene_gene_cor_streaming$cor,
  # tiny differences due to the batch-wise calculations here
  tolerance = 1e-5,
  info = paste(
    "hotspot - gene-gene corr:",
    "streaming and in-memory cor matrix equivalence"
  )
)

hotspot_gene_gene_cor <- generate_hotspot_membership(hotspot_gene_gene_cor)

hotspot_gene_gene_cor_streaming <- generate_hotspot_membership(
  hotspot_gene_gene_cor_streaming
)

expect_equivalent(
  current = get_hotspot_membership(hotspot_gene_gene_cor)$cluster_member,
  target = get_hotspot_membership(
    hotspot_gene_gene_cor_streaming
  )$cluster_member,
  info = paste(
    "hotspot - gene-gene corr:",
    "streaming and in-memory cluster membership equivalence"
  )
)

expect_true(
  current = sum(
    !is.na(hotspot_gene_gene_cor$module_membership$cluster_member)
  ) ==
    30L,
  info = paste(
    "hotspot - gene-gene corr:",
    "expected cluster membership"
  )
)

## scenic ----------------------------------------------------------------------

### synthetic data -------------------------------------------------------------

#### tfs -----------------------------------------------------------------------

# some of these are CLEARLY associated with other genes in terms of correlation
# structure
tfs <- sprintf("gene_%03i", c(1, 2, 11, 12, 21, 22, 50, 60, 70, 80, 90, 100))

tf_to_gene_map <- list(
  sprintf("gene_%03i", 1:10),
  sprintf("gene_%03i", 1:10),
  sprintf("gene_%03i", 11:20),
  sprintf("gene_%03i", 11:20),
  sprintf("gene_%03i", 21:30),
  sprintf("gene_%03i", 21:30)
) %>%
  `names<-`(sprintf("gene_%03i", c(1, 2, 11, 12, 21, 22)))

#### motif ranks ---------------------------------------------------------------

# Synthetic motif rankings: 100 genes x 6 motifs
# Lower rank = stronger regulatory potential
# motif_1: genes 1-5 ranked high (cell type A, first half)
# motif_2: genes 6-10 ranked high (cell type A, second half)
# motif_3: genes 11-15 ranked high (cell type B, first half)
# motif_4: genes 16-20 ranked high (cell type B, second half)
# motif_5: genes 21-25 ranked high (cell type C, first half)
# motif_6: genes 26-30 ranked high (cell type C, second half)

set.seed(42L)
n_genes <- 100L
n_motifs <- 6L
gene_names <- sprintf("gene_%03i", seq_len(n_genes))

# start with random rankings per motif
scenic_rankings <- matrix(0L, nrow = n_genes, ncol = n_motifs)
rownames(scenic_rankings) <- gene_names
colnames(scenic_rankings) <- sprintf("motif_%i", seq_len(n_motifs))

# each motif has 5 "true" target genes ranked in top 5, rest shuffled
motif_targets <- list(
  motif_1 = 1:5,
  motif_2 = 6:10,
  motif_3 = 11:15,
  motif_4 = 16:20,
  motif_5 = 21:25,
  motif_6 = 26:30
)

for (j in seq_len(n_motifs)) {
  targets <- motif_targets[[j]]
  non_targets <- setdiff(seq_len(n_genes), targets)
  # Targets get ranks 1-5, non-targets get shuffled 6-100
  scenic_rankings[targets, j] <- sample(seq_along(targets))
  scenic_rankings[non_targets, j] <- sample(
    (length(targets) + 1L):n_genes,
    length(non_targets)
  )
}

#### motif tf annotations ------------------------------------------------------

scenic_annot <- data.table::data.table(
  motif = c(
    "motif_1",
    "motif_2",
    "motif_3",
    "motif_4",
    "motif_5",
    "motif_6",
    "motif_1",
    "motif_3"
  ),
  TF = c(
    "gene_001",
    "gene_002",
    "gene_011",
    "gene_012",
    "gene_021",
    "gene_022",
    "gene_050",
    "gene_060"
  ),
  direct_annotation = c(
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    FALSE,
    FALSE
  ),
  inferred_orthology = c(
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE
  ),
  inferred_motif_sim = c(
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    FALSE,
    TRUE,
    TRUE
  ),
  annotationSource = factor(c(
    rep("directAnnotation", 6),
    rep("inferredBy_MotifSimilarity", 2)
  )),
  description = "synthetic"
)

#### functions -----------------------------------------------------------------

check_tf_importances <- function(x, tf_to_gene_map = tf_to_gene_map) {
  # checks
  checkmate::assertMatrix(
    x,
    mode = "numeric",
    row.names = "named",
    col.names = "named"
  )
  checkmate::assertList(tf_to_gene_map)

  expected_imp <- rep(FALSE, times = length(tf_to_gene_map))
  represented_genes <- rownames(x)

  for (i in seq_along(tf_to_gene_map)) {
    tf_i <- names(tf_to_gene_map)[[i]]
    genes_i <- intersect(tf_to_gene_map[[i]], represented_genes)
    not_genes_i <- setdiff(represented_genes, genes_i)

    expected_imp[[i]] <- mean(x[genes_i, tf_i]) > mean(x[not_genes_i, tf_i])
  }

  names(expected_imp) <- names(tf_to_gene_map)

  expected_imp
}

### gene filtering -------------------------------------------------------------

genes_pre_filter <- get_sc_var(sc_object)

filtered_genes <- genes_pre_filter[no_cells_exp >= 500L, gene_id]

genes_to_keep_scenic <- scenic_gene_filter_sc(
  object = sc_object,
  # absurdly high, but releted to synthetic data
  scenic_params = params_scenic(min_counts = 500L),
  .verbose = FALSE
)

expect_true(
  current = checkmate::qtest(genes_to_keep_scenic, "S+"),
  info = "scenic_gene_filter returning right type"
)

expect_true(
  current = length(setdiff(filtered_genes, genes_to_keep_scenic)) == 0,
  info = "scenic_gene_filter returning the right genes"
)

### scenic tf <> gene ----------------------------------------------------------

expect_true(
  current = length(intersect(tfs, filtered_genes)) > 6,
  info = "sensible tf numbers pass"
)

#### rf ------------------------------------------------------------------------

# test various batch sizes and check that stuff behaves
rf_scenic_res_batch_32 <- scenic_grn_sc(
  object = sc_object,
  tf_ids = tfs,
  genes_to_take = genes_to_keep_scenic,
  scenic_params = params_scenic(gene_batch_size = 32L),
  .verbose = FALSE
)

expect_true(
  current = checkmate::testClass(rf_scenic_res_batch_32, "ScenicGrn"),
  info = "scenic correct class returned"
)

expect_true(
  current = checkmate::testMatrix(
    as.matrix(rf_scenic_res_batch_32),
    mode = "numeric",
    row.names = "named",
    col.names = "named"
  ),
  info = "scenic correct as.matrix() behaves"
)

importances_rf_batch_32 <- check_tf_importances(
  x = as.matrix(rf_scenic_res_batch_32),
  tf_to_gene_map = tf_to_gene_map
)

expect_true(
  current = all(importances_rf_batch_32),
  info = "scenic grn: rf (batch size 32) returns correct res"
)

##### other batch sizes --------------------------------------------------------

rf_scenic_res_batch_16 <- scenic_grn_sc(
  object = sc_object,
  tf_ids = tfs,
  genes_to_take = genes_to_keep_scenic,
  scenic_params = params_scenic(gene_batch_size = 16L),
  .verbose = FALSE
)

rf_scenic_res_batch_1 <- scenic_grn_sc(
  object = sc_object,
  tf_ids = tfs,
  genes_to_take = genes_to_keep_scenic,
  scenic_params = params_scenic(gene_batch_size = 1L),
  .verbose = FALSE
)

importances_rf_batch_16 <- check_tf_importances(
  x = as.matrix(rf_scenic_res_batch_16),
  tf_to_gene_map = tf_to_gene_map
)

importances_rf_batch_1 <- check_tf_importances(
  x = as.matrix(rf_scenic_res_batch_1),
  tf_to_gene_map = tf_to_gene_map
)

expect_true(
  current = all(importances_rf_batch_16),
  info = "scenic grn: rf (batch size 16) returns correct res"
)

expect_true(
  current = all(importances_rf_batch_1),
  info = "scenic grn: rf (batch size 1) returns correct res"
)

##### add tf <> gene info ------------------------------------------------------

cor_threshold <- 0.03

expect_warning(
  current = get_tf_to_gene(rf_scenic_res_batch_32),
  info = "scenic grn: no tf to gene added yet warning"
)

rf_scenic_res_batch_32 <- identify_tf_to_genes(
  rf_scenic_res_batch_32,
  .verbose = FALSE
)

expect_true(
  current = checkmate::testDataTable(get_tf_to_gene(rf_scenic_res_batch_32)),
  info = "scenic grn: tf to gene added - right type"
)

expect_true(
  current = checkmate::testNames(
    names(get_tf_to_gene(rf_scenic_res_batch_32)),
    must.include = c("tf", "gene", "importance")
  ),
  info = "scenic grn: tf to gene added - columns"
)

nrow_before <- nrow(get_tf_to_gene(rf_scenic_res_batch_32))

rf_scenic_res_batch_32 <- tf_to_genes_correlations(
  x = rf_scenic_res_batch_32,
  object = sc_object,
  rho_threshold = cor_threshold,
  .verbose = FALSE
)

expect_true(
  current = checkmate::testNames(
    names(get_tf_to_gene(rf_scenic_res_batch_32)),
    must.include = c("tf", "gene", "importance", "pairwise_cor")
  ),
  info = "scenic grn: tf to gene added - correlation added"
)

nrow_after <- nrow(get_tf_to_gene(rf_scenic_res_batch_32))

expect_true(
  current = nrow_after < nrow_before,
  info = "scenic grn: correlation filter behaves"
)

expect_true(
  current = all(
    get_tf_to_gene(rf_scenic_res_batch_32)[["pairwise_cor"]] >= cor_threshold
  ),
  info = "scenic grn: correlation filter behaves - test2"
)

rf_scenic_res_batch_32 <- tf_to_genes_motif_enrichment(
  x = rf_scenic_res_batch_32,
  motif_rankings = scenic_rankings,
  annot_data = scenic_annot,
  cis_target_params = params_cistarget(
    nes_threshold = 0.5,
    high_conf_cats = "directAnnotation",
    low_conf_cats = "inferredBy_MotifSimilarity"
  ),
  .verbose = FALSE
)

expect_true(
  current = checkmate::testDataTable(
    x = get_cistarget_res(rf_scenic_res_batch_32)
  ),
  info = "cistarget results added"
)

expect_true(
  current = checkmate::testNames(
    names(get_tf_to_gene(rf_scenic_res_batch_32)),
    must.include = c(
      "tf",
      "gene",
      "importance",
      "pairwise_cor",
      "in_leading_edge"
    )
  ),
  info = "scenic grn: motif - motif annotations added"
)

#### extra trees ---------------------------------------------------------------

et_scenic_res_batch_32 <- scenic_grn_sc(
  object = sc_object,
  tf_ids = tfs,
  genes_to_take = genes_to_keep_scenic,
  scenic_params = params_scenic(
    gene_batch_size = 32L,
    learner_type = "extratrees"
  ),
  .verbose = FALSE
)

et_scenic_res_batch_16 <- scenic_grn_sc(
  object = sc_object,
  tf_ids = tfs,
  genes_to_take = genes_to_keep_scenic,
  scenic_params = params_scenic(
    gene_batch_size = 16L,
    learner_type = "extratrees"
  ),
  .verbose = FALSE
)

et_scenic_res_batch_1 <- scenic_grn_sc(
  object = sc_object,
  tf_ids = tfs,
  genes_to_take = genes_to_keep_scenic,
  scenic_params = params_scenic(
    gene_batch_size = 1L,
    learner_type = "extratrees"
  ),
  .verbose = FALSE
)

importances_et_batch_32 <- check_tf_importances(
  x = as.matrix(et_scenic_res_batch_32),
  tf_to_gene_map = tf_to_gene_map
)

importances_et_batch_16 <- check_tf_importances(
  x = as.matrix(et_scenic_res_batch_16),
  tf_to_gene_map = tf_to_gene_map
)

importances_et_batch_1 <- check_tf_importances(
  x = as.matrix(et_scenic_res_batch_1),
  tf_to_gene_map = tf_to_gene_map
)

expect_true(
  current = all(importances_et_batch_32),
  info = "scenic grn: rf (batch size 16) returns correct res"
)

expect_true(
  current = all(importances_et_batch_16),
  info = "scenic grn: rf (batch size 16) returns correct res"
)

expect_true(
  current = all(importances_et_batch_1),
  info = "scenic grn: rf (batch size 1) returns correct res"
)


#### boosted -------------------------------------------------------------------

grnboost2_scenic_res <- scenic_grn_sc(
  object = sc_object,
  tf_ids = tfs,
  genes_to_take = genes_to_keep_scenic,
  scenic_params = params_scenic(
    gene_batch_size = 1L,
    learner_type = "grnboost2"
  ),
  .verbose = FALSE
)

importances_grnboost <- check_tf_importances(
  x = as.matrix(grnboost2_scenic_res),
  tf_to_gene_map = tf_to_gene_map
)

expect_true(
  current = all(importances_grnboost),
  info = "scenic grn: grnboost returns correct res"
)

## nmf -------------------------------------------------------------------------

# For each NMF component, find which true cell type has the highest mean H
# activation. Returns a vector of length k mapping component index to cell type.
.nmf_component_to_celltype <- function(h, cell_grp_per_col) {
  apply(h, 1, function(activations) {
    means <- tapply(activations, cell_grp_per_col, mean)
    names(means)[which.max(means)]
  })
}

# For each NMF component, find which signal gene block (1:10, 11:20, 21:30)
# has the highest mean W loading. Returns a vector mapping component to block.
.nmf_component_to_gene_block <- function(w) {
  gene_blocks <- list(
    cell_type_1 = sprintf("gene_%03d", 1:10),
    cell_type_2 = sprintf("gene_%03d", 11:20),
    cell_type_3 = sprintf("gene_%03d", 21:30)
  )
  available <- rownames(w)
  apply(w, 2, function(loadings) {
    block_means <- sapply(gene_blocks, function(genes) {
      mean(loadings[intersect(genes, available)])
    })
    names(which.max(block_means))
  })
}

## nmf -------------------------------------------------------------------------

nmf_k <- 3L

# obs slice for the cells currently in play, in the same order as H columns
nmf_obs <- sc_object[[c("cell_id", "cell_grp")]]

### nmf_sc on SingleCells -----------------------------------------------------

#### parameter validation -----------------------------------------------------

expect_error(
  current = nmf_sc(
    object = sc_object,
    k = nmf_k,
    preprocessing = "garbage",
    .verbose = FALSE
  ),
  info = "nmf_sc: invalid preprocessing string errors"
)

bad_hals <- params_nmf_hals()
bad_hals$tol <- -1

expect_error(
  current = nmf_sc(
    object = sc_object,
    k = nmf_k,
    nmf_hals_params = bad_hals,
    .verbose = FALSE
  ),
  info = "nmf_sc: bad NMF HALS params errors"
)

#### default run --------------------------------------------------------------

nmf_res <- nmf_sc(
  object = sc_object,
  k = nmf_k,
  preprocessing = "none",
  use_second_layer = TRUE,
  .verbose = FALSE
)

n_cells_kept <- length(get_cells_to_keep(sc_object))
hvg_n <- length(get_hvg(sc_object))

expect_equal(
  current = dim(get_w(nmf_res)),
  target = c(hvg_n, nmf_k),
  info = "nmf_sc: W has shape (n_hvg, k)"
)

expect_equal(
  current = dim(get_h(nmf_res)),
  target = c(nmf_k, n_cells_kept),
  info = "nmf_sc: H has shape (k, n_cells_kept)"
)

expect_true(
  current = all(get_w(nmf_res) >= 0) & all(get_h(nmf_res) >= 0),
  info = "nmf_sc: W and H are non-negative"
)

expect_true(
  current = checkmate::testMatrix(
    get_w(nmf_res),
    mode = "numeric",
    row.names = "named",
    col.names = "named"
  ),
  info = "nmf_sc: W is named"
)

expect_true(
  current = checkmate::testMatrix(
    get_h(nmf_res),
    mode = "numeric",
    row.names = "named",
    col.names = "named"
  ),
  info = "nmf_sc: H is named"
)

expect_true(
  current = all(rownames(get_w(nmf_res)) %in% get_gene_names(sc_object)),
  info = "nmf_sc: W gene names match HVGs"
)

#### signal recovery ----------------------------------------------------------

h <- get_h(nmf_res)
w <- get_w(nmf_res)

cell_grp_per_col <- nmf_obs[match(colnames(h), cell_id), cell_grp]

comp_to_ct <- .nmf_component_to_celltype(h, cell_grp_per_col)
comp_to_block <- .nmf_component_to_gene_block(w)

expect_equal(
  current = sort(unique(comp_to_ct)),
  target = c("cell_type_1", "cell_type_2", "cell_type_3"),
  info = "nmf_sc: H components bijectively cover the three cell types"
)

expect_equal(
  current = sort(unique(comp_to_block)),
  target = c("cell_type_1", "cell_type_2", "cell_type_3"),
  info = "nmf_sc: W components bijectively cover the three gene blocks"
)

expect_equal(
  current = comp_to_ct,
  target = comp_to_block,
  info = "nmf_sc: per-component, H cell type matches W gene block"
)

#### get_data slots into obs --------------------------------------------------

nmf_obs_dt <- get_data(nmf_res)

expect_true(
  current = checkmate::testDataTable(nmf_obs_dt, nrows = n_cells_kept),
  info = "nmf_sc: get_data returns data.table of correct shape"
)

expect_true(
  current = isTRUE(attr(nmf_obs_dt, "is_obs")),
  info = "nmf_sc: get_data carries the is_obs attribute"
)

expect_true(
  current = all(sprintf("comp_%02d", 1:nmf_k) %in% names(nmf_obs_dt)),
  info = "nmf_sc: get_data has one column per component"
)

sc_object_with_nmf <- add_sc_new_obs(sc_object, nmf_obs_dt)

expect_true(
  current = all(
    sprintf("comp_%02d", 1:nmf_k) %in% names(sc_object_with_nmf[[]])
  ),
  info = "nmf_sc: components join cleanly into the obs table"
)

### stabilised_nmf_sc on SingleCells ------------------------------------------

n_runs <- 4L

stab_res <- stabilised_nmf_sc(
  object = sc_object,
  k = nmf_k,
  preprocessing = "none",
  use_second_layer = TRUE,
  n_runs = n_runs,
  .verbose = FALSE
)

expect_true(
  current = checkmate::testClass(stab_res, "StabilisedNmfResult"),
  info = "stabilised_nmf_sc: StabilisedNmfResult class returned"
)

expect_equal(
  current = dim(get_w(stab_res)),
  target = c(hvg_n, nmf_k * n_runs),
  info = "stabilised_nmf_sc: w_all has shape (n_hvg, k * n_runs)"
)

expect_true(
  current = is.list(get_h(stab_res)) & length(get_h(stab_res)) == n_runs,
  info = "stabilised_nmf_sc: h_per_run is a list of length n_runs"
)

expect_true(
  current = all(purrr::map_lgl(get_h(stab_res), function(h) {
    isTRUE(all.equal(dim(h), c(nmf_k, n_cells_kept)))
  })),
  info = "stabilised_nmf_sc: each H has shape (k, n_cells_kept)"
)

expect_true(
  current = stab_res$best_idx >= 1L & stab_res$best_idx <= n_runs,
  info = "stabilised_nmf_sc: best_idx is in range"
)

expect_equal(
  current = stab_res$best_idx,
  target = which.min(stab_res$losses),
  info = "stabilised_nmf_sc: best_idx matches the minimum loss run"
)

#### get_best_run round-trip --------------------------------------------------

best <- get_best_run(stab_res)

expect_true(
  current = checkmate::testClass(best, "NmfResult"),
  info = "get_best_run: returns an NmfResult"
)

expect_equal(
  current = dim(get_w(best)),
  target = c(hvg_n, nmf_k),
  info = "get_best_run: W has shape (n_hvg, k)"
)

expect_equal(
  current = dim(get_h(best)),
  target = c(nmf_k, n_cells_kept),
  info = "get_best_run: H has shape (k, n_cells_kept)"
)

# the best run's W slice in w_all should match get_w(best)
k_idx <- ((stab_res$best_idx - 1L) * nmf_k + 1L):(stab_res$best_idx * nmf_k)
expect_equivalent(
  current = unname(get_w(stab_res)[, k_idx]),
  target = unname(get_w(best)),
  info = "get_best_run: W matches the corresponding slice of w_all"
)

expect_equivalent(
  current = unname(get_h(stab_res)[[stab_res$best_idx]]),
  target = unname(get_h(best)),
  info = "get_best_run: H matches the corresponding entry in h_per_run"
)

#### best run also recovers the signal ----------------------------------------

best_h <- get_h(best)
best_w <- get_w(best)

best_cell_grp_per_col <- nmf_obs[match(colnames(best_h), cell_id), cell_grp]
best_comp_to_ct <- .nmf_component_to_celltype(best_h, best_cell_grp_per_col)
best_comp_to_block <- .nmf_component_to_gene_block(best_w)

expect_equal(
  current = sort(unique(best_comp_to_ct)),
  target = c("cell_type_1", "cell_type_2", "cell_type_3"),
  info = "stabilised_nmf_sc: best run H covers all cell types"
)

expect_equal(
  current = best_comp_to_ct,
  target = best_comp_to_block,
  info = "stabilised_nmf_sc: best run components consistent across W and H"
)

### subset of cells -----------------------------------------------------------

# NMF on a single cell type should still recover something - but the per-block
# gene loadings should now be dominated by that cell type's marker block

ct1_cells <- nmf_obs[cell_grp == "cell_type_1", cell_id]

expect_true(
  current = length(ct1_cells) > 100,
  info = "nmf_sc subset: sensible number of cell_type_1 cells"
)

nmf_res_subset <- nmf_sc(
  object = sc_object,
  k = 2L,
  cell_ids = ct1_cells,
  preprocessing = "none",
  .verbose = FALSE
)

expect_equal(
  current = dim(get_h(nmf_res_subset)),
  target = c(2L, length(ct1_cells)),
  info = "nmf_sc subset: H restricted to subset cells"
)

# the cell_type_1 gene block should rank top in at least one component
subset_w <- get_w(nmf_res_subset)
subset_block_assignment <- .nmf_component_to_gene_block(subset_w)

expect_true(
  current = "cell_type_1" %in% subset_block_assignment,
  info = "nmf_sc subset: at least one component aligns with cell_type_1 genes"
)

### consensus_nmf_sc on SingleCells -------------------------------------------

# Density filter off. resolve_n_neighbours is ceiling(0.3 * n_runs), so at a
# small n_runs a live filter drops components unpredictably on a 30-gene
# fixture, which errors out and makes the test flaky. The filter gets its own
# test below.
consensus_params <- params_nmf_consensus(density_threshold = 2)

consensus_res <- consensus_nmf_sc(
  object = sc_object,
  k = nmf_k,
  preprocessing = "none",
  use_second_layer = TRUE,
  nmf_consensus_params = consensus_params,
  n_runs = n_runs,
  .verbose = FALSE
)

expect_true(
  current = checkmate::testClass(consensus_res, "ConsensusNmfResult"),
  info = "consensus_nmf_sc: ConsensusNmfResult class returned"
)

expect_equal(
  current = dim(get_w(consensus_res)),
  target = c(hvg_n, nmf_k),
  info = "consensus_nmf_sc: W has shape (n_hvg, k)"
)

expect_equal(
  current = dim(get_h(consensus_res)),
  target = c(nmf_k, n_cells_kept),
  info = "consensus_nmf_sc: H has shape (k, n_cells_kept)"
)

expect_true(
  current = all(get_w(consensus_res) >= 0) && all(get_h(consensus_res) >= 0),
  info = "consensus_nmf_sc: both factors are non-negative"
)

expect_true(
  current = !is.null(rownames(get_w(consensus_res))) &&
    !is.null(colnames(get_h(consensus_res))),
  info = "consensus_nmf_sc: factors carry gene and cell names"
)

consensus_stability <- get_stability(consensus_res)

expect_true(
  current = consensus_stability$stability >= -1 &&
    consensus_stability$stability <= 1,
  info = "consensus_nmf_sc: stability is a silhouette in [-1, 1]"
)

expect_equal(
  current = nrow(consensus_stability$clusters),
  target = nmf_k * n_runs,
  info = "consensus_nmf_sc: one cluster row per pooled component"
)

expect_equal(
  current = length(consensus_stability$rel_run_errors),
  target = n_runs,
  info = "consensus_nmf_sc: one relative error per restart"
)

# Rust pools component j of restart r at k * r + j, which is the order the
# stabilised result names its w_all columns in. If that ever drifts, the
# diagnostics stop joining onto the restart factors.
expect_equal(
  current = consensus_stability$clusters$component_id,
  target = colnames(get_w(stab_res)),
  info = "consensus_nmf_sc: component ids line up with the stabilised w_all"
)

expect_equal(
  current = sum(consensus_stability$cluster_sizes$n),
  target = sum(consensus_stability$clusters$kept),
  info = "consensus_nmf_sc: cluster sizes account for every survivor"
)

expect_equal(
  current = sum(!is.na(consensus_stability$clusters$cluster)),
  target = sum(consensus_stability$clusters$kept),
  info = "consensus_nmf_sc: dropped components carry an NA cluster"
)

# the components should still recover the planted structure
consensus_celltypes <- .nmf_component_to_celltype(
  get_h(consensus_res),
  nmf_obs$cell_grp
)

expect_equal(
  current = length(unique(consensus_celltypes)),
  target = nmf_k,
  info = "consensus_nmf_sc: components map bijectively onto the cell types"
)

consensus_blocks <- .nmf_component_to_gene_block(get_w(consensus_res))

expect_equal(
  current = length(unique(consensus_blocks)),
  target = nmf_k,
  info = "consensus_nmf_sc: components map bijectively onto the gene blocks"
)

expect_true(
  current = all(consensus_celltypes == consensus_blocks),
  info = "consensus_nmf_sc: cell type and gene block assignments agree"
)

# obs round trip
consensus_obs <- get_data(consensus_res)

expect_true(
  current = data.table::is.data.table(consensus_obs) &&
    isTRUE(attr(consensus_obs, "is_obs")),
  info = "consensus_nmf_sc: get_data returns a flagged obs data.table"
)

expect_true(
  current = all(
    c(sprintf("comp_%02d", seq_len(nmf_k)), "cell_idx") %in%
      names(consensus_obs)
  ),
  info = "consensus_nmf_sc: obs table carries one column per component"
)

# same seed, same answer
consensus_repeat <- consensus_nmf_sc(
  object = sc_object,
  k = nmf_k,
  preprocessing = "none",
  use_second_layer = TRUE,
  nmf_consensus_params = consensus_params,
  n_runs = n_runs,
  .verbose = FALSE
)

expect_equal(
  current = get_w(consensus_repeat),
  target = get_w(consensus_res),
  info = "consensus_nmf_sc: the same seed reproduces the same W"
)

#### parameter validation -----------------------------------------------------

expect_error(
  current = consensus_nmf_sc(
    object = sc_object,
    k = 1L,
    n_runs = n_runs,
    .verbose = FALSE
  ),
  info = "consensus_nmf_sc: k below 2 is refused"
)

expect_error(
  current = consensus_nmf_sc(
    object = sc_object,
    k = nmf_k,
    n_runs = 1L,
    .verbose = FALSE
  ),
  info = "consensus_nmf_sc: fewer than 2 restarts is refused"
)

expect_error(
  current = consensus_nmf_sc(
    object = sc_object,
    k = nmf_k,
    n_runs = n_runs,
    preprocessing = "garbage",
    .verbose = FALSE
  ),
  info = "consensus_nmf_sc: invalid preprocessing string errors"
)

expect_error(
  current = consensus_nmf_sc(
    object = sc_object,
    k = nmf_k,
    n_runs = n_runs,
    nmf_consensus_params = params_nmf_consensus(density_threshold = 1e-9),
    .verbose = FALSE
  ),
  pattern = "density",
  info = "consensus_nmf_sc: too tight a density filter errors informatively"
)

### nmf_k_sweep_sc on SingleCells ----------------------------------------------

k_sweep <- nmf_k_sweep_sc(
  object = sc_object,
  k_range = 2:4,
  preprocessing = "none",
  use_second_layer = TRUE,
  nmf_consensus_params = consensus_params,
  n_runs = n_runs,
  .verbose = FALSE
)

expect_true(
  current = checkmate::testClass(k_sweep, "NmfKSweepResult") &&
    data.table::is.data.table(k_sweep),
  info = "nmf_k_sweep_sc: data.table-backed NmfKSweepResult returned"
)

expect_equal(
  current = k_sweep$k,
  target = 2:4,
  info = "nmf_k_sweep_sc: one row per k, in the order requested"
)

expect_true(
  current = all(k_sweep$best_error <= k_sweep$median_error),
  info = "nmf_k_sweep_sc: the best restart is never worse than the median"
)

expect_true(
  current = all(k_sweep$n_converged <= n_runs),
  info = "nmf_k_sweep_sc: converged counts cannot exceed the restart count"
)

expect_true(
  current = inherits(plot(k_sweep), "ggplot"),
  info = "nmf_k_sweep_sc: plot() gives a ggplot"
)

expect_error(
  current = nmf_k_sweep_sc(
    object = sc_object,
    k_range = 1:3,
    n_runs = n_runs,
    .verbose = FALSE
  ),
  info = "nmf_k_sweep_sc: a k range reaching below 2 is refused"
)

## ulm / mlm -------------------------------------------------------------------

lm_net <- data.frame(
  source = rep(
    c("markers_cell_type_1", "markers_cell_type_2", "markers_cell_type_3"),
    each = 10L
  ),
  target = sprintf("gene_%03d", 1:30),
  weight = 1
)

ulm_sc <- lm_activity_sc(
  object = sc_object,
  net = lm_net,
  lm_params = params_lm_activity(p_values = TRUE),
  .verbose = FALSE
)

expect_true(
  current = checkmate::testNames(
    names(ulm_sc),
    identical.to = c("es", "pvals", "fdr")
  ),
  info = "lm_activity_sc: es, pvals and fdr with p_values = TRUE"
)

expect_true(
  current = checkmate::testMatrix(
    ulm_sc$es,
    ncols = 3L,
    nrows = length(get_cells_to_keep(sc_object)),
    col.names = "named",
    row.names = "named"
  ),
  info = "lm_activity_sc: cells x sources"
)

expect_true(
  current = inherits(ulm_sc$es, "ScMatrixRes"),
  info = "lm_activity_sc: wrapped as ScMatrixRes"
)

# every marker set scores highest in its own cell type
ulm_cell_grp <- obs_table_red$cell_grp[match(
  rownames(ulm_sc$es),
  obs_table_red$cell_id
)]
for (ct in sprintf("cell_type_%i", 1:3)) {
  marker_col <- sprintf("markers_%s", ct)
  mean_by_grp <- tapply(ulm_sc$es[, marker_col], ulm_cell_grp, mean)
  expect_equal(
    current = names(which.max(mean_by_grp)),
    target = ct,
    info = sprintf("lm_activity_sc: %s scores highest in its cell type", ct)
  )
}

# the sc path on the store equals the bulk path on the same normalised counts
norm_counts <- as.matrix(
  sc_object[,, assay = "norm", return_format = "cell"]
)

for (method in c("ulm", "mlm")) {
  lm_params <- params_lm_activity(method = method, p_values = TRUE)
  sc_res <- lm_activity_sc(
    object = sc_object,
    net = lm_net,
    lm_params = lm_params,
    .verbose = FALSE
  )
  bulk_res <- calc_lm_activity(
    mat = t(norm_counts),
    net = lm_net,
    lm_params = lm_params
  )
  expect_equal(
    current = unclass(sc_res$es)[rownames(bulk_res$es), ],
    target = bulk_res$es,
    tolerance = 1e-4,
    check.attributes = FALSE,
    info = sprintf("lm_activity_sc (%s): matches the bulk path", method)
  )
  expect_equal(
    current = unclass(sc_res$pvals)[rownames(bulk_res$es), ],
    target = bulk_res$pvals,
    tolerance = 1e-4,
    check.attributes = FALSE,
    info = sprintf("lm_activity_sc (%s): p-values match the bulk path", method)
  )
}

expect_true(
  current = inherits(
    lm_activity_sc(object = sc_object, net = lm_net, .verbose = FALSE),
    "ScMatrixRes"
  ),
  info = "lm_activity_sc: a single ScMatrixRes without p-values"
)

expect_warning(
  current = lm_activity_sc(
    object = sc_object,
    net = lm_net,
    lm_params = params_lm_activity(tmin = 50L),
    .verbose = FALSE
  ),
  pattern = "tmin",
  info = "lm_activity_sc: warns if no source survives tmin"
)

## get_data --------------------------------------------------------------------

lm_res <- lm_activity_sc(object = sc_object, net = lm_net, .verbose = FALSE)
lm_first <- colnames(lm_res)[1]

expect_equal(
  current = get_data(lm_res, columns = lm_first),
  target = get_data(lm_res)[, c(lm_first, "cell_idx"), with = FALSE],
  check.attributes = FALSE,
  info = "get_data on a ScMatrixRes keeps the cell index with one column"
)

# clean up ---------------------------------------------------------------------

sc_test_cleanup(test_temp_dir)
