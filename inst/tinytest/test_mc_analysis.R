# meta cell processing and analysis --------------------------------------------

source("helper_sc.R", local = TRUE)

library(magrittr)

set.seed(123L)

test_temp_dir <- sc_test_dir("mc_processing")

## testing parameters ----------------------------------------------------------

# thresholds
min_lib_size <- 300L
min_genes_exp <- 45L
min_cells_exp <- 500L
# meta cells
target_n_metacells <- 200L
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

## underlying single cell object -----------------------------------------------

sc_object <- sc_test_prepped(
  sc_test_object(test_temp_dir, single_cell_test_data),
  single_cell_test_data
)

## generate hdWGCNA meta cells -------------------------------------------------

mc_object <- generate_bt_meta_cells_sc(
  sc_object,
  sc_meta_cell_params = params_sc_bt_metacells(
    target_no_metacells = target_n_metacells
  ),
  .verbose = FALSE
)

# dominant original cell type per meta cell - used by AUCell assertions
original_cell_type <- unlist(sc_object[["cell_grp"]])
mc_dominant_type <- purrr::map_chr(
  mc_object[[]]$original_cell_idx,
  function(idx) {
    types <- original_cell_type[idx]
    names(which.max(table(types)))
  }
)

# tests ------------------------------------------------------------------------

## hvg -------------------------------------------------------------------------

expect_warning(
  current = calculate_pca_sc(mc_object, no_pcs = no_pcs, .verbose = FALSE),
  info = "mc - warning when no HVGs identified yet"
)

### vst ------------------------------------------------------------------------

mc_object <- find_hvg_sc(
  object = mc_object,
  hvg_no = hvg_to_keep,
  .verbose = FALSE
)

mc_hvg <- get_hvg(mc_object)

expect_true(
  current = checkmate::qtest(mc_hvg, sprintf("I%i", hvg_to_keep)),
  info = "mc hvg - correct length of indices returned"
)

# var table is updated with hvg metrics
mc_var <- get_sc_var(mc_object)

expect_true(
  current = all(c("mean", "var", "var_std") %in% names(mc_var)),
  info = "mc hvg - var table populated with hvg metrics"
)

# the signal genes (1-30) should dominate the HVGs - it's the same signal
# carried into the meta cells
expect_true(
  current = length(intersect(mc_hvg + 1L, 1:30)) >=
    length(intersect(mc_hvg + 1L, 31:100)),
  info = "mc hvg - bulk of signal genes recovered as HVGs"
)

### dispersion -----------------------------------------------------------------

mc_object <- find_hvg_sc(
  object = mc_object,
  hvg_no = hvg_to_keep,
  hvg_params = params_sc_hvg(method = "dispersion"),
  .verbose = FALSE
)

mc_var_disp <- get_sc_var(mc_object)

expect_true(
  current = all(
    c("mean", "dispersion", "dispersion_scaled", "bin") %in% names(mc_var_disp)
  ),
  info = "mc hvg dispersion - var table populated with dispersion metrics"
)

mc_hvg_disp <- get_hvg(mc_object)

expect_true(
  current = checkmate::qtest(mc_hvg_disp, sprintf("I%i", hvg_to_keep)),
  info = "mc hvg dispersion - correct number of HVGs"
)

expect_true(
  current = length(intersect(mc_hvg_disp + 1L, 1:30)) >=
    length(intersect(mc_hvg_disp + 1L, 31:100)),
  info = "mc hvg dispersion - signal genes dominate the HVGs"
)

### meanvarbin -----------------------------------------------------------------

mc_object <- find_hvg_sc(
  object = mc_object,
  hvg_no = hvg_to_keep,
  hvg_params = params_sc_hvg(method = "meanvarbin"),
  .verbose = FALSE
)

mc_var_mvb <- get_sc_var(mc_object)

expect_true(
  current = all(
    c("mean", "dispersion", "dispersion_scaled", "bin") %in% names(mc_var_mvb)
  ),
  info = "mc hvg meanvarbin - var table populated with metrics"
)

mc_hvg_mvb <- get_hvg(mc_object)

expect_true(
  current = checkmate::qtest(mc_hvg_mvb, sprintf("I%i", hvg_to_keep)),
  info = "mc hvg meanvarbin - correct number of HVGs"
)

expect_true(
  current = length(intersect(mc_hvg_mvb + 1L, 1:30)) >=
    length(intersect(mc_hvg_mvb + 1L, 31:100)),
  info = "mc hvg meanvarbin - signal genes dominate the HVGs"
)

### scran ----------------------------------------------------------------------

mc_object <- find_hvg_sc(
  object = mc_object,
  hvg_no = hvg_to_keep,
  hvg_params = params_sc_hvg(method = "scran"),
  .verbose = FALSE
)

mc_var_scran <- get_sc_var(mc_object)

expect_true(
  current = all(
    c("scran_mean", "scran_var", "scran_fitted", "scran_residual") %in%
      names(mc_var_scran)
  ),
  info = "mc hvg scran - var table populated with the prefixed scran columns"
)

mc_log2_norm <- as.matrix(mc_object[NULL, NULL, assay = "norm"]) / log(2)

expect_equivalent(
  current = mc_var_scran$scran_mean,
  target = colMeans(mc_log2_norm),
  tolerance = 1e-5,
  info = "mc hvg scran - log2 mean matches R"
)

expect_equivalent(
  current = mc_var_scran$scran_var,
  target = matrixStats::colVars(mc_log2_norm),
  tolerance = 1e-5,
  info = "mc hvg scran - log2 variance matches R"
)

mc_hvg_scran <- get_hvg(mc_object)

expect_true(
  current = setequal(
    mc_hvg_scran + 1L,
    order(mc_var_scran$scran_residual, decreasing = TRUE)[1:hvg_to_keep]
  ),
  info = "mc hvg scran - HVGs are the top residuals"
)

if (requireNamespace("scrapper", quietly = TRUE)) {
  mc_scrapper <- scrapper::fitVarianceTrend(
    means = colMeans(mc_log2_norm),
    variances = matrixStats::colVars(mc_log2_norm),
    use.min.width = FALSE
  )

  expect_equivalent(
    current = mc_var_scran$scran_residual,
    target = mc_scrapper$residuals,
    tolerance = 1e-4,
    info = "mc hvg scran - residuals match scrapper::fitVarianceTrend"
  )
}

### get_hvg_data_sc ------------------------------------------------------------

# reset to vst for downstream tests
mc_object <- find_hvg_sc(
  object = mc_object,
  hvg_no = hvg_to_keep,
  .verbose = FALSE
)

mc_current_hvg <- get_hvg(mc_object)
mc_current_var <- get_sc_var(mc_object)

#### all meta cells ------------------------------------------------------------

mc_hvg_dt_full <- get_hvg_data_sc(
  object = mc_object,
  hvg_no = hvg_to_keep,
  .verbose = FALSE
)

expect_true(
  current = checkmate::testDataTable(mc_hvg_dt_full),
  info = "mc get_hvg_data_sc - returns a data.table"
)

expect_true(
  current = all(
    c(
      "gene_idx",
      "gene_id",
      "mean",
      "var",
      "var_std",
      "is_hvg",
      "hvg_rank"
    ) %in%
      names(mc_hvg_dt_full)
  ),
  info = "mc get_hvg_data_sc - expected columns present"
)

expect_true(
  current = sum(mc_hvg_dt_full$is_hvg) == hvg_to_keep,
  info = "mc get_hvg_data_sc - correct number of HVGs flagged"
)

expect_true(
  current = all(!is.na(mc_hvg_dt_full[is_hvg == TRUE, hvg_rank])) &
    all(is.na(mc_hvg_dt_full[is_hvg == FALSE, hvg_rank])),
  info = "mc get_hvg_data_sc - hvg_rank NA exactly when is_hvg is FALSE"
)

# cell_ids = NULL should mirror the state-mutating version on all meta cells
expect_true(
  current = length(intersect(
    mc_hvg_dt_full[is_hvg == TRUE, gene_idx],
    mc_current_hvg + 1L
  )) ==
    hvg_to_keep,
  info = "mc get_hvg_data_sc - NULL cell_ids matches find_hvg_sc"
)

#### biological subset ---------------------------------------------------------

ct1_mc_ids <- mc_object[[]]$meta_cell_id[mc_dominant_type == "cell_type_1"]

expect_true(
  current = length(ct1_mc_ids) > 10,
  info = "mc get_hvg_data_sc - sensible number of cell_type_1 meta cells"
)

mc_hvg_dt_subset <- get_hvg_data_sc(
  object = mc_object,
  cell_ids = ct1_mc_ids,
  hvg_no = hvg_to_keep,
  .verbose = FALSE
)

expect_true(
  current = sum(mc_hvg_dt_subset$is_hvg) == hvg_to_keep,
  info = "mc get_hvg_data_sc - subset returns correct number of HVGs"
)

expect_false(
  current = isTRUE(all.equal(mc_hvg_dt_subset$mean, mc_hvg_dt_full$mean)),
  info = "mc get_hvg_data_sc - subset stats differ from full stats"
)

#### state preservation --------------------------------------------------------

expect_equal(
  current = get_hvg(mc_object),
  target = mc_current_hvg,
  info = "mc get_hvg_data_sc - object HVGs unchanged after call"
)

expect_equivalent(
  current = get_sc_var(mc_object)$var_std,
  target = mc_current_var$var_std,
  info = "mc get_hvg_data_sc - object var table unchanged after call"
)

## pca -------------------------------------------------------------------------

mc_object <- calculate_pca_sc(
  object = mc_object,
  no_pcs = no_pcs,
  pca_params = params_sc_pca(svd_solver = "exact"),
  .verbose = FALSE
)

pca_factors <- get_pca_factors(mc_object)
pca_loadings <- get_pca_loadings(mc_object)
pca_singular <- get_pca_singular_val(mc_object)

expect_true(
  current = checkmate::testMatrix(
    pca_factors,
    mode = "numeric",
    nrows = target_n_metacells,
    ncols = no_pcs,
    row.names = "named",
    col.names = "named"
  ),
  info = "mc pca - factors correct shape and naming"
)

expect_true(
  current = checkmate::testMatrix(
    pca_loadings,
    mode = "numeric",
    nrows = hvg_to_keep,
    ncols = no_pcs,
    row.names = "named",
    col.names = "named"
  ),
  info = "mc pca - loadings correct shape and naming"
)

expect_true(
  current = checkmate::qtest(pca_singular, sprintf("N%i", no_pcs)),
  info = "mc pca - singular values correct length"
)

# randomised SVD path
mc_object <- calculate_pca_sc(
  object = mc_object,
  no_pcs = no_pcs,
  pca_params = params_sc_pca(),
  .verbose = FALSE
)

expect_true(
  current = checkmate::testMatrix(
    get_pca_factors(mc_object),
    mode = "numeric",
    nrows = target_n_metacells,
    ncols = no_pcs
  ),
  info = "mc pca - randomised SVD path returns correct shape"
)

pca_factors_randomised <- get_pca_factors(mc_object)

expect_true(
  current = all(abs(diag(cor(pca_factors, pca_factors_randomised))) >= 0.99),
  info = "randomised svd and svd return similar values"
)

## knn / snn -------------------------------------------------------------------

knn_k <- 5L

mc_object <- find_neighbours_sc(
  mc_object,
  neighbours_params = params_sc_neighbours(knn = list(k = knn_k)),
  .verbose = FALSE
)

expect_equal(
  current = dim(get_knn_mat(mc_object)),
  target = c(target_n_metacells, knn_k),
  info = "mc knn - correct shape of kNN matrix"
)

expect_equal(
  current = dim(get_knn_dist(mc_object)),
  target = c(target_n_metacells, knn_k),
  info = "mc knn - correct shape of kNN distance matrix"
)

expect_true(
  current = inherits(get_connectivities(mc_object), "SingleCellConnectivity"),
  info = "mc snn - SingleCellConnectivity returned"
)

expect_equal(
  current = get_connectivities(mc_object)$n,
  target = target_n_metacells,
  info = "mc snn - graph vertex count matches meta cell count"
)

## aucell ----------------------------------------------------------------------

auc_gene_sets <- list(
  markers_cell_type_1 = sprintf("gene_%03d", 1:10),
  markers_cell_type_2 = sprintf("gene_%03d", 11:20),
  markers_cell_type_3 = sprintf("gene_%03d", 21:30)
)

bad_list <- list(markers = sample(letters, 10))

expect_error(
  current = suppressWarnings(aucell_sc(
    object = mc_object,
    gs_list = bad_list,
    .verbose = FALSE
  )),
  info = "mc aucell - error when no gene set entries match"
)

auc_methods <- c("wilcox", "recovery", "ap")

auc_res <- purrr::map(auc_methods, \(m) {
  aucell_sc(
    object = mc_object,
    gs_list = auc_gene_sets,
    aucell_params = params_sc_aucell(auc_type = m),
    .verbose = FALSE
  )
})
names(auc_res) <- auc_methods

# meta cells dominated by a given cell type should score higher on the
# matching marker set
mc_ids <- mc_object[[]]$meta_cell_id

for (m in auc_methods) {
  expect_true(
    current = checkmate::testMatrix(
      auc_res[[m]],
      mode = "numeric",
      nrows = target_n_metacells,
      ncols = length(auc_gene_sets),
      row.names = "named",
      col.names = "named"
    ),
    info = sprintf("mc aucell %s - correct matrix shape and naming", m)
  )

  for (ct in c("cell_type_1", "cell_type_2", "cell_type_3")) {
    mc_in <- mc_ids[mc_dominant_type == ct]
    mc_out <- mc_ids[mc_dominant_type != ct]
    marker_col <- sprintf("markers_%s", ct)

    expect_true(
      current = mean(auc_res[[m]][mc_in, marker_col]) >
        mean(auc_res[[m]][mc_out, marker_col]),
      info = sprintf(
        "mc aucell %s - %s markers higher in matching meta cells",
        m,
        ct
      )
    )
  }
}

auc_res_std <- aucell_sc(
  object = mc_object,
  gs_list = auc_gene_sets,
  aucell_params = params_sc_aucell(auc_type = "ap", standardise = TRUE),
  .verbose = FALSE
)

expect_true(
  current = all(abs(colMeans(auc_res_std)) < 1e-3) &&
    all(abs(apply(auc_res_std, 2, sd) - 1) < 1e-2),
  info = "mc aucell standardise - the gene set columns are z-scored"
)

mc_signed_sets <- list(
  signed = list(
    pos = auc_gene_sets$markers_cell_type_1,
    neg = auc_gene_sets$markers_cell_type_2
  )
)
mc_auc_plain <- aucell_sc(
  object = mc_object,
  gs_list = auc_gene_sets,
  .verbose = FALSE
)

expect_equal(
  current = unname(
    aucell_sc(mc_object, mc_signed_sets, .verbose = FALSE)[, 1]
  ),
  target = unname(pmax(mc_auc_plain[, 1] - mc_auc_plain[, 2], 0)),
  tolerance = 1e-6,
  info = "mc aucell signed - the clamped difference of the two halves"
)

## ucell -----------------------------------------------------------------------

mc_ucell_params <- params_sc_ucell(max_rank = 30L)
mc_ucell_plain <- ucell_sc(
  object = mc_object,
  gs_list = auc_gene_sets,
  ucell_params = mc_ucell_params,
  .verbose = FALSE
)

expect_equal(
  current = dimnames(mc_ucell_plain),
  target = dimnames(mc_auc_plain),
  info = "mc ucell - correct matrix shape and naming"
)

mc_raw <- as.matrix(mc_object[,, assay = "raw"])
mc_ucell_ref <- apply(mc_raw, 1, \(x) {
  ranks <- rep(30, length(x))
  detected <- x > 0
  ranks[detected] <- pmin(rank(-x[detected]), 30)
  u <- sum(ranks[match(auc_gene_sets[[1]], colnames(mc_raw))]) - 55
  1 - u / (10 * 30 - 55)
})

expect_equal(
  current = unname(mc_ucell_plain[, 1]),
  target = unname(mc_ucell_ref),
  tolerance = 1e-6,
  info = "mc ucell - matches the definition"
)

expect_equal(
  current = unname(ucell_sc(
    mc_object,
    mc_signed_sets,
    mc_ucell_params,
    .verbose = FALSE
  )[, 1]),
  target = unname(pmax(mc_ucell_plain[, 1] - mc_ucell_plain[, 2], 0)),
  tolerance = 1e-6,
  info = "mc ucell - signed gene sets give the delta score"
)

expect_equal(
  current = dim(smooth_scores_sc(mc_object, mc_ucell_plain, k = 3L)),
  target = dim(mc_ucell_plain),
  info = "smoothing works on meta cells"
)

## vision ----------------------------------------------------------------------

set.seed(42L)

mc_genes <- S7::prop(mc_object, "var_table")$gene_id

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
    pos = sample(mc_genes[30:80], 11),
    neg = sample(mc_genes[30:80], 9)
  ),
  gs_5 = list(
    pos = sample(mc_genes[30:80], 6),
    neg = sample(mc_genes[30:80], 14)
  ),
  gs_6 = list(
    pos = sample(mc_genes[30:80], 2),
    neg = sample(mc_genes[30:80], 8)
  )
)

vision_gs <- lapply(vision_gs, function(gs) {
  lapply(gs, intersect, mc_genes)
})

expect_error(
  current = suppressWarnings(vision_sc(
    object = mc_object,
    gs_list = list(markers = list(pos = sample(letters, 10))),
    .verbose = FALSE
  )),
  info = "mc vision - error when no gene set entries match"
)

expect_error(
  current = vision_sc(
    object = mc_object,
    gs_list = list(markers = sprintf("gene_%03d", 1:10)),
    .verbose = FALSE
  ),
  info = "mc vision - error when the gene sets are not nested lists"
)

vision_res <- vision_sc(
  object = mc_object,
  gs_list = vision_gs,
  .verbose = FALSE
)

expect_true(
  current = checkmate::testMatrix(
    vision_res,
    mode = "numeric",
    nrows = target_n_metacells,
    ncols = length(vision_gs),
    row.names = "named",
    col.names = "named"
  ),
  info = "mc vision - correct matrix shape and naming"
)

expect_true(
  current = sign(mean(vision_res[, "gs_1"])) == -1,
  info = "mc vision - delta gene set v1 has negative avg scores"
)

expect_true(
  current = sign(mean(vision_res[, "gs_2"])) == -1,
  info = "mc vision - delta gene set v2 has negative avg scores"
)

expect_true(
  current = sign(mean(vision_res[, "gs_3"])) == 1,
  info = "mc vision - gene set without delta has positive signs"
)

# gs_3 is the cell type 3 marker set without a negative side
mc_in <- mc_ids[mc_dominant_type == "cell_type_3"]
mc_out <- mc_ids[mc_dominant_type != "cell_type_3"]

expect_true(
  current = mean(vision_res[mc_in, "gs_3"]) > mean(vision_res[mc_out, "gs_3"]),
  info = "mc vision - cell type 3 markers higher in matching meta cells"
)

### vision with auto-correlation -----------------------------------------------

vision_res_auto <- vision_w_autocor_sc(
  object = mc_object,
  gs_list = vision_gs,
  embd_to_use = "pca",
  vision_params = params_sc_vision(n_perm = 100L),
  .verbose = FALSE
)

expect_equivalent(
  current = vision_res_auto$vision_matrix,
  target = vision_res,
  info = "mc vision w autocor - matrix matches the standalone call"
)

expect_true(
  current = checkmate::testDataTable(
    vision_res_auto$auto_cor_dt,
    nrows = length(vision_gs)
  ),
  info = "mc vision w autocor - autocor data.table is correct"
)

# meta cells are aggregates of neighbouring cells, so everything looks smoother
# on their kNN graph than on the single cell one and the permutation null sits
# far higher. The ordering survives that, the p-value cut-off of the single cell
# test does not
expect_true(
  current = max(vision_res_auto$auto_cor_dt$auto_cor[1:3]) >
    max(vision_res_auto$auto_cor_dt$auto_cor[4:6]),
  info = "mc vision w autocor - structured sets outscore the random ones"
)

expect_true(
  current = vision_res_auto$auto_cor_dt$p_val[1] < 0.05,
  info = "mc vision w autocor - the delta marker set is significant"
)

vision_res_auto_v2 <- vision_w_autocor_sc(
  object = mc_object,
  gs_list = vision_gs[1:4],
  embd_to_use = "pca",
  no_embd_to_use = 5L,
  use_knn = FALSE,
  vision_params = params_sc_vision(n_perm = 100L),
  .verbose = FALSE
)

expect_true(
  current = checkmate::testMatrix(
    vision_res_auto_v2$vision_matrix,
    mode = "numeric",
    nrows = target_n_metacells,
    ncols = 4, # reduced
    row.names = "named",
    col.names = "named"
  ),
  info = "mc vision w autocor - 4 gene sets and a rebuilt kNN still work"
)

## hotspot ---------------------------------------------------------------------

expect_equal(
  current = get_gene_names(mc_object),
  target = mc_object@var_table[["gene_id"]],
  info = "mc get_gene_names - reads the var table"
)

hotspot_genes <- get_gene_names(mc_object)[1:20]

hotspot_res <- hotspot_gene_cor_sc(
  object = mc_object,
  genes_to_take = hotspot_genes,
  .verbose = FALSE
)

expect_true(
  current = checkmate::testClass(hotspot_res, "Hotspot"),
  info = "mc hotspot gene cor - correct class"
)

expect_equal(
  current = rownames(hotspot_res$z),
  target = hotspot_genes,
  info = "mc hotspot gene cor - z matrix labelled with the requested genes"
)

expect_equal(
  current = dim(hotspot_res$cor),
  target = c(20L, 20L),
  info = "mc hotspot gene cor - correct shape"
)

# an unknown gene must not shift the labels off the values
expect_warning(
  current = hotspot_gene_cor_sc(
    object = mc_object,
    genes_to_take = c("not_a_gene", hotspot_genes),
    .verbose = FALSE
  ),
  pattern = "could not be matched",
  info = "mc hotspot gene cor - warns on an unknown gene"
)

hotspot_res_unknown <- suppressWarnings(hotspot_gene_cor_sc(
  object = mc_object,
  genes_to_take = c("not_a_gene", hotspot_genes),
  .verbose = FALSE
))

expect_equal(
  current = hotspot_res_unknown$z,
  target = hotspot_res$z,
  info = "mc hotspot gene cor - unknown gene dropped, labels stay on the values"
)

## scenic ----------------------------------------------------------------------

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

check_tf_importances <- function(x, tf_to_gene_map) {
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

### gene filter ----------------------------------------------------------------

genes_to_keep_scenic <- scenic_gene_filter_sc(
  object = mc_object,
  scenic_params = params_scenic(min_counts = 500L),
  .verbose = FALSE
)

expect_true(
  current = checkmate::qtest(genes_to_keep_scenic, "S+"),
  info = "mc scenic - gene filter returns character vector"
)

expect_true(
  current = length(intersect(tfs, genes_to_keep_scenic)) >= 6,
  info = "mc scenic - sensible number of TFs survive gene filter"
)

### tf <> gene importances -----------------------------------------------------

#### random forest -------------------------------------------------------------

rf_scenic_res <- scenic_grn_sc(
  object = mc_object,
  tf_ids = tfs,
  genes_to_take = genes_to_keep_scenic,
  scenic_params = params_scenic(gene_batch_size = 32L),
  .verbose = FALSE
)

expect_true(
  current = checkmate::testClass(rf_scenic_res, "ScenicGrn"),
  info = "mc scenic rf - correct class returned"
)

expect_true(
  current = checkmate::testMatrix(
    as.matrix(rf_scenic_res),
    mode = "numeric",
    row.names = "named",
    col.names = "named"
  ),
  info = "mc scenic rf - as.matrix() returns correctly named numeric matrix"
)

importances_rf <- check_tf_importances(
  x = as.matrix(rf_scenic_res),
  tf_to_gene_map = tf_to_gene_map
)

expect_true(
  current = all(importances_rf),
  info = "mc scenic rf - expected TF -> gene importances recovered"
)

#### extra trees ---------------------------------------------------------------

et_scenic_res <- scenic_grn_sc(
  object = mc_object,
  tf_ids = tfs,
  genes_to_take = genes_to_keep_scenic,
  scenic_params = params_scenic(
    gene_batch_size = 32L,
    learner_type = "extratrees"
  ),
  .verbose = FALSE
)

importances_et <- check_tf_importances(
  x = as.matrix(et_scenic_res),
  tf_to_gene_map = tf_to_gene_map
)

expect_true(
  current = all(importances_et),
  info = "mc scenic extratrees - expected TF -> gene importances recovered"
)

#### grnboost2 -----------------------------------------------------------------

grnboost_scenic_res <- scenic_grn_sc(
  object = mc_object,
  tf_ids = tfs,
  genes_to_take = genes_to_keep_scenic,
  scenic_params = params_scenic(
    gene_batch_size = 32L,
    learner_type = "grnboost2"
  ),
  .verbose = FALSE
)

importances_grnboost <- check_tf_importances(
  x = as.matrix(grnboost_scenic_res),
  tf_to_gene_map = tf_to_gene_map
)

expect_true(
  current = all(importances_grnboost),
  info = "mc scenic grnboost2 - expected TF -> gene importances recovered"
)

## nmf -------------------------------------------------------------------------

### helpers --------------------------------------------------------------------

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

### tests ----------------------------------------------------------------------

mc_nmf_k <- 3L

### nmf_sc on MetaCells --------------------------------------------------------

mc_nmf_res <- nmf_sc(
  object = mc_object,
  k = mc_nmf_k,
  preprocessing = "none",
  use_second_layer = TRUE,
  .verbose = FALSE
)

expect_true(
  current = checkmate::testClass(mc_nmf_res, "NmfResult"),
  info = "mc nmf_sc: NmfResult class returned"
)

mc_hvg_n <- length(get_hvg(mc_object))

expect_equal(
  current = dim(get_w(mc_nmf_res)),
  target = c(mc_hvg_n, mc_nmf_k),
  info = "mc nmf_sc: W has shape (n_hvg, k)"
)

expect_equal(
  current = dim(get_h(mc_nmf_res)),
  target = c(mc_nmf_k, target_n_metacells),
  info = "mc nmf_sc: H has shape (k, n_metacells)"
)

expect_true(
  current = all(get_w(mc_nmf_res) >= 0) & all(get_h(mc_nmf_res) >= 0),
  info = "mc nmf_sc: W and H are non-negative"
)

#### signal recovery via dominant cell type -----------------------------------

mc_h <- get_h(mc_nmf_res)
mc_w <- get_w(mc_nmf_res)

mc_grp_per_col <- mc_dominant_type[match(colnames(mc_h), mc_ids)]

mc_comp_to_ct <- .nmf_component_to_celltype(mc_h, mc_grp_per_col)
mc_comp_to_block <- .nmf_component_to_gene_block(mc_w)

expect_equal(
  current = sort(unique(mc_comp_to_ct)),
  target = c("cell_type_1", "cell_type_2", "cell_type_3"),
  info = "mc nmf_sc: H components bijectively cover the three cell types"
)

expect_equal(
  current = sort(unique(mc_comp_to_block)),
  target = c("cell_type_1", "cell_type_2", "cell_type_3"),
  info = "mc nmf_sc: W components bijectively cover the three gene blocks"
)

expect_equal(
  current = mc_comp_to_ct,
  target = mc_comp_to_block,
  info = "mc nmf_sc: per-component, H cell type matches W gene block"
)

#### get_data slots into obs ---------------------------------------------------

mc_nmf_obs_dt <- get_data(mc_nmf_res)

expect_true(
  current = checkmate::testDataTable(mc_nmf_obs_dt, nrows = target_n_metacells),
  info = "mc nmf_sc: get_data returns data.table of correct shape"
)

expect_true(
  current = isTRUE(attr(mc_nmf_obs_dt, "is_obs")),
  info = "mc nmf_sc: get_data carries the is_obs attribute"
)

expect_true(
  current = all(sprintf("comp_%02d", 1:mc_nmf_k) %in% names(mc_nmf_obs_dt)),
  info = "mc nmf_sc: get_data has one column per component"
)

### stabilised_nmf_sc on MetaCells ---------------------------------------------

mc_n_runs <- 4L

mc_stab_res <- stabilised_nmf_sc(
  object = mc_object,
  k = mc_nmf_k,
  preprocessing = "none",
  use_second_layer = TRUE,
  n_runs = mc_n_runs,
  .verbose = FALSE
)

expect_true(
  current = checkmate::testClass(mc_stab_res, "StabilisedNmfResult"),
  info = "mc stabilised_nmf_sc: StabilisedNmfResult class returned"
)

expect_equal(
  current = dim(get_w(mc_stab_res)),
  target = c(mc_hvg_n, mc_nmf_k * mc_n_runs),
  info = "mc stabilised_nmf_sc: w_all has shape (n_hvg, k * n_runs)"
)

expect_true(
  current = is.list(get_h(mc_stab_res)) &
    length(get_h(mc_stab_res)) == mc_n_runs,
  info = "mc stabilised_nmf_sc: h_per_run is a list of length n_runs"
)

expect_equal(
  current = mc_stab_res$best_idx,
  target = which.min(mc_stab_res$losses),
  info = "mc stabilised_nmf_sc: best_idx matches minimum loss run"
)

#### get_best_run round-trip ---------------------------------------------------

mc_best <- get_best_run(mc_stab_res)

expect_true(
  current = checkmate::testClass(mc_best, "NmfResult"),
  info = "mc get_best_run: returns an NmfResult"
)

mc_k_idx <- ((mc_stab_res$best_idx - 1L) *
  mc_nmf_k +
  1L):(mc_stab_res$best_idx *
  mc_nmf_k)

expect_equivalent(
  current = unname(get_w(mc_stab_res)[, mc_k_idx]),
  target = unname(get_w(mc_best)),
  info = "mc get_best_run: W matches the corresponding slice of w_all"
)

expect_equivalent(
  current = unname(get_h(mc_stab_res)[[mc_stab_res$best_idx]]),
  target = unname(get_h(mc_best)),
  info = "mc get_best_run: H matches the corresponding entry in h_per_run"
)

mc_best_w <- get_w(mc_best)
mc_best_h <- get_h(mc_best)

mc_best_grp_per_col <- mc_dominant_type[match(colnames(mc_best_h), mc_ids)]
mc_best_comp_to_ct <- .nmf_component_to_celltype(mc_best_h, mc_best_grp_per_col)
mc_best_comp_to_block <- .nmf_component_to_gene_block(mc_best_w)

expect_equal(
  current = sort(unique(mc_best_comp_to_ct)),
  target = c("cell_type_1", "cell_type_2", "cell_type_3"),
  info = "mc stabilised_nmf_sc: best run H covers all cell types"
)

expect_equal(
  current = mc_best_comp_to_ct,
  target = mc_best_comp_to_block,
  info = "mc stabilised_nmf_sc: best run components consistent across W and H"
)

### consensus_nmf_sc on MetaCells ----------------------------------------------

# Density filter off, same reasoning as the SingleCells block: at a small
# n_runs the filter is jumpy enough on this fixture to drop below k survivors,
# which is a hard error. It gets a deliberate test of its own below.
mc_consensus_params <- params_nmf_consensus(density_threshold = 2)

mc_consensus_res <- consensus_nmf_sc(
  object = mc_object,
  k = mc_nmf_k,
  preprocessing = "none",
  use_second_layer = TRUE,
  nmf_consensus_params = mc_consensus_params,
  n_runs = mc_n_runs,
  .verbose = FALSE
)

expect_true(
  current = checkmate::testClass(mc_consensus_res, "ConsensusNmfResult"),
  info = "mc consensus_nmf_sc: ConsensusNmfResult class returned"
)

expect_equal(
  current = dim(get_w(mc_consensus_res)),
  target = c(mc_hvg_n, mc_nmf_k),
  info = "mc consensus_nmf_sc: W has shape (n_hvg, k)"
)

expect_equal(
  current = dim(get_h(mc_consensus_res)),
  target = c(mc_nmf_k, target_n_metacells),
  info = "mc consensus_nmf_sc: H has shape (k, n_metacells)"
)

expect_true(
  current = all(get_w(mc_consensus_res) >= 0) &
    all(get_h(mc_consensus_res) >= 0),
  info = "mc consensus_nmf_sc: W and H are non-negative"
)

mc_consensus_stability <- get_stability(mc_consensus_res)

expect_true(
  current = mc_consensus_stability$stability >= -1 &
    mc_consensus_stability$stability <= 1,
  info = "mc consensus_nmf_sc: stability is a silhouette in [-1, 1]"
)

expect_equal(
  current = nrow(mc_consensus_stability$clusters),
  target = mc_nmf_k * mc_n_runs,
  info = "mc consensus_nmf_sc: one cluster row per pooled component"
)

expect_equal(
  current = mc_consensus_stability$clusters$component_id,
  target = colnames(get_w(mc_stab_res)),
  info = "mc consensus_nmf_sc: component ids line up with the stabilised w_all"
)

expect_equal(
  current = sum(mc_consensus_stability$cluster_sizes$n),
  target = sum(mc_consensus_stability$clusters$kept),
  info = "mc consensus_nmf_sc: cluster sizes account for every survivor"
)

# the consensus components should still recover the planted structure
mc_consensus_h <- get_h(mc_consensus_res)
mc_consensus_grp <- mc_dominant_type[match(colnames(mc_consensus_h), mc_ids)]
mc_consensus_to_ct <- .nmf_component_to_celltype(
  mc_consensus_h,
  mc_consensus_grp
)
mc_consensus_to_block <- .nmf_component_to_gene_block(get_w(mc_consensus_res))

expect_equal(
  current = length(unique(mc_consensus_to_ct)),
  target = mc_nmf_k,
  info = "mc consensus_nmf_sc: H components bijectively cover the cell types"
)

expect_equal(
  current = mc_consensus_to_ct,
  target = mc_consensus_to_block,
  info = "mc consensus_nmf_sc: components consistent across W and H"
)

mc_consensus_obs <- get_data(mc_consensus_res)

expect_true(
  current = checkmate::testDataTable(
    mc_consensus_obs,
    nrows = target_n_metacells
  ) &&
    isTRUE(attr(mc_consensus_obs, "is_obs")),
  info = "mc consensus_nmf_sc: get_data returns a flagged obs data.table"
)

# same seed, same answer
mc_consensus_repeat <- consensus_nmf_sc(
  object = mc_object,
  k = mc_nmf_k,
  preprocessing = "none",
  use_second_layer = TRUE,
  nmf_consensus_params = mc_consensus_params,
  n_runs = mc_n_runs,
  .verbose = FALSE
)

expect_equal(
  current = get_w(mc_consensus_repeat),
  target = get_w(mc_consensus_res),
  info = "mc consensus_nmf_sc: the same seed reproduces the same W"
)

expect_error(
  current = consensus_nmf_sc(
    object = mc_object,
    k = 1L,
    n_runs = mc_n_runs,
    .verbose = FALSE
  ),
  info = "mc consensus_nmf_sc: k below 2 is refused"
)

expect_error(
  current = consensus_nmf_sc(
    object = mc_object,
    k = mc_nmf_k,
    n_runs = mc_n_runs,
    nmf_consensus_params = params_nmf_consensus(density_threshold = 1e-9),
    .verbose = FALSE
  ),
  pattern = "density",
  info = "mc consensus_nmf_sc: too tight a density filter errors informatively"
)

### nmf_k_sweep_sc on MetaCells ------------------------------------------------

mc_k_sweep <- nmf_k_sweep_sc(
  object = mc_object,
  k_range = 2:4,
  preprocessing = "none",
  use_second_layer = TRUE,
  nmf_consensus_params = mc_consensus_params,
  n_runs = mc_n_runs,
  .verbose = FALSE
)

expect_true(
  current = checkmate::testClass(mc_k_sweep, "NmfKSweepResult") &&
    data.table::is.data.table(mc_k_sweep),
  info = "mc nmf_k_sweep_sc: data.table-backed NmfKSweepResult returned"
)

expect_equal(
  current = mc_k_sweep$k,
  target = 2:4,
  info = "mc nmf_k_sweep_sc: one row per k, in the order requested"
)

expect_true(
  current = all(mc_k_sweep$best_error <= mc_k_sweep$median_error),
  info = "mc nmf_k_sweep_sc: the best restart is never worse than the median"
)

expect_true(
  current = all(diff(mc_k_sweep$best_error) <= 0),
  info = "mc nmf_k_sweep_sc: reconstruction error falls as k grows"
)

expect_error(
  current = nmf_k_sweep_sc(
    object = mc_object,
    k_range = 1:3,
    n_runs = mc_n_runs,
    .verbose = FALSE
  ),
  info = "mc nmf_k_sweep_sc: a k range reaching below 2 is refused"
)

## ulm / mlm -------------------------------------------------------------------

mc_lm_net <- data.frame(
  source = rep(
    c("markers_cell_type_1", "markers_cell_type_2", "markers_cell_type_3"),
    each = 10L
  ),
  target = sprintf("gene_%03d", 1:30),
  weight = 1
)

mc_norm_dense <- as.matrix(mc_object[NULL, NULL, assay = "norm"])

for (method in c("ulm", "mlm")) {
  lm_params <- params_lm_activity(method = method, p_values = TRUE)

  mc_lm_res <- lm_activity_sc(
    object = mc_object,
    net = mc_lm_net,
    lm_params = lm_params,
    .verbose = FALSE
  )

  expect_true(
    current = checkmate::testMatrix(
      mc_lm_res$es,
      mode = "numeric",
      nrows = target_n_metacells,
      ncols = 3L,
      row.names = "named",
      col.names = "named"
    ),
    info = sprintf("mc lm activity (%s) - meta cells x sources", method)
  )

  bulk_res <- calc_lm_activity(
    mat = t(mc_norm_dense),
    net = mc_lm_net,
    lm_params = lm_params
  )

  expect_equal(
    current = mc_lm_res$es[rownames(bulk_res$es), ],
    target = bulk_res$es,
    tolerance = 1e-4,
    info = sprintf("mc lm activity (%s) - matches the bulk path", method)
  )

  expect_equal(
    current = mc_lm_res$pvals[rownames(bulk_res$es), ],
    target = bulk_res$pvals,
    tolerance = 1e-4,
    info = sprintf("mc lm activity (%s) - p-values match the bulk path", method)
  )
}

mc_ulm <- lm_activity_sc(
  object = mc_object,
  net = mc_lm_net,
  .verbose = FALSE
)

expect_true(
  current = is.matrix(mc_ulm) && !inherits(mc_ulm, "ScMatrixRes"),
  info = "mc lm activity - plain matrix without p-values"
)

# bootstrapped meta cells can mix cell types, so not every single one agrees
for (ct in c("cell_type_1", "cell_type_2", "cell_type_3")) {
  marker_col <- sprintf("markers_%s", ct)
  expect_true(
    current = mean(mc_ulm[mc_dominant_type == ct, marker_col]) >
      mean(mc_ulm[mc_dominant_type != ct, marker_col]),
    info = sprintf("mc lm activity - %s scores higher in its meta cells", ct)
  )
}

## persistence -----------------------------------------------------------------

for (ext in c("rds", "qs2")) {
  if (ext == "qs2" && !requireNamespace("qs2", quietly = TRUE)) {
    next
  }
  mc_path <- file.path(test_temp_dir, paste0("meta_cells.", ext))
  save_meta_cells(mc_object, mc_path)
  mc_reloaded <- load_meta_cells(mc_path)

  expect_equal(
    current = as.matrix(mc_reloaded[,, assay = "norm"]),
    target = as.matrix(mc_object[,, assay = "norm"]),
    info = sprintf("mc persistence (%s) - the counts survive", ext)
  )

  expect_equal(
    current = rs_graph_to_csr(get_connectivities(mc_reloaded)$ptr),
    target = rs_graph_to_csr(get_connectivities(mc_object)$ptr),
    info = sprintf("mc persistence (%s) - the graph is usable again", ext)
  )
}

expect_error(
  current = save_meta_cells(mc_object, file.path(test_temp_dir, "mc.txt")),
  info = "mc persistence - only qs2 and rds"
)

# clean up ---------------------------------------------------------------------

sc_test_cleanup(test_temp_dir)
