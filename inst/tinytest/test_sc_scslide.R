# scslide ----------------------------------------------------------------------

source("helper_sc.R", local = TRUE)

test_temp_dir <- sc_test_dir("scslide")

n_samples <- 12L

sc_object <- demo_single_cells(
  dir = file.path(test_temp_dir, "sc"),
  syn_data_params = params_sc_synthetic_data(
    n_cells = 1800L,
    n_genes = 120L,
    n_samples = n_samples,
    sample_bias = "even"
  ),
  hvg_no = 60L,
  no_pcs = 8L,
  seed = 5L
)

sample_no <- as.integer(gsub("\\D", "", unlist(sc_object[["sample_id"]])))
sc_object[["condition"]] <- ifelse(sample_no %% 2 == 0, "case", "control")
sc_object[["age"]] <- sample_no * 1.5

scslide_params <- params_scslide(
  n_cells_per_donor = 60L,
  n_landmarks = 120L,
  n_comp = 4L,
  cor_min_cells = 20L,
  knn_range = 40L,
  leverage_n_sketch = 300L
)

cell_ids <- get_cell_names(sc_object, filtered = TRUE)
n_cells <- length(cell_ids)

## params ----------------------------------------------------------------------

expect_error(
  current = params_scslide(wnn_k = 50L, knn_range = 40L),
  pattern = "wnn_k",
  info = "scslide params - wnn_k is capped by knn_range"
)

expect_error(
  current = params_scslide(k_count = 6L, wnn_k = 5L),
  pattern = "k_count",
  info = "scslide params - k_count is capped by wnn_k"
)

## phenotype -------------------------------------------------------------------

pheno <- bixverse:::.sample_phenotype(
  obs = data.table::data.table(
    donor = c("b", "b", "a", "c", "a"),
    age = c(40, 40, 25, 61, 25),
    status = c("sick", "sick", "well", "sick", "well")
  ),
  sample_id_col = "donor",
  phenotype = c("age", "status"),
  samples = c("a", "b", "c")
)

expect_equal(
  current = unname(pheno$y),
  target = cbind(c(25, 40, 61), c(0, 1, 1), c(1, 0, 0)),
  info = "phenotype - numeric columns as they are, the others one-hot"
)

expect_equal(
  current = pheno$meta$sample,
  target = c("a", "b", "c"),
  info = "phenotype - meta follows the sample order"
)

## landmark densities ----------------------------------------------------------

res <- run_scslide_sc(
  object = sc_object,
  sample_id_col = "sample_id",
  phenotype = "condition",
  cell_type_col = "cell_grp",
  scslide_params = scslide_params,
  .verbose = FALSE
)

expect_equal(
  current = dim(res$counts),
  target = c(120L, n_samples),
  info = "scslide - landmarks x samples"
)

expect_equal(
  current = sum(res$counts),
  target = (n_cells - 120) * 5,
  info = "scslide - every other cell counts k_count times"
)

# the counts from the matches
is_landmark <- cell_ids %in% rownames(res$counts)
sample_ids <- unlist(sc_object[["sample_id"]], use.names = FALSE)
counts_ref <- table(
  factor(res$cell_landmarks[!is_landmark, ], levels = 1:120),
  factor(rep(sample_ids[!is_landmark], 5), levels = colnames(res$counts))
)

expect_equal(
  current = unname(res$counts),
  target = unname(matrix(as.numeric(counts_ref), nrow = 120)),
  info = "scslide - counts and matches agree on landmarks and samples"
)

expect_true(
  current = all(rownames(res$counts) %in% res$training_cells),
  info = "scslide - landmarks come from the sketch"
)

expect_equal(
  current = res$landmark_labels,
  target = as.character(unlist(sc_object[["cell_grp"]]))[
    match(rownames(res$counts), cell_ids)
  ],
  info = "scslide - landmark labels belong to the landmark cells"
)

expect_equal(
  current = dimnames(res$pls_embedding),
  target = list(cell_ids, paste0("PLS_", 1:4)),
  info = "scslide - PLS embedding over the kept cells"
)

expect_equal(
  current = unique(res$sample_meta),
  target = unique(sc_object[[c("sample_id", "condition")]])[
    order(sample_id, method = "radix"),
    .(sample = sample_id, condition)
  ],
  info = "scslide - one row per sample"
)

expect_true(
  current = all(res$pls_genes[[1]] %in% get_gene_names(sc_object)),
  info = "scslide - PLS genes are named"
)

expect_stdout(
  current = print(res),
  pattern = "120 landmarks x 12 samples",
  info = "scslide - print method"
)

### cross-fitting --------------------------------------------------------------

res_cf <- run_scslide_sc(
  object = sc_object,
  sample_id_col = "sample_id",
  phenotype = c("condition", "age"),
  scslide_params = utils::modifyList(scslide_params, list(n_folds = 3L)),
  .verbose = FALSE
)

expect_equal(
  current = sort(unique(unname(res_cf$sample_folds))),
  target = 1:3,
  info = "scslide - cross-fitting uses every fold"
)

expect_equal(
  current = length(res_cf$pls_genes),
  target = 3L,
  info = "scslide - one gene set per fold"
)

expect_null(
  current = res_cf$landmark_labels,
  info = "scslide - no labels without cell types"
)

### guards ---------------------------------------------------------------------

expect_error(
  current = run_scslide_sc(
    sc_object,
    "sample_id",
    "cell_grp",
    scslide_params = scslide_params,
    .verbose = FALSE
  ),
  pattern = "constant within a sample",
  info = "scslide - refuses a phenotype that varies within a sample"
)

expect_error(
  current = run_scslide_sc(
    sc_object,
    "sample_id",
    "condition",
    embd_to_use = "harmony",
    .verbose = FALSE
  ),
  pattern = "no embedding",
  info = "scslide - refuses a missing embedding"
)

## landmark counts -------------------------------------------------------------

refit <- scslide_landmark_counts_sc(
  object = sc_object,
  sample_id_col = "sample_id",
  landmarks = rownames(res$counts),
  embd_two = res$pls_embedding,
  scslide_params = scslide_params
)

expect_equal(
  current = refit$counts,
  target = res$counts,
  info = "landmark counts - the run's own embeddings give its counts back"
)

expect_equal(
  current = refit$cell_landmarks,
  target = res$cell_landmarks,
  info = "landmark counts - and its matches"
)

expect_error(
  current = scslide_landmark_counts_sc(
    sc_object,
    "sample_id",
    landmarks = c(rownames(res$counts), "nope"),
    embd_two = res$pls_embedding,
    scslide_params = scslide_params
  ),
  pattern = "not kept cells",
  info = "landmark counts - unknown landmarks are refused"
)

expect_error(
  current = scslide_landmark_counts_sc(
    sc_object,
    "sample_id",
    landmarks = rownames(res$counts),
    embd_two = res$pls_embedding[-1, ],
    scslide_params = scslide_params
  ),
  pattern = "one row per kept cell",
  info = "landmark counts - the matrix must cover the kept cells"
)

## sample diffusion map --------------------------------------------------------

dm <- sample_diffusion_map(res, params_sample_dm(n_dcs = 3L, k = 4L))

expect_equal(
  current = names(dm$dcs),
  target = c("sample", "condition", "DC_1", "DC_2", "DC_3"),
  info = "sample dm - samples, phenotype and components"
)

expect_true(
  current = nrow(dm$dcs) == n_samples && !anyNA(dm$dcs),
  info = "sample dm - one complete row per sample"
)

expected <- outer(rowSums(res$counts), colSums(res$counts)) / sum(res$counts)
residuals_ref <- (res$counts - expected) / sqrt(expected)
residuals_ref[expected == 0] <- 0

expect_equal(
  current = dm$residuals,
  target = residuals_ref,
  tolerance = 1e-10,
  info = "sample dm - Pearson residuals of the counts"
)

expect_warning(
  current = sample_diffusion_map(res, params_sample_dm(n_dcs = 20L, k = 50L)),
  pattern = "do not fit",
  info = "sample dm - warns when k and n_dcs are lowered"
)

dm_low <- suppressWarnings(
  sample_diffusion_map(res, params_sample_dm(n_dcs = 20L, k = 50L))
)

expect_equal(
  current = unlist(dm_low$params[c("k", "n_dcs")]),
  target = c(k = n_samples - 1L, n_dcs = n_samples - 2L),
  info = "sample dm - lowered to what the samples allow"
)

unlink(test_temp_dir, recursive = TRUE, force = TRUE)
