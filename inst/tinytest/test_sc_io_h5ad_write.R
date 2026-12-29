# h5ad export ------------------------------------------------------------------

source("helper_sc.R", local = TRUE)

test_temp_dir <- sc_test_dir("io_h5_write")
roundtrip_dir <- sc_test_dir("io_h5_write_roundtrip")

## fixture ---------------------------------------------------------------------

fixture <- sc_test_fixture()

# a repeating character column exercises the categorical encoding, a unique one
# the string array path
obs <- data.table::copy(fixture$obs)
obs[, "unique_tag" := sprintf("tag_%04d", seq_len(.N))]
obs[, "is_even" := seq_len(.N) %% 2L == 0L]
# missing values in a categorical and in an integer column, both legal h5ad
obs[, "grp_na" := c("a", "b", NA)[seq_len(.N) %% 3L + 1L]]
obs[, "n_na" := ifelse(seq_len(.N) %% 4L == 0L, NA_integer_, seq_len(.N))]

sc_object <- sc_test_object(dir = test_temp_dir, fixture = fixture, obs = obs)
sc_object <- sc_test_prepped(object = sc_object, fixture = fixture)

counts_expected <- sc_object[,, return_format = "cell"]
obs_expected <- sc_object[[]]
var_expected <- get_sc_var(sc_object)

h5_out <- file.path(test_temp_dir, "export.h5ad")

res_path <- save_h5ad(
  object = sc_object,
  h5_path = h5_out,
  assay = "raw",
  chunk_size = 137L,
  .verbose = FALSE
)

# tests ------------------------------------------------------------------------

## file creation ---------------------------------------------------------------

expect_true(
  current = file.exists(h5_out),
  info = "h5ad export - file is written"
)

expect_equal(
  current = res_path,
  target = path.expand(h5_out),
  info = "h5ad export - the file path is returned"
)

expect_error(
  current = save_h5ad(
    object = sc_object,
    h5_path = h5_out,
    overwrite = FALSE,
    .verbose = FALSE
  ),
  info = "h5ad export - refuses to overwrite when told not to"
)

## anndata encoding ------------------------------------------------------------

# anndata refuses to read a file whose groups are not tagged, so the encoding
# attributes are the actual contract with ScanPy

root_attrs <- rs_h5_attrs(h5_out, "/")

expect_equal(
  current = root_attrs[["encoding-type"]],
  target = "anndata",
  info = "h5ad export - the root carries the anndata encoding"
)

x_attrs <- rs_h5_attrs(h5_out, "X")

expect_equal(
  current = x_attrs[["encoding-type"]],
  target = "csr_matrix",
  info = "h5ad export - X is tagged as a CSR matrix"
)

expect_equal(
  current = as.integer(x_attrs[["shape"]]),
  target = dim(counts_expected),
  info = "h5ad export - the X shape attribute matches the object"
)

obs_attrs <- rs_h5_attrs(h5_out, "obs")

expect_equal(
  current = obs_attrs[["encoding-type"]],
  target = "dataframe",
  info = "h5ad export - obs is tagged as a dataframe"
)

expect_equal(
  current = as.vector(rs_h5_read(h5_out, "obs/_index")),
  target = obs_expected$cell_id,
  info = "h5ad export - the cell ids are the obs index"
)

expect_true(
  current = setequal(
    obs_attrs[["column-order"]],
    setdiff(names(obs_expected), c("cell_id", "cell_idx", "to_keep"))
  ),
  info = "h5ad export - column-order lists every obs column but the index"
)

expect_false(
  current = "to_keep" %in% obs_attrs[["column-order"]],
  info = "h5ad export - bixverse bookkeeping columns are not exported"
)

expect_equal(
  current = as.vector(rs_h5_read(h5_out, "var/_index")),
  target = var_expected$gene_id,
  info = "h5ad export - the gene ids are the var index"
)

for (grp in c("obsm", "varm", "obsp", "uns")) {
  expect_equal(
    current = rs_h5_attrs(h5_out, grp)[["encoding-type"]],
    target = "dict",
    info = sprintf("h5ad export - %s is tagged as a dict", grp)
  )
}

## column encodings ------------------------------------------------------------

# a repeating character column becomes a categorical, a column of unique
# strings stays a string array

expect_equal(
  current = rs_h5_attrs(h5_out, "obs/cell_grp")[["encoding-type"]],
  target = "categorical",
  info = "h5ad export - a repeating character column becomes categorical"
)

expect_equal(
  current = rs_h5_attrs(
    h5_out,
    "obs/unique_tag"
  )[["encoding-type"]],
  target = "string-array",
  info = "h5ad export - a column of unique strings stays a string array"
)

expect_equal(
  current = rs_h5_attrs(
    h5_out,
    "obs/cell_grp/codes"
  )[["encoding-type"]],
  target = "array",
  info = "h5ad export - the categorical codes are tagged as an array"
)

cat_levels <- as.vector(rs_h5_read(h5_out, "obs/cell_grp/categories"))
cat_codes <- as.vector(rs_h5_read(h5_out, "obs/cell_grp/codes"))

expect_equal(
  current = cat_levels[cat_codes + 1L],
  target = obs_expected$cell_grp,
  info = "h5ad export - categorical codes and categories rebuild the column"
)

expect_equal(
  current = as.vector(rs_h5_read(h5_out, "obs/unique_tag")),
  target = obs_expected$unique_tag,
  info = "h5ad export - string array values survive"
)

# an HDF5 boolean enum; h5py and therefore ScanPy see a numpy bool
expect_equal(
  current = rs_h5_read(h5_out, "obs/is_even"),
  target = obs_expected$is_even,
  info = "h5ad export - logical columns survive the boolean enum"
)

na_codes <- as.vector(rs_h5_read(h5_out, "obs/grp_na/codes"))

expect_equal(
  current = na_codes == -1L,
  target = is.na(obs_expected$grp_na),
  info = "h5ad export - a missing categorical value is written as code -1"
)

n_na_written <- as.vector(rs_h5_read(h5_out, "obs/n_na"))

# NA_integer_ has no float representation but NaN, which is.na() catches
expect_true(
  current = is.double(n_na_written),
  info = "h5ad export - an integer column with NA is widened to float"
)

expect_equal(
  current = is.na(n_na_written),
  target = is.na(obs_expected$n_na),
  info = "h5ad export - a missing integer stays missing"
)

## counts ----------------------------------------------------------------------

indptr <- as.vector(rs_h5_read(h5_out, "X/indptr"))

expect_equal(
  current = length(indptr),
  target = nrow(counts_expected) + 1L,
  info = "h5ad export - one index pointer per cell plus the terminator"
)

expect_equal(
  current = indptr,
  target = as.numeric(counts_expected@p),
  info = "h5ad export - the streamed index pointer matches the object"
)

expect_equal(
  current = as.vector(rs_h5_read(h5_out, "X/indices")),
  target = counts_expected@j,
  info = "h5ad export - the streamed indices match the object"
)

expect_equal(
  current = as.vector(rs_h5_read(h5_out, "X/data")),
  target = counts_expected@x,
  info = "h5ad export - the streamed data match the object"
)

### chunking invariance --------------------------------------------------------

# the streaming pointer arithmetic is the easy thing to get wrong, so the
# result has to be independent of how the cells are batched

h5_single_chunk <- file.path(test_temp_dir, "export_single_chunk.h5ad")

save_h5ad(
  object = sc_object,
  h5_path = h5_single_chunk,
  assay = "raw",
  chunk_size = 1000000L,
  .verbose = FALSE
)

for (slot in c("X/data", "X/indices", "X/indptr")) {
  expect_equal(
    current = as.vector(rs_h5_read(h5_out, slot)),
    target = as.vector(rs_h5_read(h5_single_chunk, slot)),
    info = sprintf("h5ad export - %s does not depend on the chunk size", slot)
  )
}

## default layout --------------------------------------------------------------

# the ScanPy convention: log-normalised X, raw counts in a layer

h5_default <- file.path(test_temp_dir, "export_default.h5ad")
save_h5ad(object = sc_object, h5_path = h5_default, .verbose = FALSE)

norm_expected <- sc_object[,, assay = "norm", return_format = "cell"]

expect_equal(
  current = as.vector(rs_h5_read(h5_default, "X/data")),
  target = norm_expected@x,
  tolerance = 1e-6,
  info = "h5ad export - X holds the normalised counts by default"
)

for (slot in c("data", "indices", "indptr")) {
  expect_equal(
    current = as.vector(rs_h5_read(
      h5_default,
      sprintf("layers/counts/%s", slot)
    )),
    target = as.vector(rs_h5_read(h5_out, sprintf("X/%s", slot))),
    info = sprintf("h5ad export - layers/counts holds the raw %s", slot)
  )
}

expect_true(
  current = "log1p" %in% rs_h5_ls(h5_default, "uns")$name,
  info = "h5ad export - normalised X carries the log1p marker"
)

expect_false(
  current = "log1p" %in% rs_h5_ls(h5_out, "uns")$name,
  info = "h5ad export - raw X does not"
)

h5_norm_only <- file.path(test_temp_dir, "export_norm_only.h5ad")
save_h5ad(
  object = sc_object,
  h5_path = h5_norm_only,
  layers = c(lognorm = "norm"),
  .verbose = FALSE
)

dir_norm_only <- file.path(test_temp_dir, "norm_only")
dir.create(dir_norm_only)

expect_error(
  current = load_h5ad(
    object = SingleCells(dir_data = dir_norm_only),
    h5_path = h5_norm_only,
    .verbose = FALSE
  ),
  pattern = "No raw count slot",
  info = "h5ad import - a file without raw counts says so"
)

h5_layers <- file.path(test_temp_dir, "export_layers.h5ad")
save_h5ad(
  object = sc_object,
  h5_path = h5_layers,
  assay = "raw",
  layers = c(lognorm = "norm"),
  .verbose = FALSE
)

expect_equal(
  current = as.vector(rs_h5_read(h5_layers, "layers/lognorm/data")),
  target = norm_expected@x,
  tolerance = 1e-6,
  info = "h5ad export - layers can be chosen"
)

expect_error(
  current = save_h5ad(
    object = sc_object,
    h5_path = h5_layers,
    layers = c(counts = "logcounts"),
    .verbose = FALSE
  ),
  info = "h5ad export - only raw and norm can go into a layer"
)

expect_error(
  current = save_h5ad(
    object = sc_object,
    h5_path = h5_layers,
    layers = "raw",
    .verbose = FALSE
  ),
  info = "h5ad export - layers need a name"
)

## cached artefacts ------------------------------------------------------------

pca_expected <- get_embedding(sc_object, embd_name = "pca")

# rs_h5_read hands back the transpose of the on-disk (obs x k) layout
pca_written <- t(rs_h5_read(h5_out, "obsm/X_pca"))

expect_equal(
  current = pca_written,
  target = unname(pca_expected),
  info = "h5ad export - the PCA factors land in obsm/X_pca"
)

expect_equal(
  current = dim(t(rs_h5_read(h5_out, "varm/PCs"))),
  target = c(nrow(var_expected), ncol(pca_expected)),
  info = "h5ad export - the PCA loadings are padded out to every gene"
)

loadings_written <- t(rs_h5_read(h5_out, "varm/PCs"))
hvg_idx <- get_hvg(sc_object) + 1L

expect_equal(
  current = loadings_written[hvg_idx, ],
  target = unname(get_pca_loadings(sc_object)),
  info = "h5ad export - the loadings sit on the HVG rows"
)

expect_true(
  current = all(loadings_written[-hvg_idx, ] == 0),
  info = "h5ad export - non-HVG loading rows are zero"
)

### loadings after the HVGs moved ----------------------------------------------

# re-running the HVGs after the PCA must not move the loadings onto the new
# HVG set; they belong to the genes the PCA ran on
sc_rehvg <- find_hvg_sc(
  sc_object,
  hvg_no = length(hvg_idx) - 5L,
  .verbose = FALSE
)

h5_rehvg <- file.path(test_temp_dir, "export_rehvg.h5ad")

save_h5ad(object = sc_rehvg, h5_path = h5_rehvg, .verbose = FALSE)

loadings_rehvg <- t(rs_h5_read(h5_rehvg, "varm/PCs"))

expect_equal(
  current = loadings_rehvg[hvg_idx, ],
  target = unname(get_pca_loadings(sc_object)),
  info = "h5ad export - loadings stay on the PCA genes after new HVGs"
)

expect_true(
  current = all(loadings_rehvg[-hvg_idx, ] == 0),
  info = "h5ad export - no loadings on genes outside the PCA"
)

expect_equal(
  current = rs_h5_attrs(
    h5_out,
    "obsp/connectivities"
  )[["encoding-type"]],
  target = "csr_matrix",
  info = "h5ad export - the sNN graph lands in obsp as a CSR matrix"
)

expect_equal(
  current = as.integer(
    rs_h5_attrs(h5_out, "obsp/connectivities")[["shape"]]
  ),
  target = rep(nrow(counts_expected), 2L),
  info = "h5ad export - the sNN graph is square over the cells"
)

expect_equal(
  current = as.vector(rs_h5_read(
    h5_out,
    "uns/neighbors/connectivities_key"
  )),
  target = "connectivities",
  info = "h5ad export - ScanPy is pointed at the connectivities"
)

# anndata reads a scalar string as `elem.asstr()[()]`, so a rank one dataset
# would come back as a length one array rather than as the string itself

key_ls <- rs_h5_ls(h5_out, "uns/neighbors")
key_rank <- key_ls$rank[key_ls$name == "connectivities_key"]

expect_equal(
  current = key_rank,
  target = 0L,
  info = "h5ad export - a scalar string is a rank zero dataset"
)

## round trip ------------------------------------------------------------------

# the strongest available check: read the exported file back through the
# package's own h5ad ingestion and compare

sc_roundtrip <- SingleCells(dir_data = roundtrip_dir)

sc_roundtrip <- stream_h5ad(
  object = sc_roundtrip,
  h5_path = h5_out,
  sc_qc_param = params_sc_min_quality(
    min_unique_genes = 0L,
    min_lib_size = 0L,
    min_cells = 0L
  ),
  .verbose = FALSE
)

counts_roundtrip <- sc_roundtrip[,, return_format = "cell"]

expect_equal(
  current = dim(counts_roundtrip),
  target = dim(counts_expected),
  info = "h5ad round trip - the dimensions survive"
)

expect_equal(
  current = as.vector(counts_roundtrip),
  target = as.vector(counts_expected),
  info = "h5ad round trip - the counts survive"
)

expect_equal(
  current = get_cell_names(sc_roundtrip),
  target = obs_expected$cell_id,
  info = "h5ad round trip - the cell identifiers survive"
)

expect_equal(
  current = get_gene_names(sc_roundtrip),
  target = var_expected$gene_id,
  info = "h5ad round trip - the gene identifiers survive"
)

expect_equal(
  current = as.character(sc_roundtrip[[]]$cell_grp),
  target = as.character(obs_expected$cell_grp),
  info = "h5ad round trip - a categorical obs column survives"
)

## zarr round trip -------------------------------------------------------------

# the h5ad readers open an AnnData Zarr store through the same path

zarr_out <- file.path(test_temp_dir, "export.zarr")
zarr_dir <- sc_test_dir("io_zarr_roundtrip")
zarr_multi_dir <- sc_test_dir("io_zarr_multi")
qc_none <- params_sc_min_quality(
  min_unique_genes = 0L,
  min_lib_size = 0L,
  min_cells = 0L
)

# no Zarr export on Windows, see src/rust/Cargo.toml
if (.Platform$OS.type != "windows") {
  save_zarr(sc_object, zarr_path = zarr_out, .verbose = FALSE)

  expect_true(
    current = dir.exists(zarr_out),
    info = "zarr export - the store is a directory"
  )

  sc_zarr <- stream_h5ad(
    object = SingleCells(dir_data = zarr_dir),
    h5_path = zarr_out,
    sc_qc_param = qc_none,
    .verbose = FALSE
  )

  expect_equal(
    current = as.vector(sc_zarr[,, return_format = "cell"]),
    target = as.vector(counts_expected),
    info = "zarr round trip - the counts survive"
  )

  expect_equal(
    current = get_cell_names(sc_zarr),
    target = obs_expected$cell_id,
    info = "zarr round trip - the cell identifiers survive"
  )

  expect_equal(
    current = get_gene_names(sc_zarr),
    target = var_expected$gene_id,
    info = "zarr round trip - the gene identifiers survive"
  )

  prescan_zarr <- prescan_h5ad_files(
    h5_paths = c(a = zarr_out, b = h5_out),
    .verbose = FALSE
  )

  sc_zarr_multi <- load_multi_h5ad(
    object = SingleCells(dir_data = zarr_multi_dir),
    prescan_result = prescan_zarr,
    sc_qc_param = qc_none,
    .verbose = FALSE
  )

  expect_equal(
    current = nrow(sc_zarr_multi[[]]),
    target = 2L * nrow(obs_expected),
    info = "zarr multi load - a zarr store and an h5ad file load together"
  )
}

## cell filtering --------------------------------------------------------------

# the export follows `cells_to_keep`, i.e. it matches what `object[]` returns

keep <- seq_len(200L)

sc_filtered <- suppressWarnings(
  set_cells_to_keep(sc_object, cells_to_keep = as.integer(keep))
)

h5_filtered <- file.path(test_temp_dir, "export_filtered.h5ad")

suppressWarnings(
  save_h5ad(
    object = sc_filtered,
    h5_path = h5_filtered,
    assay = "raw",
    .verbose = FALSE
  )
)

expect_equal(
  current = as.integer(
    rs_h5_attrs(h5_filtered, "X")[["shape"]]
  ),
  target = c(length(keep), ncol(counts_expected)),
  info = "h5ad export - only the kept cells are written"
)

expect_equal(
  current = as.vector(rs_h5_read(h5_filtered, "obs/_index")),
  target = obs_expected$cell_id[keep],
  info = "h5ad export - the obs table follows the kept cells"
)

counts_kept <- methods::as(
  methods::as(counts_expected[keep, ], "RsparseMatrix"),
  "dgRMatrix"
)

expect_equal(
  current = as.vector(rs_h5_read(h5_filtered, "X/data")),
  target = counts_kept@x,
  info = "h5ad export - the counts follow the kept cells"
)

# the cached PCA covers every cell, so it is stale for the filtered object and
# must be left out rather than written at the wrong length
expect_true(
  current = !("X_pca" %in% rs_h5_ls(h5_filtered, "obsm")$name),
  info = "h5ad export - a stale embedding is skipped, not written"
)

## column types --------------------------------------------------------------

# which anndata encoding each obs/var column gets is decided in R; the Rust
# side only maps the types across

cols <- bixverse:::.h5ad_columns(data.table::data.table(
  grp = c("a", "b", "a"),
  tag = c("x", "y", "z"),
  all_na = NA_character_,
  int_na = c(1L, NA, 3L),
  lgl_na = c(TRUE, NA, FALSE),
  lgl = c(TRUE, FALSE, TRUE),
  day = as.Date("2026-01-01") + 0:2
))

expect_true(
  current = is.factor(cols$grp),
  info = "h5ad columns - a repeating character column becomes a factor"
)

expect_true(
  current = is.character(cols$tag),
  info = "h5ad columns - unique strings stay a string array"
)

expect_equal(
  current = cols$all_na,
  target = rep(NA_character_, 3L),
  info = "h5ad columns - an all NA column has no category and stays strings"
)

expect_true(
  current = is.double(cols$int_na) && is.na(cols$int_na[2L]),
  info = "h5ad columns - integers with NA are widened to double"
)

expect_true(
  current = is.double(cols$lgl_na),
  info = "h5ad columns - logicals with NA are widened to double"
)

expect_true(
  current = is.logical(cols$lgl),
  info = "h5ad columns - complete logicals stay booleans"
)

expect_equal(
  current = cols$day,
  target = c("2026-01-01", "2026-01-02", "2026-01-03"),
  info = "h5ad columns - unsupported types are stringified, not dropped"
)

## input checks --------------------------------------------------------------

# a bad input has to fail before the file exists, not after the counts were
# streamed into it

h5_bad <- file.path(test_temp_dir, "bad.h5ad")

expect_error(
  current = rs_save_h5ad(
    f_path_cells = bixverse:::get_rust_count_cell_f_path(sc_object),
    h5_path = h5_bad,
    cell_indices = 0:9,
    norm = FALSE,
    obs_index = sprintf("c%i", 1:10),
    obs = list(too_short = 1:5),
    var_index = var_expected$gene_id,
    var = list(),
    obsm = list(),
    varm = list(),
    obsp = list(),
    uns_json = "{}",
    chunk_size = 5L,
    zarr = FALSE,
    gene_indices = NULL,
    layer_names = character(),
    layer_norm = logical()
  ),
  pattern = "too_short",
  info = "h5ad export - a column of the wrong length is rejected"
)

expect_false(
  current = file.exists(h5_bad),
  info = "h5ad export - a rejected input leaves no file behind"
)

# clean up ---------------------------------------------------------------------

sc_test_cleanup(test_temp_dir, roundtrip_dir, zarr_dir, zarr_multi_dir)
