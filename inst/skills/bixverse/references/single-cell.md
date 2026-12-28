# Single cell: the core workflow

## The mental model

A `SingleCells` object holds no counts in R memory. It's a handle over a
directory:

- `counts_cells.bin`, cell-major (CSR), for per-cell operations
- `counts_genes.bin`, gene-major (CSC), for per-gene operations
- `sc_duckdb.db`, the obs and var tables

Plus two lightweight side-cars living on the S7 object itself: `ScMap` (name to
index maps, cells-to-keep, HVG indices) and `ScCache` (PCA factors, embeddings,
kNN, neighbour graph, MAGIC, residual fit).

New stores are written in the v5 format (delta bit-packed chunks, plus header
fields for the feature and norm kind, a cell-id hash and checksums). v4 stores
still load, `load_existing()` warns; v3 stores no longer open. Convert either
in place with `upgrade_sc_store()` (`codec = "lz4"` by default,
`keep_backup = TRUE` leaves `<file>.v<n>.bak` copies you delete yourself). For
stores too old to record their normalisation target, pass it as `target_size`. Do
not run it while another session uses the
files.

Consequences you have to work with:

- `dir_data` must survive as long as the object. `tempdir()` is for experiments.
- Counts are never fully materialised in R. Pull what you need with
  `get_sc_counts()` or the `extract_*` helpers.
- The cache is memory-only. It survives a reload only if you called
  `save_sc_exp_to_disk()` first.

## The chain

```r
obj <- SingleCells(dir_data = some_existing_dir)   # one argument, dir must exist

# 1. ingest, exactly one loader
obj <- load_mtx(obj, sc_mtx_io_param = get_cell_ranger_params(path))

# 2. QC metrics onto the obs table
obj <- gene_set_proportions_sc(obj, gs_of_interest)
obj <- top_genes_perc_sc(obj, top_n_vals = c(5L, 10L, 25L))

# 3. doublets, optional
obj <- scrublet_sc(obj, params_scrublet())

# 4. call outliers and filter
qc <- run_cell_qc(metrics, cells_to_keep = get_cells_to_keep(obj), directions,
                  threshold = 3)
obj[["outlier"]] <- qc$combined
obj <- set_cells_to_keep(obj, cell_ids_of_the_keepers)

# 5. feature selection and reduction
obj <- find_hvg_sc(obj, hvg_no = 2000L)
obj <- calculate_pca_sc(obj, no_pcs = 30L)

# 6. batch correction, optional, writes a NEW named embedding
obj <- harmony_sc(obj, batch_column = "sample_id")

# 7. graph and clusters
obj <- find_neighbours_sc(obj, embd_to_use = "harmony")
obj <- find_clusters_sc(obj, res = 1, name = "leiden_clusters")

# 8. embedding for plots
obj <- umap_sc(obj)
obj <- phate_sc(obj)   # runs its own wider kNN search by default
# t-SNE flavours: approx_type = "bh" | "bh_qd" (quick-and-dirty BH, tree
# depth via manifoldsR::params_tsne(max_depth)) | "fft" | "fft_3k" (Unix only)
obj <- tsne_sc(obj, approx_type = "bh_qd")

# 9. markers
markers <- find_all_markers_sc(obj, column_of_interest = "leiden_clusters")

# 10. persist the in-memory cache
save_sc_exp_to_disk(obj, type = "qs2")
```

## Loading

| Input | Function |
|---|---|
| Cell Ranger MTX directory | `load_mtx()`, with `get_cell_ranger_params(path)` |
| h5ad or AnnData Zarr | `load_h5ad()`, or `load_h5ad_norm()` for pre-normalised, or `stream_h5ad()` for big files; all take a `.zarr` directory too |
| 10x HDF5 | `load_tenx_h5()` |
| Seurat object | `load_seurat()` |
| `SingleCellExperiment` | `load_sce()`, with `assay_name` naming the raw counts |
| in-memory sparse matrix + obs + var | `load_r_data()` |
| a directory written earlier | `load_existing()` |

`load_mtx()` reads `.mtx.gz` directly. `real` files with integral values and
`pattern` files (every entry a count of 1) load; fractional or negative values,
`array`, `complex` and non-`general` symmetry error.

Multi-sample variants: `load_multi_h5ad()`, `load_multi_mtx()`,
`load_multi_tenx_h5()`, with `prescan_h5ad_files()`, `prescan_mtx_dirs()` and
`prescan_tenx_h5_files()` to work out the shape first.

All loaders take `sc_qc_param = params_sc_min_quality()`:

```r
params_sc_min_quality(
  min_unique_genes = 100L,   # per cell
  min_lib_size     = 250L,   # per cell
  min_cells        = 10L,    # per gene
  target_size      = 1e4     # normalisation target
)
```

**Normalisation happens here.** Log-CPM to `target_size` runs inside Rust during
the load. There is no `normalise_sc()` and you should not write one.

`load_sce()` takes `colData` as obs and `rowData` as var. It does not carry
`reducedDims` or `altExps` over, and the assay you point it at has to be raw
counts. A lot of objects in the wild only ship `logcounts`, so name the assay
rather than trusting the default.

**The load-time cutoffs are irreversible.** Cells and genes failing
`min_unique_genes` / `min_lib_size` / `min_cells` are never written to the
binary. Getting them back means re-loading. Set them permissively and do the
real QC afterwards with `run_cell_qc()`, which is reversible.

`streaming` at ingest is an integer: `0L` in-memory, `1L` cell-batched
(default), `2L` gene-capped. Note that the same argument name on `find_hvg_sc()`
and `aucell_sc()` is a logical and means something different.

## QC

```r
qc_df <- obj[[c("cell_id", "lib_size", "nnz", "MT")]]

metrics <- list(
  log10_lib_size = log10(qc_df$lib_size),
  log10_nnz      = log10(qc_df$nnz),
  MT             = qc_df$MT
)
directions <- c(log10_lib_size = "twosided", log10_nnz = "twosided",
                MT = "above")

qc <- run_cell_qc(metrics, cells_to_keep = get_cells_to_keep(obj),
                  directions = directions, threshold = 3)
```

`run_cell_qc()` returns a `CellQc` S3 object carrying the metrics, per-metric
outlier calls and `$combined`. The MAD is scaled by 1.4826 like `stats::mad()`
(since 0.8.3), so `threshold = 3` is three standard deviations under normality;
`r_standard = FALSE` gives the raw MAD that older versions and scripts used. `run_cell_qc_fixed()` is the hard-threshold
version. `violin_plot_sc(qc)` and `joint_plot_sc(qc)` plot it, both from
`bixverse.plots`.

Then filter:

```r
obj[["outlier"]] <- qc$combined
obj <- set_cells_to_keep(obj, qc_df[!qc$combined, cell_id])
```

`cells_to_keep` is a mask, not a deletion. Counts stay on disk and every
downstream method respects it. It's a set: duplicates collapse, indices are
stored ascending, so results follow the store's cell order and not the order
you passed. Unknown cell ids error. The DuckDB `obs.to_keep` column is the
source of truth; if it disagrees with the memory file, `load_existing()` warns
and takes the DuckDB one. `reset_cells_to_keep()` undoes it, but it wipes
the cache and the HVG selection, and errors in a non-interactive session unless
`force = TRUE`.

## Traps

### PCA solver

`params_sc_pca(svd_solver = ...)` picks the solver. The default
`"auto"` uses Lanczos on the sparse path (the default path) and `"covariance"`
on the dense one. `"covariance"`
builds the gene x gene cross-product from the sparse data: exact, and the
fastest for a few thousand HVGs. Its cost grows with the square of the gene
count in memory and the cube in time, so with many more features, or for
`residuals = TRUE` (dense only), use `"randomised"`. `"exact"` is a full SVD or
Lanczos. The old `randomised` argument is gone; positional calls after it
moved up one. Leave `sparse_svd` at its `NULL` default unless you have a
reason. Sparse Lanczos has a sign convention (largest loading per component is
positive), so factors are stable between runs.

### Missing prerequisites warn, they do not error

`calculate_pca_sc()` with no HVG selection warns "Returning object as is" and
hands the object back untouched. Same for `find_neighbours_sc()` without the
named embedding, and for every batch correction on a single batch. A chain that looks like it ran can have done nothing. Print the
object or call `get_sc_cache_status()` after each step you're unsure of.

| Step | Needs |
|---|---|
| anything | a `load_*` call |
| `calculate_pca_sc` | `find_hvg_sc`, or explicit `hvg =` |
| batch correction | `calculate_pca_sc` |
| `find_neighbours_sc` | an embedding matching `embd_to_use` |
| `find_clusters_sc` | `find_neighbours_sc` (the neighbour graph) |
| `fast_mnn_sc`, `seurat_cca_sc`, `seurat_rpca_sc` | `batch_hvg_genes` from `find_hvg_batch_aware_sc` |
| `umap_sc()`, `densmap_sc()`, `forceatlas2_sc()` with `use_knn = TRUE` (default) | a kNN |
| metacell generators, `run_paga_sc`, `run_palantir_sc`, `meld_sc`, miloR | a kNN |
| `run_gene_trends_sc` | `run_magic_sc` |
| `find_hvg_sc(method = "residual")`, `calculate_pca_sc(residuals = TRUE)` | `fit_residuals_sc` |
| `cellsweep_sc` | cell type labels on the raw barcodes |

The residual path is the exception to warn-and-return: a missing fit, a moved
cell filter or a PCA setting it can't honour all error. So are `NA` labels in a
batch or group column: batch correction and its metrics, Symphony, MELD,
`fit_residuals_sc()`, PAGA and DIALOGUE all refuse them. Group labels sort by
code point (`method = "radix"`), not by locale, so mixed-case levels can come
out in a different order than `sort()` gives you.

### Filter first, then HVG and PCA

Every cache artefact carries a provenance stamp recording the cell-set hash and
its parent artefact ids. Call `set_cells_to_keep()` after computing a PCA and
the PCA isn't deleted, it's stamped stale, transitively taking the kNN and
neighbour graph with it. The next `find_neighbours_sc()` then errors.

```r
get_sc_cache_status(obj)   # one row per artefact: stamped, stale, reason
```

Two tiers by default: getters warn, `assert_sc_state()` errors.
`options(bixverse.cache_check = "error" | "warn" | "none")` overrides. Don't set
`"none"` to make a warning go away, recompute from the step that went stale.

### 0-based versus 1-based

`ScMap` stores Rust indices.

| Call | Indexing |
|---|---|
| `get_cells_to_keep()` | returns **0-based** |
| `get_hvg()` | returns **0-based**, `MetaCells` included |
| `set_cells_to_keep()` | takes cell ids, or **1-based** numerics |
| `set_hvg()` | takes gene ids, or **1-based** numerics |
| `calculate_pca_sc(hvg = ...)` | takes **1-based** |

Prefer character identifiers over indices wherever a function accepts them. It
sidesteps the whole problem.

### Mixed mutation semantics

`setnames_sc()` and `drop_cols_sc()` mutate the DuckDB in place and return
invisibly, so they're called *without* reassignment:

```r
setnames_sc(obj, table = "var", old = "column1", new = "gene_symbol")
```

Everything else mutates the in-memory S7 object and **must** be reassigned:

```r
obj <- find_hvg_sc(obj, hvg_no = 2000L)
```

Both appear in the same workflow. Reassigning a `setnames_sc()` is harmless;
forgetting to reassign a `find_hvg_sc()` silently loses the work.

### Obs column assignment is positional

```r
obj[["cell_type"]] <- vec
```

requires `length(vec) == length(get_cells_to_keep(obj))` and matches by
**position**, not by name. Wrong length errors. Wrong order silently mislabels
every cell, which is much worse. Build the vector from
`get_sc_obs(obj, filtered = TRUE)` so the order is guaranteed.

Related: `obj[[...]]` is filtered, `get_sc_obs(obj)` defaults to
`filtered = FALSE`. Mixing them gives length mismatches.

### Reserved embedding names

`pca`, `knn`, `connectivities`, `magic`, `residuals`. Don't use them as a
`slot_name`.

### Silent auto-switches

`calculate_pca_sc()` runs the sparse SVD by default. With `sparse_svd = FALSE` it
still flips to sparse above 500k cells to keep memory down, with a message.

### The neighbour graph stays in Rust

`get_connectivities()` returns a `SingleCellConnectivity`, an S3 list holding a
pointer to the Rust graph plus its size and build method, **not** an igraph.
Convert with `as_igraph(get_connectivities(obj))` before calling igraph
functions. `set_connectivities()` still takes an igraph. `to_bytes()` /
`from_bytes()` serialise it; `save_sc_exp_to_disk()` does that for you.

### 2D embeddings

All go through manifoldsR (0.8.0 or later). `umap_sc()`, `densmap_sc()` and
`forceatlas2_sc()` reuse the cached kNN by default, and its width wins over `k`
(they warn if the two disagree). `umap_sc()` takes
`umap_params = manifoldsR::params_umap(optimiser = ...)`: `"adam_parallel"`,
`"sgd"`, `"sgd_parallel"`, `"adam"` or `"adam_v06"` (umap-learn 0.6, pair it
with `init = "recursive"`). `"sgd_parallel"` (Hogwild!) isn't reproducible
with more than one thread. `phate_sc()` defaults to
`use_knn = FALSE`: PHATE wants a `6 * k + 5` wide graph, far wider than the
cached one, so it runs its own search. `modality = "wnn"` always uses the WNN
graph.

## Clustering and markers

```r
obj <- find_clusters_sc(obj, cluster_algorithm = "leiden", res = 1,
                        name = "leiden_clusters")
```

Leave `name` out and the column is `"<algorithm>_clustering"`, so Louvain
writes `louvain_clustering`.

`find_clusters_sc()` runs on the graph `find_neighbours_sc()` built, and
`knn_sym` picks which: `"snn"` (bluster/Seurat sNN, the default), `"umap"` (the
fuzzy simplicial set ScanPy keeps in `obsp/connectivities`) or `"knn"` (plain
kNN union). Pass it as
`params_sc_neighbours(graph = list(knn_sym = "umap"))`; defaults in
`params_knn_graph_defaults()`. Resolutions don't carry over between graphs.

For large data, `fast_cluster_sc()` coarsens the cells with k-means, builds a
graph over the centroids (centroid kNN, or the Secuer cell-mediated graph with
`cell_mediated = TRUE`) and runs Louvain or Leiden on it. All knobs live in
`params_sc_fast_cluster()`. With `n_seeds > 1` every resolution runs once per
seed and the lowest mean conductance seed wins:

```r
res <- fast_cluster_sc(obj, embd_to_use = "pca",
                       resolutions = c(5, 3, 2, 1.5, 1, 0.5),
                       fc_params = params_sc_fast_cluster(), n_seeds = 10L)
obj <- add_sc_new_obs(obj, obs_data = get_data(res))
```

Markers: `find_all_markers_sc()` (each cluster vs rest),
`find_markers_sc(cells_1, cells_2)` (an explicit contrast),
`find_specific_markers_sc()` (genes specific to one group). The tables carry the
group means next to the proportions, and `"wilcox"` takes `tie_correct`.

## Batch correction

All of these run after `calculate_pca_sc()` and write a new named embedding,
which you then hand to `find_neighbours_sc(embd_to_use = ...)`.

| Function | Embedding | Params |
|---|---|---|
| `harmony_sc()` (v2) | `"harmony"` | `params_sc_harmony_v2()` |
| `harmony_v1_sc()` | `"harmony_v1"` | `params_sc_harmony()` |
| `fast_mnn_sc()` | `"mnn"` | `params_sc_fastmnn()` |
| `seurat_cca_sc()` | `"cca"` | `params_sc_seurat_cca()` |
| `seurat_rpca_sc()` | `"rpca"` | `params_sc_seurat_rpca()` |
| `bbknn_sc()` | modifies the graph directly | `params_sc_bbknn()` |

fastMNN, CCA and rPCA need batch-aware HVGs, and `batch_hvg_genes` has no
default. Compute them once and reuse them:

```r
batch_aware_hvg <- find_hvg_batch_aware_sc(obj, batch_column = "exp_id")

obj <- fast_mnn_sc(
  obj,
  batch_hvg_genes = batch_aware_hvg$hvg_gene_idx,
  batch_column = "exp_id"
)
obj <- find_neighbours_sc(obj, embd_to_use = "mnn")
```

`find_hvg_batch_aware_sc()` returns a list (`hvg_genes`, `hvg_gene_idx`,
`hvg_data`), not an object, and does not touch the object's own HVG selection.
`gene_comb_method` picks union (default), average or intersection across
batches.

Quantify the damage before and after with
`calculate_integration_metrics_sc()`, which bundles kBET, batch ASW, iLISI and
PCR, plus cLISI, cell type ASW and graph connectivity when given a cell type
column. The individual `calculate_*_sc()` functions are there too.

## Pearson residuals and scTransform

Opt-in, not the default. `fit_residuals_sc()` fits a model and caches it on the
object; nothing is transformed and the counts on disk are untouched. Two
flavours: `method = "analytic_pearson"` (closed form, cheap, reach for this
first, `params_sc_apr()`) and `method = "sctransform"` (v2 NB GLM on a bounded
subsample, `params_sc_sctransform()`, the only one that takes covariates or
gives corrected counts).

```r
# after QC and set_cells_to_keep(), never before
obj <- fit_residuals_sc(obj, method = "analytic_pearson")
get_residual_fit(obj)

# gene selection on residual variance
obj <- find_hvg_sc(
  obj,
  hvg_no = 2000L,
  hvg_params = params_sc_hvg(method = "residual")
)

# either the normal PCA on the log-normalised layer ...
obj <- calculate_pca_sc(obj, no_pcs = 30L)

# ... or PCA on the residuals themselves
obj <- calculate_pca_sc(
  obj,
  no_pcs = 30L,
  pca_params = params_sc_pca(normalise_variance = FALSE),
  residuals = TRUE
)
```

Residual HVGs followed by the ordinary PCA is the combination with the least to
argue against it. Things that bite:

- The fit is keyed to the cells it saw. Move `cells_to_keep` afterwards and
  anything using it errors. Refit.
- `residuals = TRUE` errors unless `normalise_variance = FALSE`, `clr = FALSE`
  and `sparse_svd = FALSE`. It is refused, not overridden.
- Residuals are dense even where counts are zero. The residual PCA materialises
  cells x HVGs as doubles and warns past 8 GB. At a million cells, fit and select
  genes on residuals, but run the normal PCA.
- `group_column` fits one model per sample. The gene axis narrows to the
  intersection, and `hvg_no` is taken per group and unioned, so you get **more**
  than `hvg_no` genes back. That's by design. It is not batch correction.
- `covariate_columns` (sctransform only) must be numeric; factors error, dummy
  code them yourself. Column order is checked on every later use.
- `residual_variance` lands on the var table; genes the model dropped are `NA`,
  not 0.
- `get_hvg_data_sc()` does not support the residual method.

Corrected counts, sctransform only:

```r
obj_sct <- fit_residuals_sc(obj, method = "sctransform")
corrected <- sct_corrected_counts_sc(
  obj_sct,
  dir_out = file.path(tempdir(), "corrected")
)
```

`corrected` is a new `SingleCells` in `dir_out`. Its gene axis is the model's,
narrower than the source, so gene names match but raw indices do not line up
with the original object. `set_residual_fit()` / `remove_residual_fit()` manage
the cached fit by hand.

## Ambient RNA: CellSweep

`cellsweep_sc()` splits every barcode's counts into ambient soup, a global bulk
profile and its cell type profile, subtracts the first two, and writes the
denoised counts to a new directory. Two things are easy to get wrong:

- **It runs after annotation.** It needs cell type labels on the raw barcodes.
- **It needs the empty droplets.** They train the ambient profile, and the
  load-time cutoffs are irreversible, so the raw object has to be ingested
  permissively.

So there are two objects: a permissive raw one, and a normally filtered one you
cluster and annotate.

```r
raw_obj <- load_tenx_h5(
  object = SingleCells(dir_data = dir_raw),
  h5_path = h5_path,
  sc_qc_param = params_sc_min_quality(
    min_unique_genes = 0L,
    min_lib_size = 1L,
    min_cells = 0L
  ),
  feature_type = "Gene Expression"
)

# cluster/annotate a normally filtered load of the same file as cell_obj, then
# join the labels across by barcode; unlabelled barcodes stay NA
obs_raw <- get_sc_obs(raw_obj, filtered = FALSE)
obs_cells <- get_sc_obs(cell_obj)
label <- obs_cells$cell_type[match(obs_raw$cell_id, obs_cells$cell_id)]
raw_obj[["cell_type"]] <- label
raw_obj[["sample_id"]] <- rep("sample_1", nrow(obs_raw))

clean_obj <- cellsweep_sc(
  target = SingleCells(dir_data = dir_clean),
  input = raw_obj,
  celltype_column = "cell_type",
  sample_column = "sample_id",
  empty_params = params_sc_empty_droplets(
    method = "umi_cutoff",
    umi_cutoff = 257L
  )
)
```

- `params_sc_empty_droplets()` decides which barcodes are empty: `"supplied"`
  (an existing logical obs column via `is_empty_column`, the most trustworthy),
  `"umi_cutoff"`, `"expected_cells"` or `"knee"` (experimental).
  `infer_empty_droplets()` lets you compare the inference methods on `lib_size`
  before committing.
- Keep unlabelled barcodes `NA`. `sprintf("cluster_%s", NA)` gives
  `"cluster_NA"`, which CellSweep fits as one more cell type.
- `sample_column` is required even for one emulsion. The ambient profile is per
  run; never pool samples into one.
- Barcodes above the empty cutoff but without a label are dropped from the fit
  and the output.
- Outputs: `cellsweep_alpha` (per-barcode ambient fraction) on obs,
  `cellsweep_ambient` (the soup profile) on var. Filtering on alpha (the
  reference uses `<= 0.3`) is a reasonable QC step.
- HVG, PCA and everything after were computed on contaminated counts. Redo them
  on `clean_obj`.

## Pipelines

A declarative alternative to the call chain, useful when the same recipe runs
over many groups:

```r
pipe <- sc_pipeline() %>>%
  step_hvg_sc(hvg_no = 2000L) %>>%
  step_pca_sc(no_pcs = 30L) %>>%
  step_harmony_sc(batch_column = "sample_id") %>>%
  step_neighbours_sc() %>>%
  step_clusters_sc(name = "leiden_clusters")

obj <- apply_pipeline(pipe, obj)
per_group <- apply_pipeline_per_group(pipe, obj, group_col = "sample_id")
```

Nine steps: `step_hvg_sc`, `step_pca_sc` (takes `residuals`),
`step_neighbours_sc`, `step_clusters_sc`, `step_harmony_sc` (Harmony v2),
`step_harmony_v1_sc`, `step_bbknn_sc`, `step_fast_mnn_sc`, `step_metacells_sc`
(`method = "bootstrapped" | "seacells" | "supercells" | "metacells2"`).
Pipelines run on `SingleCells`, `SingleCellsSubset` and
`SingleCellsMultiModal`.

A misspelt or missing step argument errors when the step is built, not halfway
through the run. A step that returns `NULL` stops the pipeline.

`apply_pipeline()` runs `validate_pipeline()` up front. Be clear on what that
buys you: it checks **class dispatch**, that each step has a method for whatever
the previous step returns, and names the offending step if not. It does **not**
check step ordering, so an HVG-after-PCA pipeline validates fine and then hits
the silent no-op described above. Get the order right yourself.

Pipelines are inert until applied. Inspect one with `print(pipe)` or
`pipe$steps`.

## Subsets

For sub-clustering a cell type without touching the parent:

```r
sub <- SingleCellsSubset(obj, grouping_column = "cell_type", group = "T cells")
```

It shares the parent's count pointer (no copy) and keeps indices in the
**parent's** index space, so no translation is needed. It gets a fresh empty
cache and **deliberately drops the parent's HVG**, because highly variable genes
within one cell type are not the same set. So the chain restarts at
`find_hvg_sc()`. The HVG statistics land in the subset's own var table; the
parent's DuckDB isn't touched. `aucell_sc()`, `vision_sc()`,
`vision_w_autocor_sc()`, `hotspot_autocor_sc()` and `hotspot_gene_cor_sc()`
work on subsets too.

Push labels back up with `merge_subset_obs()`.

## Writing out

`save_sc_exp_to_disk()` persists the in-memory cache (`type = "qs2"` is faster
and needs the `qs2` package). `merge_sc_experiments()` combines objects.
`save_h5ad(obj, h5_path)` writes a whole `SingleCells` object to a
spec-compliant h5ad for ScanPy: kept cells only, counts streamed, obs/var plus
the cached PCA, embeddings and neighbour graph. `X` holds the normalised counts
and `layers["counts"]` the raw ones; `assay = "raw"` puts the raw counts in `X`,
`layers` picks other layers. `varm/PCs` sits on the genes the PCA ran on, even if
the HVGs changed since, and is only written alongside `X_pca`. `save_zarr()`
writes the same as an AnnData Zarr store; both take `genes` for a subset.
`write_h5ad_sc()`, `write_h5ad_sc_dense()`,
`write_tenx_h5_sc()` and `write_cellranger_output()` export raw matrices to the
usual interchange formats.

## Minimal working example

No downloads, runs in seconds.

```r
library(bixverse)

dir_sc <- file.path(tempdir(), "bixverse_mwe")
dir.create(dir_sc, showWarnings = FALSE)

syn <- generate_single_cell_test_data(
  syn_data_params = params_sc_synthetic_data(n_cells = 1000L, n_genes = 100L),
  seed = 42L
)

obj <- load_r_data(
  object = SingleCells(dir_data = dir_sc),
  counts = syn$counts,   # dgRMatrix, cells x genes
  obs = syn$obs,
  var = syn$var,
  sc_qc_param = params_sc_min_quality(
    min_unique_genes = 45L, min_lib_size = 300L, min_cells = 500L
  )
)

obj <- find_hvg_sc(obj, hvg_no = 30L)
obj <- calculate_pca_sc(obj, no_pcs = 10L)
obj <- find_neighbours_sc(
  obj,
  neighbours_params = params_sc_neighbours(knn = list(knn_method = "exhaustive"))
)
obj <- find_clusters_sc(obj, res = 1, name = "clusters")

markers <- find_all_markers_sc(obj, column_of_interest = "clusters")

unlink(dir_sc, recursive = TRUE, force = TRUE)
```

For real data without a download of your own: `download_pbmc3k()`,
`download_pbmc8k()`, `download_pbmc_batches()`, `download_cd34_data()`,
`download_marrow_cd34()`, `download_demuxlet_pbmc()`,
`download_pbmc_totalseq_data()`.
