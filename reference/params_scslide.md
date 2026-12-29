# Wrapper function for the scSLIDE parameters

Parameters of
[`run_scslide_sc()`](https://bixverse.github.io/bixverse/reference/run_scslide_sc.md).
The defaults follow Seurat's `PrepareSampleObject()`, bar `n_comp`,
which takes the 20 of its vignette.

## Usage

``` r
params_scslide(
  n_cells_per_donor = 1000L,
  n_landmarks = 2000L,
  n_comp = 20L,
  add_cor_genes = TRUE,
  cor_top_prop = 0.01,
  cor_min_pct = 0.1,
  cor_min_cells = 100L,
  scale_max = 10,
  n_folds = 1L,
  wnn_k = 20L,
  knn_range = 200L,
  sigma_k = 20L,
  modality_weights = c(0.5, 0.5),
  k_count = 5L,
  leverage_n_sketch = 5000L,
  leverage_eps = 0.5,
  knn = list()
)
```

## Arguments

- n_cells_per_donor:

  Integer. Training sketch, cells drawn uniformly per sample. Defaults
  to `1000L`.

- n_landmarks:

  Integer. Landmark cells drawn from the sketch by leverage score.
  Defaults to `2000L`.

- n_comp:

  Integer. PLS components. Defaults to `20L`.

- add_cor_genes:

  Boolean. Add the genes most correlated with the phenotype per cell
  type to the HVGs (Seurat's `QuickCorTest()`). Defaults to `TRUE`.

- cor_top_prop:

  Numeric. Share of the eligible genes kept per cell type and phenotype
  column. Defaults to `0.01`.

- cor_min_pct:

  Numeric. A gene is eligible in a cell type when it is non-zero in this
  share of its cells. Defaults to `0.1`.

- cor_min_cells:

  Integer. Cell types with fewer training cells are skipped. Defaults to
  `100L`.

- scale_max:

  Numeric. Upper clip of the z-scores, in the PLS fit and in the
  projection of every cell. Defaults to `10.0`.

- n_folds:

  Integer. Sample folds for cross-fitting the PLS. `1L` fits once on all
  samples, as the reference does. Above 1 every sample is embedded by a
  model, gene selection included, that never saw it. Defaults to `1L`.

- wnn_k:

  Integer. Landmark neighbours the WNN keeps per cell. At most
  `knn_range`. Defaults to `20L`.

- knn_range:

  Integer. Landmark candidates per cell and modality. Defaults to
  `200L`.

- sigma_k:

  Integer. Self kNN size, self included, for the WNN bandwidths.
  Defaults to `20L`.

- modality_weights:

  Numeric vector. Fixed weights of the cell embedding and the PLS.
  Defaults to `c(0.5, 0.5)`.

- k_count:

  Integer. Landmarks each cell is counted against. At most `wnn_k` and
  `n_landmarks`. Defaults to `5L`.

- leverage_n_sketch:

  Integer. CountSketch rows of the leverage scores. Defaults to `5000L`.

- leverage_eps:

  Numeric. Johnson-Lindenstrauss distortion of the leverage scores.
  Defaults to `0.5`.

- knn:

  List. Optional overrides for the two self kNN searches. See
  [`params_knn_defaults()`](https://bixverse.github.io/bixverse/reference/params_knn_defaults.md)
  for available parameters. `k` and `ann_dist` are ignored: `sigma_k`
  sets the former and the distance is Euclidean on the L2-normalised
  embeddings. See
  [`params_knn_defaults()`](https://bixverse.github.io/bixverse/reference/params_knn_defaults.md)
  for the available elements. Unknown elements are an error. Defaults to
  [`list()`](https://rdrr.io/r/base/list.html).

## Value

A named list with the following elements:

- n_cells_per_donor - Integer. Training sketch, cells drawn uniformly
  per sample. Defaults to `1000L`.

- n_landmarks - Integer. Landmark cells drawn from the sketch by
  leverage score. Defaults to `2000L`.

- n_comp - Integer. PLS components. Defaults to `20L`.

- add_cor_genes - Boolean. Add the genes most correlated with the
  phenotype per cell type to the HVGs (Seurat's `QuickCorTest()`).
  Defaults to `TRUE`.

- cor_top_prop - Numeric. Share of the eligible genes kept per cell type
  and phenotype column. Defaults to `0.01`.

- cor_min_pct - Numeric. A gene is eligible in a cell type when it is
  non-zero in this share of its cells. Defaults to `0.1`.

- cor_min_cells - Integer. Cell types with fewer training cells are
  skipped. Defaults to `100L`.

- scale_max - Numeric. Upper clip of the z-scores, in the PLS fit and in
  the projection of every cell. Defaults to `10.0`.

- n_folds - Integer. Sample folds for cross-fitting the PLS. `1L` fits
  once on all samples, as the reference does. Above 1 every sample is
  embedded by a model, gene selection included, that never saw it.
  Defaults to `1L`.

- wnn_k - Integer. Landmark neighbours the WNN keeps per cell. At most
  `knn_range`. Defaults to `20L`.

- knn_range - Integer. Landmark candidates per cell and modality.
  Defaults to `200L`.

- sigma_k - Integer. Self kNN size, self included, for the WNN
  bandwidths. Defaults to `20L`.

- modality_weights - Numeric vector. Fixed weights of the cell embedding
  and the PLS. Defaults to `c(0.5, 0.5)`.

- k_count - Integer. Landmarks each cell is counted against. At most
  `wnn_k` and `n_landmarks`. Defaults to `5L`.

- leverage_n_sketch - Integer. CountSketch rows of the leverage scores.
  Defaults to `5000L`.

- leverage_eps - Numeric. Johnson-Lindenstrauss distortion of the
  leverage scores. Defaults to `0.5`.

- The elements of
  [`params_knn_defaults()`](https://bixverse.github.io/bixverse/reference/params_knn_defaults.md),
  overridden by `knn`, spliced in at this position.

## References

Jiang, et al., Cell, 2026.
