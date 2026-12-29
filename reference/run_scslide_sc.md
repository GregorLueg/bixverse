# Landmark densities per sample with scSLIDE

The first half of scSLIDE. Sketches `n_cells_per_donor` cells per
sample, fits a PLS of the scaled HVGs (plus the phenotype-correlated
genes per cell type) against the phenotype and projects every cell onto
it. Landmark cells are drawn from the sketch by leverage score, and
every other cell is counted against its `k_count` nearest landmarks
under a fixed-weight WNN over the embedding and the PLS. Hand the result
to
[`sample_diffusion_map()`](https://bixverse.github.io/bixverse/reference/sample_diffusion_map.md).

## Usage

``` r
run_scslide_sc(
  object,
  sample_id_col,
  phenotype,
  cell_type_col = NULL,
  embd_to_use = "pca",
  no_embd_to_use = NULL,
  scslide_params = params_scslide(),
  seed = 42L,
  .verbose = TRUE
)
```

## Arguments

- object:

  `SingleCells` or `SingleCellsSubset` class. Needs the HVGs and the
  embedding.

- sample_id_col:

  String. The obs column with the sample per cell.

- phenotype:

  Character vector. The obs column(s) with a sample-level phenotype,
  constant within a sample. Numeric columns enter as they are, all
  others one-hot.

- cell_type_col:

  Optional string. The obs column with the cell types, for the
  phenotype-correlated genes and the landmark labels. `NULL` treats all
  cells as one group.

- embd_to_use:

  String. The embedding used as the first modality.

- no_embd_to_use:

  Optional integer. Number of embedding dimensions to use. If `NULL`,
  all are used.

- scslide_params:

  List. Output of
  [`params_scslide()`](https://bixverse.github.io/bixverse/reference/params_scslide.md).

- seed:

  Integer. For reproducibility.

- .verbose:

  Boolean. Controls verbosity.

## Value

A `ScSlideRes` S3 object with:

- counts - Numeric matrix of landmarks x samples. The rows are named by
  the landmark cells, which are not counted themselves.

- sample_meta - data.table with `sample` and the phenotype columns.

- cell_landmarks - Integer matrix of cells x `k_count` with the rows of
  `counts` each cell was matched to, best first.

- landmark_labels - Character vector with the cell type per landmark,
  `NULL` without `cell_type_col`.

- pls_embedding - Numeric matrix of cells x components. With
  `n_folds > 1`, each cell's from the model that did not see its sample.

- sample_folds - Integer vector with the fold per sample.

- training_cells - Character vector with the training sketch.

- pls_genes - List with the genes the PLS of each fold was fitted on.

- params - List with the parameters of the run.

## Details

The phenotype is a sample label, so a PLS fitted on all samples
separates them by it partly by construction. Set `n_folds` in
[`params_scslide()`](https://bixverse.github.io/bixverse/reference/params_scslide.md)
above 1 to cross-fit: every sample is then embedded by a model that
never saw it.

## References

Jiang, et al., Cell, 2026.

## Examples

``` r
# landmark densities of six samples against a made-up phenotype
sc <- demo_single_cells(
  syn_data_params = params_sc_synthetic_data(
    n_cells = 600L, n_genes = 50L, n_samples = 6L, sample_bias = "even"
  )
)
sample_no <- as.integer(gsub("\\D", "", unlist(sc[["sample_id"]])))
sc[["condition"]] <- ifelse(sample_no %% 2 == 0, "case", "control")

res <- run_scslide_sc(
  sc,
  sample_id_col = "sample_id",
  phenotype = "condition",
  scslide_params = params_scslide(
    n_cells_per_donor = 50L,
    n_landmarks = 60L,
    n_comp = 3L,
    cor_min_cells = 20L,
    knn_range = 30L,
    leverage_n_sketch = 200L
  ),
  .verbose = FALSE
)
res
#> ScSlideRes: 60 landmarks x 6 samples over 600 cells
#>   Phenotype: condition | PLS folds: 1

unlink(sc@dir_data, recursive = TRUE, force = TRUE)
```
