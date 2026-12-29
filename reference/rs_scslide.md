# Landmark densities per sample

**\[experimental\]** Sketches the samples, fits a PLS against the
phenotype, draws landmark cells and counts each cell against its nearest
landmarks.

## Usage

``` r
rs_scslide(
  f_path,
  cells_to_keep,
  samples,
  y_sample,
  cell_types,
  hvg,
  embd,
  scslide_params,
  seed,
  verbose
)
```

## Arguments

- f_path:

  String. Path to the `counts_cells.bin` file.

- cells_to_keep:

  Integer. The cells to use (0-indexed!).

- samples:

  Integer. Sample per cell (0-indexed!).

- y_sample:

  Numeric matrix of samples x phenotype columns.

- cell_types:

  Optional integer. Cell type per cell (0-indexed!).

- hvg:

  Integer. The highly variable genes (0-indexed!).

- embd:

  Numeric matrix. The cell embedding.

- scslide_params:

  List. See
  [`params_scslide()`](https://bixverse.github.io/bixverse/reference/params_scslide.md).

- seed:

  Integer. Seed.

- verbose:

  Boolean. Controls verbosity.

## Value

A list with `landmarks` (positions into the cells), `counts` (landmarks
x samples), `cell_landmarks` (cells x k_count), `pls_embedding`,
`sample_folds`, `training_cells` and `pls_genes` (one vector per fold).
All indices are 0-indexed.

## References

Jiang, et al., Cell, 2026
