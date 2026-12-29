# Landmark densities per sample from two embeddings

**\[experimental\]** The counting step of
[`rs_scslide()`](https://bixverse.github.io/bixverse/reference/rs_scslide.md)
on its own.

## Usage

``` r
rs_scslide_landmark_counts(
  embd_one,
  embd_two,
  landmarks,
  samples,
  n_samples,
  scslide_params,
  seed
)
```

## Arguments

- embd_one:

  Numeric matrix. First modality, cells x dimensions.

- embd_two:

  Numeric matrix. Second modality, cells x dimensions.

- landmarks:

  Integer. The landmarks as rows (0-indexed!).

- samples:

  Integer. Sample per cell (0-indexed!).

- n_samples:

  Integer. Number of samples.

- scslide_params:

  List. See
  [`params_scslide()`](https://bixverse.github.io/bixverse/reference/params_scslide.md).

- seed:

  Integer. Seed.

## Value

A list with `counts` (landmarks x samples) and `cell_landmarks` (cells x
k_count, 0-indexed).

## References

Jiang, et al., Cell, 2026
