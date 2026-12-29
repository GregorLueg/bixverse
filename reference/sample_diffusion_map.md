# Sample coordinates from landmark densities

The second half of scSLIDE: chi-squared residuals of the landmark x
sample counts, scaled per landmark (centred, unit variance, clipped at
`scale_max`, constant landmarks dropped), then a diffusion map over the
samples with cosine distance.

## Usage

``` r
sample_diffusion_map(
  x,
  dm_params = params_sample_dm(),
  seed = 42L,
  .verbose = FALSE
)
```

## Arguments

- x:

  `ScSlideRes` class, from
  [`run_scslide_sc()`](https://bixverse.github.io/bixverse/reference/run_scslide_sc.md)
  or
  [`scslide_landmark_counts_sc()`](https://bixverse.github.io/bixverse/reference/scslide_landmark_counts_sc.md).

- dm_params:

  List. Output of
  [`params_sample_dm()`](https://bixverse.github.io/bixverse/reference/params_sample_dm.md).
  `k` is lowered to the number of samples minus one and `n_dcs` to the
  number of samples minus two if they do not fit, with a warning.

- seed:

  Integer. For reproducibility.

- .verbose:

  Boolean or integer. Controls verbosity and returns run times. `FALSE`
  -\> quiet, `TRUE` or `1L` -\> normal verbosity, `2L` -\> detailed
  verbosity.

## Value

A `SampleDiffusionRes` S3 object with:

- dcs - data.table with `sample`, the phenotype columns and `DC_1` to
  `DC_n`.

- residuals - Numeric matrix of landmarks x samples with the chi-squared
  residuals, before scaling.

- params - List with the parameters used.

## Details

Seurat runs destiny on `1 - Pearson` with a complete graph instead, so
the components agree with it up to sign and scale, not exactly.

## References

Coifman and Lafon, Appl Comput Harmon Anal, 2006; Jiang, et al., Cell,
2026.

## Examples

``` r
sc <- demo_single_cells()
sc[["sample_id"]] <- rep_len(sprintf("sample_%i", 1:8), nrow(sc))
res <- scslide_landmark_counts_sc(
  sc,
  sample_id_col = "sample_id",
  landmarks = get_cell_names(sc, filtered = TRUE)[1:50],
  embd_two = "pca",
  scslide_params = params_scslide(knn_range = 30L)
)
dm <- sample_diffusion_map(
  res,
  dm_params = params_sample_dm(n_dcs = 2L, k = 4L)
)
dm$dcs
#>      sample         DC_1          DC_2
#>      <char>        <num>         <num>
#> 1: sample_1 -0.114704715 -0.0096836396
#> 2: sample_2  0.214067453 -0.0634321707
#> 3: sample_3 -0.190555805 -0.0507621555
#> 4: sample_4 -0.284354256  0.0190876821
#> 5: sample_5  0.008698063  0.0739305685
#> 6: sample_6  0.214046869  0.0338750373
#> 7: sample_7  0.311736531 -0.0028197797
#> 8: sample_8 -0.200921060 -0.0003175674

unlink(sc@dir_data, recursive = TRUE, force = TRUE)
```
