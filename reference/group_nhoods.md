# Group differentially abundant neighbourhoods

miloR's `groupNhoods()`. Neighbourhoods with a spatial FDR below
`da_fdr` and a non-zero fold change are linked when they share at least
`min_overlap` cells and change in the same direction. Seeded Louvain
splits that graph. A significant neighbourhood without any link is a
group of its own, the rest stay unassigned and cannot bridge two groups.

## Usage

``` r
group_nhoods(
  x,
  da_fdr = 0.1,
  min_overlap = 1L,
  max_lfc_delta = NULL,
  seed = 42L
)

# S3 method for class 'miloR'
group_nhoods(
  x,
  da_fdr = 0.1,
  min_overlap = 1L,
  max_lfc_delta = NULL,
  seed = 42L
)
```

## Arguments

- x:

  `miloR` object after
  [`test_nhoods()`](https://bixverse.github.io/bixverse/reference/test_nhoods.md).

- da_fdr:

  Numeric. Spatial FDR cut-off, exclusive.

- min_overlap:

  Integer. Cells two neighbourhoods need to share for a link.

- max_lfc_delta:

  Optional numeric. Largest absolute difference in log fold change along
  a link. `NULL` for no limit.

- seed:

  Integer. Seed for the Louvain clustering.

## Value

The `miloR` object with an integer `NhoodGroup` column in its
differential abundance results, `NA` where a neighbourhood is
unassigned.

## References

Dann, et al., Nat Biotechnol, 2022

## Examples

``` r
# communities of neighbourhoods that change together
sc <- demo_single_cells(
  syn_data_params = params_sc_synthetic_data(
    n_cells = 500L,
    n_genes = 50L,
    n_samples = 6L,
    sample_bias = "very_uneven"
  )
)
milo <- get_miloR_abundances_sc(
  sc,
  sample_id_col = "sample_id",
  miloR_params = params_sc_miloR(k_refine = 10L),
  .verbose = FALSE
)
design_df <- data.frame(
  grp = rep(c("a", "b"), each = 3),
  row.names = sprintf("sample_%i", 1:6)
)
milo <- test_nhoods(milo, design = ~grp, design_df = design_df)
milo <- group_nhoods(milo)
table(get_differential_abundance_res(milo)$NhoodGroup, useNA = "ifany")
#> 
#>    1    2 <NA> 
#>   26   18   39 

unlink(sc@dir_data, recursive = TRUE, force = TRUE)
```
