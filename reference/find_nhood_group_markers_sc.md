# Find the markers of a neighbourhood group

miloR's `findNhoodGroupMarkers()`. Within each sample, the cells that
only `group` holds are summed against those of `baseline`, or of all
other groups, and edgeR's quasi-likelihood test runs with a fixed effect
per sample. That absorbs anything that varies between samples. Cells in
more than one group sit on neither side, and only samples with cells on
both sides count.

The groups came from differential abundance on the same data, so treat
the p-values as exploratory.

## Usage

``` r
find_nhood_group_markers_sc(
  object,
  milo_res,
  group,
  baseline = NULL,
  gene_ids = NULL,
  edger_params = params_edger_ql(),
  .verbose = TRUE
)
```

## Arguments

- object:

  `SingleCells` class. The one `milo_res` was built on.

- milo_res:

  `miloR` object after
  [`group_nhoods()`](https://bixverse.github.io/bixverse/reference/group_nhoods.md).

- group:

  Integer. The `NhoodGroup` to test.

- baseline:

  Optional integer. The `NhoodGroup` to test against. `NULL` pools all
  other groups.

- gene_ids:

  Optional character vector. The genes to test, which are also what the
  library sizes are taken over. `NULL` for all.

- edger_params:

  A list, see
  [`params_edger_ql()`](https://bixverse.github.io/bixverse/reference/params_edger_ql.md).

- .verbose:

  Boolean or integer. Controls verbosity and returns run times. `FALSE`
  -\> quiet, `TRUE` or `1L` -\> normal verbosity, `2L` -\> detailed
  verbosity.

## Value

A data.table with `gene_id`, `log_fc` (positive favours `group`),
`log_cpm`, `f_stat`, `p_value` and `fdr`.

## References

Dann, et al., Nat Biotechnol, 2022

## Examples

``` r
# markers of the first neighbourhood group
sc <- demo_single_cells(
  syn_data_params = params_sc_synthetic_data(
    n_cells = 500L,
    n_genes = 50L,
    n_samples = 6L,
    sample_bias = "very_uneven"
  )
)
design_df <- data.frame(
  grp = rep(c("a", "b"), each = 3),
  row.names = sprintf("sample_%i", 1:6)
)
milo <- get_miloR_abundances_sc(
  sc,
  sample_id_col = "sample_id",
  miloR_params = params_sc_miloR(k_refine = 10L),
  .verbose = FALSE
)
milo <- test_nhoods(milo, design = ~grp, design_df = design_df)
milo <- group_nhoods(milo)
res <- find_nhood_group_markers_sc(sc, milo, group = 1L, .verbose = FALSE)
head(res)
#>    gene_id   log_fc  log_cpm   f_stat      p_value          fdr
#>     <char>    <num>    <num>    <num>        <num>        <num>
#> 1: gene_01 3.700480 15.54741 20.81724 5.481586e-05 0.0002017939
#> 2: gene_02 3.402185 15.32176 21.21649 4.787743e-05 0.0001994893
#> 3: gene_03 3.525303 15.32942 17.57236 1.660555e-04 0.0005263817
#> 4: gene_04 3.338476 14.89857 21.23389 4.771740e-05 0.0001994893
#> 5: gene_05 3.355179 13.98331 17.44081 1.684422e-04 0.0005263817
#> 6: gene_06 3.179587 15.02781 20.72511 5.650229e-05 0.0002017939

unlink(sc@dir_data, recursive = TRUE, force = TRUE)
```
