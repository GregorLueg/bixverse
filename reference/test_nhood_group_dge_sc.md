# Test differential expression within a neighbourhood group

Sums the cells of one neighbourhood group per sample and tests the
design with edgeR's quasi-likelihood chain. Samples without a cell in
the group are dropped. Put blocking terms into the design.

The groups came from differential abundance on the same data, so treat
the p-values as exploratory.

## Usage

``` r
test_nhood_group_dge_sc(
  object,
  milo_res,
  group,
  design,
  design_df,
  coef = NULL,
  contrast = NULL,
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

- design:

  Formula for the experimental design, e.g. `~ grps`.

- design_df:

  data.frame. One row per sample, with the sample names as rownames.

- coef:

  Optional integer or character. See
  [`run_edger_ql()`](https://bixverse.github.io/bixverse/reference/run_edger_ql.md).

- contrast:

  Optional numeric vector or matrix. See
  [`run_edger_ql()`](https://bixverse.github.io/bixverse/reference/run_edger_ql.md).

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

A data.table with `gene_id`, `log_fc`, `log_cpm`, `f_stat`, `p_value`
and `fdr`.

## References

Dann, et al., Nat Biotechnol, 2022

## Examples

``` r
# condition effect within the first neighbourhood group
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
res <- test_nhood_group_dge_sc(
  sc,
  milo,
  group = 1L,
  design = ~grp,
  design_df = design_df,
  .verbose = FALSE
)
head(res)
#>    gene_id     log_fc  log_cpm    f_stat   p_value       fdr
#>     <char>      <num>    <num>     <num>     <num>     <num>
#> 1: gene_01 -0.6604692 16.17031 0.5186805 0.4722459 0.7112933
#> 2: gene_02 -0.4204516 16.00242 0.2095390 0.6476259 0.8751701
#> 3: gene_03 -0.6233123 16.09490 0.4599208 0.4984449 0.7120641
#> 4: gene_04 -0.4934074 15.69140 0.2831183 0.5952552 0.8267433
#> 5: gene_05 -1.2988280 14.64956 1.7599109 0.1861484 0.4230645
#> 6: gene_06 -0.3075164 15.76025 0.1107137 0.7396816 0.8817171

unlink(sc@dir_data, recursive = TRUE, force = TRUE)
```
