# Run MiloDE differential expression within each neighbourhood

For every neighbourhood the cells are summed per sample, samples with
fewer than `min_cells_per_sample` cells are dropped, and edgeR's
quasi-likelihood test runs on what is left. Every gene gets an FDR
within its neighbourhood and a spatial FDR over the neighbourhoods that
tested it.

Build the neighbourhoods with `order = "second"` and thin them with
[`filter_nhoods()`](https://bixverse.github.io/bixverse/reference/filter_nhoods.md)
first, as MiloDE does. The fits run one neighbourhood at a time, so hand
over `gene_ids` on large data.

## Usage

``` r
de_nhoods_sc(
  object,
  milo_res,
  design,
  design_df,
  nhoods = NULL,
  coef = NULL,
  contrast = NULL,
  gene_ids = NULL,
  min_cells_per_sample = 3L,
  min_count = 3,
  edger_params = params_edger_ql(robust = TRUE)
)
```

## Arguments

- object:

  `SingleCells` class. The one `milo_res` was built on.

- milo_res:

  `miloR` object, see
  [`get_miloR_abundances_sc()`](https://bixverse.github.io/bixverse/reference/get_miloR_abundances_sc.md).

- design:

  Formula for the experimental design, e.g. `~ grps`.

- design_df:

  data.frame. One row per sample, with the sample names as rownames.

- nhoods:

  Optional integer. The `Nhood` indices to test, e.g. from
  [`filter_nhoods()`](https://bixverse.github.io/bixverse/reference/filter_nhoods.md).
  `NULL` for all.

- coef:

  Optional integer or character. See
  [`run_edger_ql()`](https://bixverse.github.io/bixverse/reference/run_edger_ql.md).

- contrast:

  Optional numeric vector or matrix. See
  [`run_edger_ql()`](https://bixverse.github.io/bixverse/reference/run_edger_ql.md).

- gene_ids:

  Optional character vector. The genes to test, which are also what the
  library sizes are taken over. `NULL` for all.

- min_cells_per_sample:

  Integer. Cells a sample needs in a neighbourhood to stay in its fit.

- min_count:

  Numeric. Minimum count for `filterByExpr()`, which treats every sample
  as its own group here. `0` turns the filter off.

- edger_params:

  A list, see
  [`params_edger_ql()`](https://bixverse.github.io/bixverse/reference/params_edger_ql.md).
  Its `filter` and `min_mean` apply on top of `min_count`.

## Value

A list with two data.tables:

- results - One row per neighbourhood and tested gene, with `Nhood`,
  `gene_id`, `logFC`, `F`, `PValue`, `FDR` and `SpatialFDR`.

- nhoods - One row per requested neighbourhood, with `Nhood`, `status`
  and `n_samples`. `status` says why a neighbourhood has no results: one
  of
  `c("tested", "empty", "insufficient_samples", "rank_deficient", "zero_library", "no_genes")`.

## References

Missarova, et al., Genome Biol, 2024

## Examples

``` r
# expression changes in second order neighbourhoods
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
  order = "second",
  .verbose = FALSE
)
res <- de_nhoods_sc(
  sc,
  milo,
  design = ~grp,
  design_df = design_df,
  nhoods = filter_nhoods(milo)
)
head(res$results)
#>    Nhood gene_id      logFC         F     PValue       FDR SpatialFDR
#>    <int>  <char>      <num>     <num>      <num>     <num>      <num>
#> 1:     6 gene_01 -0.8411664 0.5867584 0.44457846 0.6791346 0.44457846
#> 2:     6 gene_02 -0.5849728 0.2911299 0.59009755 0.7094053 0.59009755
#> 3:     6 gene_03 -0.7268986 0.4477206 0.50419105 0.7094053 0.50419105
#> 4:     6 gene_04 -0.5959869 0.3267134 0.56824263 0.7094053 0.56824263
#> 5:     6 gene_05 -1.9129183 3.6981313 0.05589374 0.2572291 0.09441822
#> 6:     6 gene_06 -0.4184933 0.1611419 0.68853599 0.8006232 0.68853599
res$nhoods
#>    Nhood status n_samples
#>    <int> <char>     <int>
#> 1:     6 tested         6
#> 2:     7 tested         5
#> 3:    11 tested         6
#> 4:    13 tested         6
#> 5:    38 tested         6
#> 6:    49 tested         6

unlink(sc@dir_data, recursive = TRUE, force = TRUE)
```
