# Test cell population proportions between samples

edgeR's quasi-binomial test: per sample, the cells of each population
out of all its cells, with the samples as replicates. Nothing is
normalised, the totals are the binomial weights. Proportions are
compositional: when one population grows the others shrink, so a hit is
relative to the total of the sample.

## Usage

``` r
test_proportions_sc(
  object,
  sample_col,
  group_col,
  design,
  design_df = NULL,
  denominator_col = NULL,
  coef = NULL,
  contrast = NULL,
  binomial_params = params_edger_binomial()
)
```

## Arguments

- object:

  `SingleCells` or `SingleCellsSubset` class.

- sample_col:

  String. The obs column with the sample per cell.

- group_col:

  String. The obs column with the population per cell.

- design:

  Formula for the experimental design, e.g. `~ grps`.

- design_df:

  Optional data.frame. One row per sample, with the sample names as
  rownames. `NULL` takes the design columns from the obs table, where
  they have to be constant within a sample.

- denominator_col:

  Optional string. Column with the total per sample, e.g. all cells
  before QC. Looked up in `design_df` first, then in the obs table.
  `NULL` uses the cells counted.

- coef:

  Optional integer or character. See
  [`run_edger_ql()`](https://bixverse.github.io/bixverse/reference/run_edger_ql.md).

- contrast:

  Optional numeric vector or matrix. See
  [`run_edger_ql()`](https://bixverse.github.io/bixverse/reference/run_edger_ql.md).

- binomial_params:

  A list, see
  [`params_edger_binomial()`](https://bixverse.github.io/bixverse/reference/params_edger_binomial.md).
  The list has the following parameters:

  - lor - Numeric. Log2 odds ratio threshold to test against.

  - upshot - Boolean. UPSHOT rather than TREAT under a threshold.

  - robust - Boolean. Robust empirical Bayes squeezing.

  - prior_count - Numeric. Shrinks the reported log odds ratios.

## Value

A data.table with one row per population: `group`, `log_or` (log2 odds
ratio, or `log_or_1`, `log_or_2`, ... if several coefficients are
tested), `prop` (the pooled proportion), `f_stat`, `p_value` and `fdr`.

## References

McCarthy and Smyth, Bioinformatics, 2009

## Examples

``` r
# cell type proportions between two groups of samples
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
test_proportions_sc(
  sc,
  sample_col = "sample_id",
  group_col = "cell_grp",
  design = ~grp,
  design_df = design_df
)
#>          group     log_or  prop     f_stat    p_value        fdr
#>         <char>      <num> <num>      <num>      <num>      <num>
#> 1: cell_type_1 -5.5384427 0.334 6.70145705 0.02371389 0.05294817
#> 2: cell_type_2  0.2310007 0.334 0.02083469 0.88762602 0.88762602
#> 3: cell_type_3  4.5678698 0.332 5.62446566 0.03529878 0.05294817

unlink(sc@dir_data, recursive = TRUE, force = TRUE)
```
