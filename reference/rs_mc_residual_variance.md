# Residual variance and variable features for meta cells

**\[experimental\]** In-memory version of
[`rs_sc_residual_variance()`](https://bixverse.github.io/bixverse/reference/rs_sc_residual_variance.md).

## Usage

``` r
rs_mc_residual_variance(sparse_data, residual_fit, n_hvg, verbose)
```

## Arguments

- sparse_data:

  List. The meta cell counts, see
  [`mc_counts_to_list()`](https://bixverse.github.io/bixverse/reference/mc_counts_to_list.md).

- residual_fit:

  List. A fit from
  [`rs_mc_fit_residuals()`](https://bixverse.github.io/bixverse/reference/rs_mc_fit_residuals.md).

- n_hvg:

  Integer. Variable features to take from each group.

- verbose:

  Integer. `0L` - quiet; `1L` - normal verbosity; `2L` - detailed
  verbosity.

## Value

A list with the following items

- genes - The gene indices the variances are indexed by. (0-indexed!)

- variance - Matrix of residual variance, genes by groups.

- hvg - The selected gene indices, ascending. (0-indexed!)
