# Run the edgeR quasi-binomial chain on pairs of counts

**\[experimental\]** edgeR 5.0's `binQLFit` -\> `binQLFTest`,
implemented in Rust via the `edge-rs` crate. Tests proportions: the
coverage of a pair is the binomial weight, so nothing is normalised.

## Usage

``` r
rs_edger_binomial(successes, failures, design, binomial_params)
```

## Arguments

- successes:

  Numeric matrix. First count of each pair, features x samples.

- failures:

  Numeric matrix. Second count of each pair, same shape.

- design:

  Numeric matrix. The design matrix of samples x coefficients, including
  the intercept.

- binomial_params:

  Named list, see
  [`params_edger_binomial()`](https://bixverse.github.io/bixverse/reference/params_edger_binomial.md),
  plus either `coef` (0-indexed(!)) or `contrast` and `n_contrasts`.

## Value

A list with the following elements

- log_or - Numeric matrix. Log2 odds ratios, features x tested
  coefficients.

- prop - Pooled proportion per feature.

- f_stat - The quasi-likelihood F statistic.

- p_values - Raw p-values.

- fdr - Benjamini-Hochberg adjusted p-values.

## References

McCarthy and Smyth, Bioinformatics, 2009
