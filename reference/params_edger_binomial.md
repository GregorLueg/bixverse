# Wrapper function for parameters for the edgeR quasi-binomial test

Parameters for edgeR 5.0's `binQLFit()` and `binQLFTest()`, implemented
in Rust via the `edge-rs` crate, as used by
[`test_proportions_sc()`](https://bixverse.github.io/bixverse/reference/test_proportions_sc.md).

## Usage

``` r
params_edger_binomial(lor = 0, upshot = TRUE, robust = TRUE, prior_count = 1)
```

## Arguments

- lor:

  Numeric. Log2 odds ratio threshold to test against. `0` is the usual
  test against no change. Defaults to `0.0`.

- upshot:

  Boolean. Under a threshold, use UPSHOT (edgeR's default) rather than
  TREAT. Ignored when `lor = 0`. Defaults to `TRUE`.

- robust:

  Boolean. Robust empirical Bayes squeezing. Defaults to `TRUE`.

- prior_count:

  Numeric. Shrinks the reported log odds ratios. The test does not see
  it. Defaults to `1.0`.

## Value

A named list with the following elements:

- lor - Numeric. Log2 odds ratio threshold to test against. `0` is the
  usual test against no change. Defaults to `0.0`.

- upshot - Boolean. Under a threshold, use UPSHOT (edgeR's default)
  rather than TREAT. Ignored when `lor = 0`. Defaults to `TRUE`.

- robust - Boolean. Robust empirical Bayes squeezing. Defaults to
  `TRUE`.

- prior_count - Numeric. Shrinks the reported log odds ratios. The test
  does not see it. Defaults to `1.0`.

## References

McCarthy and Smyth, Bioinformatics, 2009
