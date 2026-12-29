# Differential abundance statistics in neighbourhood order

Differential abundance statistics in neighbourhood order

## Usage

``` r
.milo_da_stats(x)
```

## Arguments

- x:

  `miloR` object after
  [`test_nhoods()`](https://bixverse.github.io/bixverse/reference/test_nhoods.md).

## Value

A list with `log_fc` and `spatial_fdr`, one entry per neighbourhood and
`NA` where it was not tested.
