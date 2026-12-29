# Find a redundancy-free subset of the neighbourhoods

A greedy set cover: each round keeps the neighbourhood covering the most
still uncovered cells, ties to the lowest index, until every cell in a
neighbourhood is covered. MiloDE thins its neighbourhoods this way, so
that no fit is spent on cells another one already has. The tie handling
differs from RcppGreedySetCover, so tied inputs can keep a different
cover.

## Usage

``` r
filter_nhoods(x)

# S3 method for class 'miloR'
filter_nhoods(x)
```

## Arguments

- x:

  `miloR` object.

## Value

Integer. The `Nhood` indices to keep, ascending. Pass them to
[`de_nhoods_sc()`](https://bixverse.github.io/bixverse/reference/de_nhoods_sc.md).

## References

Missarova, et al., Genome Biol, 2024

## Examples

``` r
# how many neighbourhoods are needed to cover all the cells
sc <- demo_single_cells(
  syn_data_params = params_sc_synthetic_data(
    n_cells = 500L,
    n_genes = 50L,
    n_samples = 6L,
    sample_bias = "even"
  )
)
milo <- get_miloR_abundances_sc(
  sc,
  sample_id_col = "sample_id",
  miloR_params = params_sc_miloR(k_refine = 10L),
  order = "second",
  .verbose = FALSE
)
length(filter_nhoods(milo))
#> [1] 6
ncol(milo$nhoods)
#> [1] 83

unlink(sc@dir_data, recursive = TRUE, force = TRUE)
```
