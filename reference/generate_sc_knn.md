# Generate a new SingleCellNearestNeighbour from data

Generate a new SingleCellNearestNeighbour from data

## Usage

``` r
generate_sc_knn(
  data,
  neighbours_params = params_sc_neighbours(),
  seed = 42L,
  .validate_index = FALSE,
  .verbose = TRUE
)
```

## Arguments

- data:

  Numerical matrix. Samplex x features. The embedding matrix from which
  to generate the kNN data.

- neighbours_params:

  List. Output of
  [`params_sc_neighbours()`](https://bixverse.github.io/bixverse/reference/params_sc_neighbours.md).
  A list with the following items:

  - knn_sym, snn_similarity, pruning, rescue, local_connectivity,
    mix_ratio, binary - How the kNN becomes a graph, see
    [`params_knn_graph_defaults()`](https://bixverse.github.io/bixverse/reference/params_knn_graph_defaults.md).
    Not used for this function.

  - knn - List of kNN parameters. See
    [`params_knn_defaults()`](https://bixverse.github.io/bixverse/reference/params_knn_defaults.md)
    for available parameters and their defaults.

- seed:

  Integer. Random seed for reproducibility.

- .validate_index:

  Boolean. Shall an exhaustive search against a subset of cells be run
  to validate the approximate nearest neighbour index.

- .verbose:

  Boolean or integer. Controls verbosity and returns run times. `FALSE`
  -\> quiet, `TRUE` or `1L` -\> normal verbosity, `2L` -\> detailed
  verbosity.

## Value

The `SingleCellNearestNeighbour` for downstream usage.

## Examples

``` r
# kNN over a random embedding; the rows have to carry cell names
set.seed(42L)
embd <- matrix(rnorm(500 * 10), nrow = 500)
rownames(embd) <- sprintf("cell_%03d", 1:500)
knn <- generate_sc_knn(embd, .verbose = FALSE)
dim(get_knn_mat(knn))
#> [1] 500  15
```
