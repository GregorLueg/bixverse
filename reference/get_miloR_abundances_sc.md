# Generate an miloR abundance object for differential abundance testing

This function implements the miloR differential abundance testing on top
of the kNN graph. The general idea of the approach is to use the kNN
graph generated from the single cell data, generate representative
neighbourhoods and calculate differential abundances within these
neighbourhoods. For further details on the method, please refer to Dann,
et al. This function will take a `SingleCells` class, run the
neighbourhood detection, count the occurrences of a sample and return a
`sc_miloR` class for subsequent differential abundance testing and
further annotations.

## Usage

``` r
get_miloR_abundances_sc(
  object,
  sample_id_col,
  embd_to_use = "pca",
  no_embd_to_use = NULL,
  miloR_params = params_sc_miloR(),
  order = c("first", "second"),
  seed = 42L,
  .verbose = TRUE
)
```

## Arguments

- object:

  `SingleCells` class.

- sample_id_col:

  Character. The column in the obs table representing the sample
  identifier to count.

- embd_to_use:

  Character. The embedding to use for the refinement procedure. Please
  use the same here as you used to generate the neighbours! Defaults to
  `"pca"`.

- no_embd_to_use:

  Optional integer. If you only want to use a subset of the embedding.

- miloR_params:

  A list, please see
  [`params_sc_miloR()`](https://bixverse.github.io/bixverse/reference/params_sc_miloR.md).
  The list has the following parameters:

  - prop - Numeric. Proportion of cells to sample as neighbourhood
    indices. Must be in (0,1).

  - k_refine - Integer. Number of neighbours to use for refinement.

  - refinement_strategy - String. Strategy for refining sampled indices.
    One of `c("approximate", "bruteforce", "index")`.

  - index_type - String. Type of kNN index to use. One of
    `c("nndescent", "hnsw", "annoy", "exhaustive")`.

  - knn - List of kNN parameters. See
    [`params_knn_defaults()`](https://bixverse.github.io/bixverse/reference/params_knn_defaults.md)
    for available parameters and their defaults.

- order:

  String. One of `c("first", "second")`. `"first"` is Milo: an index
  cell and its neighbours. `"second"` is MiloDE: every cell within two
  edges of the index cell. Bigger and more overlapping neighbourhoods,
  so more cells per sample for
  [`de_nhoods_sc()`](https://bixverse.github.io/bixverse/reference/de_nhoods_sc.md).
  The index cells are the same.

- seed:

  Integer. Seed for reproducibility

- .verbose:

  Boolean or integer. Controls verbosity and returns run times. `FALSE`
  -\> quiet, `TRUE` or `1L` -\> normal verbosity, `2L` -\> detailed
  verbosity.

## Value

A `miloR` class with the following elements:

- nhoods - Sparse matrix of cells x neighbourhoods.

- sample_counts - Matrix of neighbourhoods x samples with the cell
  counts per neighbourhood and sample.

- spatial_dist - Numeric. The kth nearest neighbour distance per
  neighbourhood index cell.

- nhood_overlap - The overlap between the neighbourhoods.

- cell_idx - Integer. 0-indexed store position of each cell.

- sample_codes - Integer. 0-indexed sample of each cell.

- params - List. The parameters used, plus the embedding and the index
  cells.

## References

Dann, et al., Nat Biotechnol, 2022; Missarova, et al., Genome Biol, 2024

## Examples

``` r
# neighbourhood counts across six synthetic samples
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
  .verbose = FALSE
)
dim(milo$sample_counts)
#> [1] 83  6

unlink(sc@dir_data, recursive = TRUE, force = TRUE)
```
