# Generate a `SingleCellNearestNeighbour` from a single cell class

This function will generate the kNNs based on a given embedding.
Available algorithms are:

- `kmknn` - An exact kNN search that uses k-means clustering under the
  hood to prune out data points. The default setting.

- `exhaustive` - An exhaustive, flat index. On smaller data sets often
  faster than the approximate nearest neighbour search algorithms.

- `hnsw` - Hierarchical Navigable Small World. A graph-based approximate
  nearest neighbour search algorithm; works well on large data sets. A
  benign race condition during index build makes the build
  non-deterministic. Bigger impact on smaller data sets.

- `nndescent` - Nearest neighbour descent. Borrows from `PyNNDescent`.
  Hands back the graph the descent built, with no index and no query
  pass, and works well on very large data sets.

- `ivf` - Inverted file index. Uses first k-means clustering to identify
  Voronoi cells and only visits the closest ones. Works well on large
  data sets with high dimensionality and when you need to return large
  number of neighbours.

- `annoy` - Approximate nearest neighbours Oh Yeah. Tree-based index,
  used across different R single cell packages (Seurat, SCE). This
  version is purely memory-based.

- `pipnn` - A pruned graph-based index, searched with a beam. The
  low-memory option among the graph-based methods.

## Usage

``` r
generate_knn_sc(
  object,
  embd_to_use = "pca",
  cells_to_use = NULL,
  no_embd_to_use = NULL,
  neighbours_params = params_sc_neighbours(),
  seed = 42L,
  .validate_index = TRUE,
  .verbose = TRUE
)
```

## Arguments

- object:

  `SingleCells` class.

- embd_to_use:

  String. The embedding to use. Whichever you chose, it needs to be part
  of the object.

- cells_to_use:

  String. Optional cell names to include in the generation of the kNN
  graph. If `NULL` all (filtered) cells in the object will be used.

- no_embd_to_use:

  Optional integer. Number of embedding dimensions to use. If `NULL` all
  will be used.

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

  Integer. For reproducibility.

- .validate_index:

  Boolean. Shall an exhaustive search against a subset of cells be run
  to validate the approximate nearest neighbour index.

- .verbose:

  Boolean or integer. Controls verbosity and returns run times. `FALSE`
  -\> quiet, `TRUE` or `1L` -\> normal verbosity, `2L` -\> detailed
  verbosity.

## Value

Initialised `sc_knn` with the kNN data.

## Examples

``` r
# a standalone kNN object off the PCA embedding
sc <- demo_single_cells()
knn <- generate_knn_sc(sc, .validate_index = FALSE, .verbose = FALSE)
dim(get_knn_mat(knn))
#> [1] 500  15

unlink(sc@dir_data, recursive = TRUE, force = TRUE)
```
