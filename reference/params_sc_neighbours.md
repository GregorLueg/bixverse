# Wrapper function for parameters for neighbour identification in single cell

Wrapper function for parameters for neighbour identification in single
cell

## Usage

``` r
params_sc_neighbours(graph = list(), knn = list())
```

## Arguments

- graph:

  List. Optional overrides for how the kNN is turned into the graph. See
  [`params_knn_graph_defaults()`](https://bixverse.github.io/bixverse/reference/params_knn_graph_defaults.md)
  for available parameters: `knn_sym`, `snn_similarity`, `pruning`,
  `rescue`, `local_connectivity`, `mix_ratio` and `binary`. See
  [`params_knn_graph_defaults()`](https://bixverse.github.io/bixverse/reference/params_knn_graph_defaults.md)
  for the available elements. Unknown elements are an error. Defaults to
  [`list()`](https://rdrr.io/r/base/list.html).

- knn:

  List. Optional overrides for kNN parameters. See
  [`params_knn_defaults()`](https://bixverse.github.io/bixverse/reference/params_knn_defaults.md)
  for available parameters: `k`, `knn_method`, `ann_dist`,
  `search_budget`, `n_trees`, `delta`, `diversify_prob`, `epsilon`, `m`,
  `ef_construction`, `ef_search`, `n_list`, `n_probe`, `pipnn_r` and
  `pipnn_ef_search`. See
  [`params_knn_defaults()`](https://bixverse.github.io/bixverse/reference/params_knn_defaults.md)
  for the available elements. Unknown elements are an error. Defaults to
  [`list()`](https://rdrr.io/r/base/list.html).

## Value

A named list with the following elements:

- The elements of
  [`params_knn_graph_defaults()`](https://bixverse.github.io/bixverse/reference/params_knn_graph_defaults.md),
  overridden by `graph`, spliced in at this position.

- The elements of
  [`params_knn_defaults()`](https://bixverse.github.io/bixverse/reference/params_knn_defaults.md),
  overridden by `knn`, spliced in at this position.
