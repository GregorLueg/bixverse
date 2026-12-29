# Wrapper function for parameters for VISION with auto-correlation

Wrapper function for parameters for VISION with auto-correlation

## Usage

``` r
params_sc_vision(n_perm = 500L, n_cluster = 5L, knn = list())
```

## Arguments

- n_perm:

  Integer. Number of random gene sets to generate per cluster. Defaults
  to `500L`.

- n_cluster:

  Integer. Number of clusters for the random gene set clustering
  generation. Defaults to `5L`.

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

- n_perm - Integer. Number of random gene sets to generate per cluster.
  Defaults to `500L`.

- n_cluster - Integer. Number of clusters for the random gene set
  clustering generation. Defaults to `5L`.

- The elements of
  [`params_knn_defaults()`](https://bixverse.github.io/bixverse/reference/params_knn_defaults.md),
  overridden by `knn`, spliced in at this position.
