# Wrapper function for the BBKNN parameters

Wrapper function for the BBKNN parameters

## Usage

``` r
params_sc_bbknn(
  neighbours_within_batch = 3L,
  set_op_mix_ratio = 1,
  local_connectivity = 1,
  trim = NULL,
  knn = list()
)
```

## Arguments

- neighbours_within_batch:

  Integer. Number of neighbours to consider per batch. Defaults to `3L`.

- set_op_mix_ratio:

  Numeric. Mixing ratio between union (1.0) and intersection (0.0).
  Defaults to `1.0`.

- local_connectivity:

  Numeric. UMAP connectivity computation parameter, how many nearest
  neighbours of each cell are assumed to be fully connected. Defaults to
  `1.0`.

- trim:

  Integer or `NULL`. Trim the neighbours of each cell to these many top
  connectivities. May help with population independence and improve the
  tidiness of clustering. If `NULL`, it defaults to
  `10 * neighbours_within_batch * n_batches`, as in the reference
  implementation. Defaults to `NULL`.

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

- neighbours_within_batch - Integer. Number of neighbours to consider
  per batch. Defaults to `3L`.

- set_op_mix_ratio - Numeric. Mixing ratio between union (1.0) and
  intersection (0.0). Defaults to `1.0`.

- local_connectivity - Numeric. UMAP connectivity computation parameter,
  how many nearest neighbours of each cell are assumed to be fully
  connected. Defaults to `1.0`.

- trim - Integer or `NULL`. Trim the neighbours of each cell to these
  many top connectivities. May help with population independence and
  improve the tidiness of clustering. If `NULL`, it defaults to
  `10 * neighbours_within_batch * n_batches`, as in the reference
  implementation. Defaults to `NULL`.

- The elements of
  [`params_knn_defaults()`](https://bixverse.github.io/bixverse/reference/params_knn_defaults.md),
  overridden by `knn`, spliced in at this position.
