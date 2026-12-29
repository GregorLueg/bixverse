# Wrapper function for the SEACells parameters

Wrapper function for the SEACells parameters

## Usage

``` r
params_sc_seacells(
  n_sea_cells,
  max_fw_iters = 50L,
  convergence_epsilon = 0.001,
  max_iter = 100L,
  min_iter = 10L,
  greedy_threshold = 20000L,
  graph_building = "union",
  pruning = TRUE,
  pruning_threshold = 1e-07,
  n_landmarks = NULL,
  knn = list()
)
```

## Arguments

- n_sea_cells:

  Integer. Number of SEA cells to detect. Required.

- max_fw_iters:

  Integer. Maximum iterations for the Franke-Wolfe algorithm. Defaults
  to `50L`.

- convergence_epsilon:

  Numeric. Convergence threshold. Algorithm stops when RSS change \<
  epsilon \* RSS(0). Defaults to `0.001`.

- max_iter:

  Integer. Maximum iterations to run SEACells for. Defaults to `100L`.

- min_iter:

  Integer. Minimum iterations to run SEACells for. Defaults to `10L`.

- greedy_threshold:

  Integer. Maximum number of cells before defaulting to rapid random
  selection of archetypes. Defaults to `20000L`.

- graph_building:

  String. Graph building method. Defaults to `"union"`.

- pruning:

  Boolean. Shall tiny values be pruned during Franke-Wolfe updates.
  Defaults to `TRUE`.

- pruning_threshold:

  Numeric. If `pruning = TRUE` values below which threshold shall be
  pruned. Defaults to `1e-07`.

- n_landmarks:

  Integer or `NULL`. If provided, it will use the Nystroem extension
  during the archetype finding. Useful for larger data sets. Defaults to
  `NULL`.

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

- n_sea_cells - Integer. Number of SEA cells to detect. Required.

- max_fw_iters - Integer. Maximum iterations for the Franke-Wolfe
  algorithm. Defaults to `50L`.

- convergence_epsilon - Numeric. Convergence threshold. Algorithm stops
  when RSS change \< epsilon \* RSS(0). Defaults to `0.001`.

- max_iter - Integer. Maximum iterations to run SEACells for. Defaults
  to `100L`.

- min_iter - Integer. Minimum iterations to run SEACells for. Defaults
  to `10L`.

- greedy_threshold - Integer. Maximum number of cells before defaulting
  to rapid random selection of archetypes. Defaults to `20000L`.

- graph_building - String. Graph building method. Defaults to `"union"`.

- pruning - Boolean. Shall tiny values be pruned during Franke-Wolfe
  updates. Defaults to `TRUE`.

- pruning_threshold - Numeric. If `pruning = TRUE` values below which
  threshold shall be pruned. Defaults to `1e-07`.

- n_landmarks - Integer or `NULL`. If provided, it will use the Nystroem
  extension during the archetype finding. Useful for larger data sets.
  Defaults to `NULL`.

- The elements of
  [`params_knn_defaults()`](https://bixverse.github.io/bixverse/reference/params_knn_defaults.md),
  overridden by `knn`, spliced in at this position.
