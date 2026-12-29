# Test one neighbourhood group

The shared body of
[`find_nhood_group_markers_sc()`](https://bixverse.github.io/bixverse/reference/find_nhood_group_markers_sc.md)
and
[`test_nhood_group_dge_sc()`](https://bixverse.github.io/bixverse/reference/test_nhood_group_dge_sc.md).

## Usage

``` r
.milo_group_dge(
  object,
  milo_res,
  group,
  baseline,
  design,
  gene_ids,
  edger_params,
  .verbose
)
```

## Arguments

- object:

  `SingleCells` class.

- milo_res:

  `miloR` object after
  [`group_nhoods()`](https://bixverse.github.io/bixverse/reference/group_nhoods.md).

- group:

  Integer. The group to test.

- baseline:

  Optional integer. The reference group.

- design:

  Optional model matrix. `NULL` runs the marker test.

- gene_ids:

  Optional character vector.

- edger_params:

  List. Includes the tested coefficient if there is a `design`.

- .verbose:

  Boolean or integer.

## Value

A data.table, see
[`run_edger_ql()`](https://bixverse.github.io/bixverse/reference/run_edger_ql.md).
