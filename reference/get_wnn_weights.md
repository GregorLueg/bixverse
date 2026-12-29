# Get the modality weights of a WNN integration

Get the modality weights of a WNN integration

## Usage

``` r
get_wnn_weights(object)
```

## Arguments

- object:

  `SingleCellsMultiModal` class after
  [`generate_wnn_graph_sc()`](https://bixverse.github.io/bixverse/reference/generate_wnn_graph_sc.md).

## Value

A data.table with one row per cell: the cell and the weight of each
modality.
