# Load meta cells from disk

Load meta cells from disk

## Usage

``` r
load_meta_cells(path)
```

## Arguments

- path:

  String. A file written by
  [`save_meta_cells()`](https://bixverse.github.io/bixverse/reference/save_meta_cells.md).

## Value

The `MetaCells` class.

## Examples

``` r
sc <- demo_single_cells()
mc <- generate_supercells_sc(sc, .verbose = FALSE)

path <- save_meta_cells(mc, tempfile(fileext = ".rds"))
load_meta_cells(path)
#> Single cell experiment (Meta Cells).
#>   Meta cell method: supercells
#>   Merged: FALSE
#>   No meta cells: 25
#>   No genes: 50
#>   No cells aggregated: 500
#>   No obs rows in source: 500
#>   HVG calculated: FALSE
#>   PCA calculated: FALSE
#>   Other embeddings: none
#>   KNN generated: FALSE
#>   Graph generated: FALSE
#>   Stale artefacts: none

unlink(path)
unlink(sc@dir_data, recursive = TRUE, force = TRUE)
```
