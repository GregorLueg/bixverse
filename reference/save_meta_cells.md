# Save meta cells to disk

Meta cells live fully in memory, but the neighbour graph sits in Rust
behind a pointer that a plain
[`saveRDS()`](https://rdrr.io/r/base/readRDS.html) loses. This stores
the graph alongside the rest. Read the file back with
[`load_meta_cells()`](https://bixverse.github.io/bixverse/reference/load_meta_cells.md).

## Usage

``` r
save_meta_cells(object, path)
```

## Arguments

- object:

  `MetaCells` class.

- path:

  String. The file to write, ending in `.qs2` or `.rds`. The former is
  faster and needs the qs2 package.

## Value

The path, invisibly.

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
