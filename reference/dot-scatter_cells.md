# Fill the used cells of a per-cell result

Fill the used cells of a per-cell result

## Usage

``` r
.scatter_cells(x, used, n_cells)
```

## Arguments

- x:

  Numeric or integer vector or matrix over the used cells.

- used:

  Integer vector. The rows of the used cells.

- n_cells:

  Integer. The number of cells.

## Value

`x` over all cells, `NA` for those that were not used.
