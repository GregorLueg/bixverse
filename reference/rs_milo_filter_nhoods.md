# Greedy set cover of the cells by the Milo neighbourhoods

**\[experimental\]** Each round keeps the neighbourhood covering the
most still uncovered cells, ties to the lowest index.

## Usage

``` r
rs_milo_filter_nhoods(nhoods)
```

## Arguments

- nhoods:

  Named list with the membership, from `bixverse:::.milo_membership()`.

## Value

The 0-indexed(!) neighbourhoods to keep, ascending.
