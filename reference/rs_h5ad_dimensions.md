# Dimensions and storage layout of a count slot of an h5ad file

**\[experimental\]** Reads the number of cells and genes of a count slot
and how it is stored, without touching the counts. A sparse slot takes
its layout from the `encoding-type` attribute, a dense one from
comparing its shape against the number of cells and genes.

## Usage

``` r
rs_h5ad_dimensions(f_path, slot)
```

## Arguments

- f_path:

  String. Path to the h5ad file.

- slot:

  String. One of `c("X", "raw.X", "layers.counts")`. `raw.X` has its own
  genes, in `raw/var`.

## Value

A list with

- n_obs - Integer. Number of cells (rows of obs).

- n_var - Integer. Number of genes of the slot.

- format - String. One of `c("CSR", "CSC", "DENSE_ROW", "DENSE_COL")`.
