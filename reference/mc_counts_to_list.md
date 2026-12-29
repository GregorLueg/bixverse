# Transform the counts to a Rust-specific list

Helper function to transform the counts from the `MetaCells` into a Rust
specific list, holding the raw and the normalised counts over one CSR
structure.

## Usage

``` r
mc_counts_to_list(object, cell_indices = NULL, gene_indices = NULL)
```

## Arguments

- object:

  `MetaCells` class.

- cell_indices:

  Optional integer. Defines the indices of the (meta)cells to extract.

- gene_indices:

  Optional integer. Defines the indices of the genes to extract.

## Value

A list with `indptr`, `indices` (both 0-indexed), `data` (raw counts),
`data_2` (normalised counts), `cs_type`, `nrow` and `ncol`.

## Examples

``` r
# the CSR representation Rust expects
sc <- demo_single_cells()
mc <- generate_bt_meta_cells_sc(
  sc,
  sc_meta_cell_params = params_sc_bt_metacells(target_no_metacells = 50L),
  .verbose = FALSE
)
names(mc_counts_to_list(mc))
#> [1] "indptr"  "indices" "data"    "data_2"  "cs_type" "nrow"    "ncol"   

unlink(sc@dir_data, recursive = TRUE, force = TRUE)
```
