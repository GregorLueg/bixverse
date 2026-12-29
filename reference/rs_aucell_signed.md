# Calculate AUCell delta scores of signed signatures in Rust

**\[experimental\]** Scores both halves of a signature as in
[`rs_aucell()`](https://bixverse.github.io/bixverse/reference/rs_aucell.md)
and combines them as `max(0, pos - w_neg * neg)`.

## Usage

``` r
rs_aucell_signed(
  f_path,
  gs_list,
  cells_to_keep,
  aucell_params,
  streaming,
  verbose
)
```

## Arguments

- f_path:

  String. Path to the `counts_cells.bin` file.

- gs_list:

  List of lists with `pos` and `neg`, the gene indices (0-indexed!) of
  the two halves.

- cells_to_keep:

  Integer. Vector of indices (0-indexed) of the cells to keep.

- aucell_params:

  List. The AUCell parameters, see
  [`params_sc_aucell()`](https://bixverse.github.io/bixverse/reference/params_sc_aucell.md).

- streaming:

  Boolean. Shall the data be streamed.

- verbose:

  Integer. `0L` - quiet; `1L` - normal verbosity; `2L` - detailed
  verbosity.

## Value

A matrix of cells x signatures.

## References

Aibar, et al., Nat Methods, 2017
