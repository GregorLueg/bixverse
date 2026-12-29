# Calculate UCell scores in Rust

**\[experimental\]** Mann-Whitney U over the within-cell ranks of the
raw counts, capped at `max_rank` and normalised to `[0, 1]`.

## Usage

``` r
rs_ucell(f_path, gs_list, cells_to_keep, ucell_params, streaming, verbose)
```

## Arguments

- f_path:

  String. Path to the `counts_cells.bin` file.

- gs_list:

  List of lists with `pos` and `neg` (gene indices, 0-indexed!),
  `n_missing_pos` and `n_missing_neg` (integer, genes of the signature
  that are not in the data).

- cells_to_keep:

  Integer. Vector of indices (0-indexed) of the cells to keep.

- ucell_params:

  List. The UCell parameters, see
  [`params_sc_ucell()`](https://bixverse.github.io/bixverse/reference/params_sc_ucell.md).

- streaming:

  Boolean. Shall the data be streamed.

- verbose:

  Integer. `0L` - quiet; `1L` - normal verbosity; `2L` - detailed
  verbosity.

## Value

A matrix of cells x signatures.

## References

Andreatta and Carmona, Comput Struct Biotechnol J, 2021
