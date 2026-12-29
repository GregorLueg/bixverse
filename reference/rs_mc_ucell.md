# Calculate UCell scores in Rust (for meta cells)

**\[experimental\]** See
[`rs_ucell()`](https://bixverse.github.io/bixverse/reference/rs_ucell.md).
This version works on MetaCell counts which are stored in memory
directly.

## Usage

``` r
rs_mc_ucell(sparse_data, gs_list, ucell_params, verbose)
```

## Arguments

- sparse_data:

  List. The meta cell counts, see
  [`mc_counts_to_list()`](https://bixverse.github.io/bixverse/reference/mc_counts_to_list.md).

- gs_list:

  List of lists, see
  [`rs_ucell()`](https://bixverse.github.io/bixverse/reference/rs_ucell.md).

- ucell_params:

  List. The UCell parameters, see
  [`params_sc_ucell()`](https://bixverse.github.io/bixverse/reference/params_sc_ucell.md).

- verbose:

  Integer. `0L` - quiet; `1L` - normal verbosity; `2L` - detailed
  verbosity.

## Value

A matrix of meta cells x signatures.

## References

Andreatta and Carmona, Comput Struct Biotechnol J, 2021
