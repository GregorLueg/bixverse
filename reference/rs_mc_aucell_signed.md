# Calculate AUCell delta scores of signed signatures (for meta cells)

**\[experimental\]** See
[`rs_aucell_signed()`](https://bixverse.github.io/bixverse/reference/rs_aucell_signed.md).
This version works on MetaCell counts which are stored in memory
directly.

## Usage

``` r
rs_mc_aucell_signed(sparse_data, gs_list, aucell_params, verbose)
```

## Arguments

- sparse_data:

  List. The meta cell counts, see
  [`mc_counts_to_list()`](https://bixverse.github.io/bixverse/reference/mc_counts_to_list.md).

- gs_list:

  List of lists with `pos` and `neg`, the gene indices (0-indexed!) of
  the two halves.

- aucell_params:

  List. The AUCell parameters, see
  [`params_sc_aucell()`](https://bixverse.github.io/bixverse/reference/params_sc_aucell.md).

- verbose:

  Integer. `0L` - quiet; `1L` - normal verbosity; `2L` - detailed
  verbosity.

## Value

A matrix of meta cells x signatures.
