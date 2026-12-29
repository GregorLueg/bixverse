# Group differentially abundant Milo neighbourhoods

**\[experimental\]** Seeded Louvain over the overlap graph of the
significant neighbourhoods that change in the same direction.

## Usage

``` r
rs_milo_group_nhoods(nhoods, log_fc, spatial_fdr, group_params)
```

## Arguments

- nhoods:

  Named list with the membership, from `bixverse:::.milo_membership()`.

- log_fc:

  Numeric vector. Log2 fold change per neighbourhood, `NaN` where
  untested.

- spatial_fdr:

  Numeric vector. Spatial FDR per neighbourhood, `NaN` where untested.

- group_params:

  Named list with `da_fdr`, `min_overlap`, `max_lfc_delta` (or `NULL`)
  and `seed`.

## Value

Integer vector with the 0-indexed(!) group per neighbourhood, `-1` where
unassigned.

## References

Dann, et al., Nat Biotechnol, 2022
