# edgeR on the pseudobulks of one Milo neighbourhood group

**\[experimental\]** Regroups the neighbourhoods with the same settings
and seed, then tests one group: against other groups within each sample
if `design` is `NULL`, between the samples otherwise.

## Usage

``` r
rs_milo_group_dge(
  f_path_gene,
  nhoods,
  log_fc,
  spatial_fdr,
  group_params,
  gene_indices,
  group,
  baseline,
  design,
  edger_params,
  verbose
)
```

## Arguments

- f_path_gene:

  String. Path to the `counts_genes.bin` file.

- nhoods:

  Named list with the membership, from `bixverse:::.milo_membership()`.

- log_fc:

  Numeric vector. See
  [`rs_milo_group_nhoods()`](https://bixverse.github.io/bixverse/reference/rs_milo_group_nhoods.md).

- spatial_fdr:

  Numeric vector. See
  [`rs_milo_group_nhoods()`](https://bixverse.github.io/bixverse/reference/rs_milo_group_nhoods.md).

- group_params:

  Named list. See
  [`rs_milo_group_nhoods()`](https://bixverse.github.io/bixverse/reference/rs_milo_group_nhoods.md).

- gene_indices:

  Integer. 0-indexed(!) genes to test.

- group:

  Integer. The 0-indexed(!) group to test.

- baseline:

  Integer or `NULL`. The 0-indexed(!) reference group. `NULL` pools the
  other groups. Ignored with a `design`.

- design:

  Numeric matrix of samples x coefficients, or `NULL`.

- edger_params:

  Named list, see
  [`params_edger_ql()`](https://bixverse.github.io/bixverse/reference/params_edger_ql.md).
  With a `design` also `coef` (0-indexed) or `contrast` and
  `n_contrasts`.

- verbose:

  Integer. `0L` - quiet; `1L` - normal verbosity; `2L` - detailed
  verbosity.

## Value

A list, see
[`rs_edger_ql()`](https://bixverse.github.io/bixverse/reference/rs_edger_ql.md).
`features_to_keep` spans `gene_indices`.

## References

Dann, et al., Nat Biotechnol, 2022
