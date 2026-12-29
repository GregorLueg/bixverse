# MiloDE: edgeR within each neighbourhood

**\[experimental\]** Pseudobulks the cells of each neighbourhood per
sample and tests the design with edgeR's quasi-likelihood chain, after
`estimateDisp`.

## Usage

``` r
rs_milo_de(f_path_cell, nhoods, selected, gene_indices, design, milo_de_params)
```

## Arguments

- f_path_cell:

  String. Path to the `counts_cells.bin` file.

- nhoods:

  Named list with the membership, from `bixverse:::.milo_membership()`.

- selected:

  Integer or `NULL`. The 0-indexed(!) neighbourhoods to test. `NULL`
  tests all.

- gene_indices:

  Integer. 0-indexed(!) genes, which are also the library sizes.

- design:

  Numeric matrix of samples x coefficients.

- milo_de_params:

  Named list. The elements of
  [`params_edger_ql()`](https://bixverse.github.io/bixverse/reference/params_edger_ql.md)
  plus `min_cells_per_sample`, `min_count` and `coef` (0-indexed) or
  `contrast` and `n_contrasts`.

## Value

A list with the following elements:

- nhood - Integer. The 0-indexed requested neighbourhoods.

- status - String. The outcome of each fit.

- n_samples - Integer. Samples left in each fit.

- gene_nhood - Integer. 0-indexed neighbourhood per tested gene.

- gene - Integer. 0-indexed gene per tested gene.

- log_fc - Log2 fold changes.

- f_stat - Quasi-likelihood F statistics.

- p_values - Raw p-values.

- fdr - FDR over the genes of the neighbourhood.

- spatial_fdr - FDR over the neighbourhoods that tested the gene.

## References

Missarova, et al., Genome Biol, 2024
