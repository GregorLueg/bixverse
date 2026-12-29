# Resolve plain or signed gene sets to 0-indexed genes

Resolve plain or signed gene sets to 0-indexed genes

## Usage

``` r
.signature_indices(object, gs_list)
```

## Arguments

- object:

  The object with the genes.

- gs_list:

  Named list, see
  [`.assert_gene_sets()`](https://bixverse.github.io/bixverse/reference/dot-assert_gene_sets.md).
  A plain gene set becomes the positive half. Duplicated genes count
  once.

## Value

A list per gene set with `pos`, `neg` (0-indexed integers),
`n_missing_pos` and `n_missing_neg`. Genes that are not in the data
warn, a gene set without any gene in the data errors.
