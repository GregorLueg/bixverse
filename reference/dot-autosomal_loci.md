# Genes of the store with a locus on an autosome

Genes of the store with a locus on an autosome

## Usage

``` r
.autosomal_loci(gene_ids, genes, gtf, match_on)
```

## Arguments

- gene_ids:

  Character vector. The genes of the store.

- genes:

  Optional data.table with `gene_id`, `chrom`, `start` and `end`.

- gtf:

  Optional string. The GTF.

- match_on:

  String. One of `c("gene_id", "gene_name")`.

## Value

A data.table with `gene_idx` (1-indexed, ascending), `chrom` (integer),
`start` and `end`.
