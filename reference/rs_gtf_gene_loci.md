# Gene loci from a GTF

**\[experimental\]** One entry per gene of the annotation.

## Usage

``` r
rs_gtf_gene_loci(path)
```

## Arguments

- path:

  String. The GTF.

## Value

A list with `gene_id`, `gene_name`, `biotype`, `chrom`, `start`
(0-based) and `end` (exclusive).
