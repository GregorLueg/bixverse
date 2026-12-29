# Resolve gene identifiers to 0-indexed store positions

Resolve gene identifiers to 0-indexed store positions

## Usage

``` r
.milo_gene_idx(object, gene_ids)
```

## Arguments

- object:

  `SingleCells` class.

- gene_ids:

  Optional character vector. `NULL` for all genes.

## Value

Integer vector. An identifier the object does not have is an error.
