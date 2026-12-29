# Remove the version suffix of Ensembl gene identifiers

Clone names such as `AC012345.1` also end in a number, but are distinct
genes, so only `ENS...G` identifiers are touched.

## Usage

``` r
.strip_ensembl_version(x)
```

## Arguments

- x:

  Character vector. The gene identifiers.

## Value

The identifiers without the version.
