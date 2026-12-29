# Sample-level phenotype as a matrix

Sample-level phenotype as a matrix

## Usage

``` r
.sample_phenotype(obs, sample_id_col, phenotype, samples)
```

## Arguments

- obs:

  data.table. The sample and the phenotype per cell.

- sample_id_col:

  String. The sample column.

- phenotype:

  Character vector. The phenotype columns.

- samples:

  Character vector. The samples in the order of the result.

## Value

A list with

- y - Numeric matrix of samples x phenotype columns. Numeric columns as
  they are, the others one-hot over their levels.

- meta - data.table with `sample` and the phenotype columns.
