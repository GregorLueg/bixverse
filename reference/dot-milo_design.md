# Design matrix over the samples of a `miloR` object

Design matrix over the samples of a `miloR` object

## Usage

``` r
.milo_design(x, design, design_df)
```

## Arguments

- x:

  `miloR` object.

- design:

  Formula for the experimental design.

- design_df:

  data.frame with the sample names as rownames.

## Value

The model matrix, rows in the order of the sample counts.
