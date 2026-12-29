# The membership of a `miloR` object as Rust reads it

The membership of a `miloR` object as Rust reads it

## Usage

``` r
.milo_membership(x)
```

## Arguments

- x:

  `miloR` object.

## Value

A list with `cells` (store cell per membership row), `rows` and `cols`
(the non-zeros, neighbourhood by neighbourhood), `index_cell` and
`sample_codes`. All 0-indexed integers.
