# Hand whole numbers to Rust as doubles

The Rust parsers find nothing in an integer where they expect a double
and fall back to their default. The generated `params_*()` constructors
run their numeric fields through these two.

## Usage

``` r
.ints_to_dbl(x)

.list_ints_to_dbl(x, fields)
```

## Arguments

- x:

  Any. Integers become doubles, everything else is returned as is.

- fields:

  Character vector. The elements of the list `x` to convert.

## Value

`x`, attributes kept.
