# Assert the elements merged into [`params_scenic_gradient_boosting_defaults()`](https://bixverse.github.io/bixverse/reference/params_scenic_gradient_boosting_defaults.md)

Assert the elements merged into
[`params_scenic_gradient_boosting_defaults()`](https://bixverse.github.io/bixverse/reference/params_scenic_gradient_boosting_defaults.md)

## Usage

``` r
assertScenicGradientBoostingDefaultsElements(
  x,
  .var.name = checkmate::vname(x),
  add = NULL
)
```

## Arguments

- x:

  Named list. The merged elements.

- .var.name:

  Name of the checked object to print in assertions.

- add:

  Collection to store assertion messages. See
  [`checkmate::makeAssertCollection()`](https://mllg.github.io/checkmate/reference/AssertCollection.html).

## Value

Invisibly returns the checked object if the assertion is successful.
