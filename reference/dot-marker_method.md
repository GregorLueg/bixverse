# The marker test, `NULL` resolving to `"lr"` on ATAC and `"wilcox"` otherwise

The marker test, `NULL` resolving to `"lr"` on ATAC and `"wilcox"`
otherwise

## Usage

``` r
.marker_method(store, method, tie_correct)
```

## Arguments

- store:

  List. Output of
  [`.de_store()`](https://bixverse.github.io/bixverse/reference/dot-de_store.md).

- method:

  Optional string.

- tie_correct:

  Boolean. Only `"wilcox"` takes `FALSE`.

## Value

String.
