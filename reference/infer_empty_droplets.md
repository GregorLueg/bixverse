# Call empty droplets from the library sizes

Call empty droplets from the library sizes

## Usage

``` r
infer_empty_droplets(lib_size, empty_params)
```

## Arguments

- lib_size:

  Numeric vector. Library size per barcode, of an unfiltered barcode
  list.

- empty_params:

  List. Output of
  [`params_sc_empty_droplets()`](https://bixverse.github.io/bixverse/reference/params_sc_empty_droplets.md)
  with a method of `"umi_cutoff"`, `"expected_cells"` or `"knee"`.

## Value

Logical vector, `TRUE` where the barcode is an empty droplet.

## Examples

``` r
set.seed(42L)
lib_size <- c(rpois(100, 5000), rpois(900, 50))
table(infer_empty_droplets(
  lib_size,
  params_sc_empty_droplets(method = "umi_cutoff", umi_cutoff = 500L)
))
#> 
#> FALSE  TRUE 
#>   100   900 
```
