# Calculate manifold metrics

This function will calculate the compactness and separation of your
metacells on the manifold (defined by the diffusion map). You must have
run
[`calc_diffusion_coordinates()`](https://bixverse.github.io/bixverse/reference/calc_diffusion_coordinates.md)
before calling this function. The idea is that compactness indicates how
tight the metacell spans the manifold, whereas separation indicates how
well the different metacells span the manifold.

## Usage

``` r
calc_manifold_metrics(object)
```

## Arguments

- object:

  `MetaCells` class for which to calculate the different metrics.

## Value

The class with the compactness and separation scores added.

## References

Persad, et al. Nat Biotechnol, 2023

## Examples

``` r
# compactness and separation on top of the diffusion coordinates
sc <- demo_single_cells()
mc <- generate_bt_meta_cells_sc(
  sc,
  sc_meta_cell_params = params_sc_bt_metacells(target_no_metacells = 50L),
  .verbose = FALSE
)
mc <- calc_diffusion_coordinates(
  mc,
  knn_data = get_knn_obj(sc),
  .verbose = FALSE
)
mc <- calc_manifold_metrics(mc)
head(mc[[c("compactness", "separation")]])
#>    compactness separation
#>          <num>      <num>
#> 1:  0.02679131 0.17513824
#> 2:  0.03327155 0.15382634
#> 3:  0.01916778 0.22880201
#> 4:  0.04921654 0.27371719
#> 5:  0.03621278 0.04082306
#> 6:  0.01331596 0.16232465

unlink(sc@dir_data, recursive = TRUE, force = TRUE)
```
