# Smooth per-cell scores over the kNN graph

UCell's kNN smoothing, for any score matrix (UCell, AUCell, VISION,
module scores, ULM). Each cell becomes the weighted mean of itself and
its `k` nearest neighbours, the r-th neighbour weighted `(1 - decay)^r`
and the cell itself 1. Run
[`find_neighbours_sc()`](https://bixverse.github.io/bixverse/reference/find_neighbours_sc.md)
first.

## Usage

``` r
smooth_scores_sc(
  object,
  scores,
  k = 10L,
  decay = 0.1,
  up_only = FALSE,
  suffix = "_knn"
)
```

## Arguments

- object:

  `SingleCells`, `SingleCellsSubset` or `MetaCells` class. The one the
  scores came from.

- scores:

  The scores, as returned by e.g.
  [`ucell_sc()`](https://bixverse.github.io/bixverse/reference/ucell_sc.md).

- k:

  Integer. Neighbours to use, at most the ones in the kNN graph.

- decay:

  Numeric. Weight decay per neighbour rank, in `[0, 1]`. `0` is the
  plain mean over the neighbourhood, `1` leaves the scores alone.

- up_only:

  Boolean. Keep the larger of the original and the smoothed score.

- suffix:

  String. Appended to the column names, so that both versions can sit in
  the obs table.

## Value

The smoothed scores, same class and shape as `scores`.

## References

Andreatta and Carmona, Bioinformatics, 2026

## Examples

``` r
# borrow signal from the neighbouring cells
sc <- demo_single_cells()
res <- ucell_sc(
  sc,
  gs_list = list(type_1 = get_gene_names(sc)[1:10]),
  ucell_params = params_sc_ucell(max_rank = 50L),
  .verbose = FALSE
)
head(get_data(smooth_scores_sc(sc, res)))
#>    type_1_knn cell_idx
#>         <num>    <num>
#> 1:  0.8904481        1
#> 2:  0.3220965        2
#> 3:  0.4953883        3
#> 4:  0.9219927        4
#> 5:  0.5651621        5
#> 6:  0.4765835        6

unlink(sc@dir_data, recursive = TRUE, force = TRUE)
```
