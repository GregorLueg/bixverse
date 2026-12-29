# Smooth per-cell scores over a kNN graph

**\[experimental\]** Weighted mean of each cell and its first `k`
neighbours, the r-th neighbour weighted `(1 - decay)^r` and the cell
itself `1`.

## Usage

``` r
rs_smooth_scores_knn(scores, knn_mat, k, decay, up_only)
```

## Arguments

- scores:

  Numeric matrix of cells x scores.

- knn_mat:

  Integer matrix of cells x neighbours (0-indexed!), nearest first,
  without the cell itself.

- k:

  Integer. Neighbours to use, at most `ncol(knn_mat)`.

- decay:

  Numeric. Weight decay per neighbour rank, in `[0, 1]`.

- up_only:

  Boolean. Keep the larger of the original and the smoothed score.

## Value

A matrix with the shape of `scores`.

## References

Andreatta and Carmona, Bioinformatics, 2026
