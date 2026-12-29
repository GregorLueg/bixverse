# Landmark densities per sample from two embeddings you already have

The counting step of
[`run_scslide_sc()`](https://bixverse.github.io/bixverse/reference/run_scslide_sc.md)
on its own: a fixed-weight WNN from every kept cell to the landmarks
over two embeddings, then each other cell counted against its `k_count`
nearest landmarks. No sketch, PLS or landmark sampling, so it takes a
reference-mapped space, an integrated space or a PLS fitted elsewhere
(Seurat's `FindmmNN()` plus `GenerateSampleObject()`).

## Usage

``` r
scslide_landmark_counts_sc(
  object,
  sample_id_col,
  landmarks,
  embd_two,
  embd_one = "pca",
  no_embd_one = NULL,
  no_embd_two = NULL,
  scslide_params = params_scslide(),
  seed = 42L
)
```

## Arguments

- object:

  `SingleCells` or `SingleCellsSubset` class.

- sample_id_col:

  String. The obs column with the sample per cell.

- landmarks:

  Character vector. The landmark cells, all of them kept cells. The row
  names of the `counts` of a
  [`run_scslide_sc()`](https://bixverse.github.io/bixverse/reference/run_scslide_sc.md)
  result for instance.

- embd_two:

  String or numeric matrix. The second modality: a cached embedding by
  name, or a matrix with one row per kept cell.

- embd_one:

  String or numeric matrix. The first modality, as `embd_two`.

- no_embd_one, no_embd_two:

  Optional integer. Number of dimensions to use of each modality. If
  `NULL`, all are used.

- scslide_params:

  List. Output of
  [`params_scslide()`](https://bixverse.github.io/bixverse/reference/params_scslide.md).
  Only `wnn_k`, `knn_range`, `sigma_k`, `modality_weights`, `k_count`
  and the kNN parameters are read.

- seed:

  Integer. For reproducibility.

## Value

A `ScSlideRes` S3 object, see
[`run_scslide_sc()`](https://bixverse.github.io/bixverse/reference/run_scslide_sc.md),
with `counts`, `cell_landmarks`, `sample_meta` (the samples only) and
`params`. The other elements are `NULL`.

## References

Jiang, et al., Cell, 2026.

## Examples

``` r
# count against 50 arbitrary cells on the PCA alone
sc <- demo_single_cells()
sc[["sample_id"]] <- rep_len(sprintf("sample_%i", 1:5), nrow(sc))
res <- scslide_landmark_counts_sc(
  sc,
  sample_id_col = "sample_id",
  landmarks = get_cell_names(sc, filtered = TRUE)[1:50],
  embd_two = "pca",
  scslide_params = params_scslide(knn_range = 30L)
)
colSums(res$counts)
#> sample_1 sample_2 sample_3 sample_4 sample_5 
#>      450      450      450      450      450 

unlink(sc@dir_data, recursive = TRUE, force = TRUE)
```
