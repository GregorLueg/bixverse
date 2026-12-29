# Constructor for the scSLIDE landmark densities

Constructor for the scSLIDE landmark densities

## Usage

``` r
new_scslide_res(
  counts,
  sample_meta,
  cell_landmarks,
  landmark_labels = NULL,
  pls_embedding = NULL,
  sample_folds = NULL,
  training_cells = NULL,
  pls_genes = NULL,
  params = list()
)
```

## Arguments

- counts:

  Numeric matrix. Landmarks x samples.

- sample_meta:

  data.table. One row per sample, in the order of the columns of
  `counts`.

- cell_landmarks:

  Integer matrix. Cells x landmarks counted.

- landmark_labels:

  Optional character vector. Cell type per landmark.

- pls_embedding:

  Optional numeric matrix. Cells x components.

- sample_folds:

  Optional integer vector. Fold per sample.

- training_cells:

  Optional character vector. The training sketch.

- pls_genes:

  Optional list of character vectors, one per fold.

- params:

  List. The parameters of the run.

## Value

An object of class `ScSlideRes`.
