# Run t-SNE on a SingleCells/MetaCells object

Wrapper around
[`manifoldsR::tsne()`](https://bixverse.github.io/manifoldsR/reference/tsne.html)
for the `SingleCells` and `MetaCells` classes. t-SNE produces a
low-dimensional embedding that emphasises local neighbourhood structure.
Distances between well-separated clusters should not be over-interpreted
quantitatively, but the common claim that t-SNE discards global
structure while UMAP preserves it is largely an artefact of default
initialisations rather than a property of the loss functions themselves.

When `use_knn = TRUE`, the kNN graph already stored on the object is
reused. With `use_knn = FALSE` (the default), neighbours are computed
from the chosen embedding.

Four approximation strategies are available via `approx_type`: `"bh"`
(Barnes-Hut) is the classical O(n log n) approximation and works well
across a wide range of dataset sizes; `"bh_qd"` is the quick-and-dirty
Barnes-Hut of qdtsne, with the tree depth capped at `max_depth` in
[`manifoldsR::params_tsne()`](https://bixverse.github.io/manifoldsR/reference/params_tsne.html)
and the repulsion computed once per leaf, so faster and coarser; `"fft"`
(interpolation-based, as in FIt-SNE) scales better to very large
datasets; `"fft_3k"` is the three-kernel variant of the latter, with one
forward and three inverse FFTs per epoch instead of four each. The FFT
options are only available on Unix systems. `perplexity` controls the
bandwidth of the Gaussian kernel used to compute affinities within the
neighbour set (typical values 5-50). When a pre-computed kNN is supplied
via `use_knn = TRUE`, perplexity no longer drives neighbour retrieval
but still shapes the affinity distribution over the retrieved
neighbours; values too close to the kNN size will produce poor results.
With tSNE in particular the rule of thumb is to set k to
`3 * perplexity`. When `k <= perplexity` the algorithm does not behave
properly anymore, thus, will throw an error.

## Usage

``` r
tsne_sc(
  object,
  use_knn = FALSE,
  embd_to_use = "pca",
  slot_name = "tsne",
  no_embd_to_use = NULL,
  modality = c("rna", "adt", "atac", "wnn"),
  n_dim = 2L,
  perplexity = 10,
  approx_type = c("bh", "bh_qd", "fft", "fft_3k"),
  knn_method = c("kmknn", "hnsw", "annoy", "nndescent", "balltree", "ivf", "pipnn",
    "exhaustive"),
  nn_params = manifoldsR::params_nn(),
  tsne_params = manifoldsR::params_tsne(),
  seed = 42L,
  .verbose = TRUE
)
```

## Arguments

- object:

  `SingleCells`, `MetaCells` class.

- use_knn:

  Boolean. Use the kNN graph found in the object. Defaults to `FALSE`.
  If not available, will default to the embedding.

- embd_to_use:

  String. The embedding to use for t-SNE. Must be available in the
  object.

- slot_name:

  String. The name of this embedding within the object. Defaults to
  `"tsne"`.

- no_embd_to_use:

  Optional integer. Number of embedding dimensions to use. If `NULL` all
  will be used.

- modality:

  String. On which modality to run the t-SNE. One of
  `c("rna", "adt", "atac", "wnn")`. The two latter options are only
  available for multi-modal versions with the added data.

- n_dim:

  Integer. Number of t-SNE dimensions. Currently only `2L` is supported.
  Defaults to `2L`.

- perplexity:

  Numeric. Perplexity parameter. Typical values between 5 and 50.
  Defaults to `10.0`.

- approx_type:

  String. Approximation method. One of `"bh"` (Barnes-Hut), `"bh_qd"`
  (quick-and-dirty Barnes-Hut), `"fft"` or `"fft_3k"`. Defaults to
  `"bh"`.

- knn_method:

  String. Approximate nearest neighbour algorithm. One of
  `c("kmknn", "hnsw", "annoy", "nndescent", "balltree", "ivf", "pipnn", "exhaustive")`.
  Defaults to `"kmknn"`. Only used when neighbours are computed from the
  embedding.

- nn_params:

  Named list. See
  [`manifoldsR::params_nn()`](https://bixverse.github.io/manifoldsR/reference/params_nn.html).

- tsne_params:

  Named list. See
  [`manifoldsR::params_tsne()`](https://bixverse.github.io/manifoldsR/reference/params_tsne.html).

- seed:

  Integer. For reproducibility.

- .verbose:

  Boolean. Controls verbosity.

## Value

The object with a `"tsne"` embedding added.

## Examples

``` r
# Barnes-Hut t-SNE on the PCA factors
sc <- demo_single_cells()
sc <- tsne_sc(sc, .verbose = FALSE)
dim(get_embedding(sc, "tsne"))
#> [1] 500   2

unlink(sc@dir_data, recursive = TRUE, force = TRUE)
```
