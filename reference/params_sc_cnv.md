# Wrapper function for the copy number inference parameters

Parameters of
[`infer_cnv_sc()`](https://bixverse.github.io/bixverse/reference/infer_cnv_sc.md).
The defaults are numbat's (`run_numbat()`), plus the binning of the
smoothed signal.

## Usage

``` r
params_sc_cnv(
  exclude = c("hg38", "hg19", "none"),
  window = 101L,
  cap = 3,
  bin_size = 100L,
  init_k = 3L,
  min_cells = 50L,
  t = 1e-05,
  logphi_min = 0.25,
  min_genes = 10L,
  min_llr = 5,
  min_overlap = 0.45,
  max_entropy = 0.5,
  p_multi = 0.9999,
  block_cells = 8192L
)
```

## Arguments

- exclude:

  String. Genome build whose MHC, IG and TR loci are left out, or
  `"none"` to keep them. One of `c("hg38", "hg19", "none")`. Defaults to
  `"hg38"`.

- window:

  Integer. Running-mean window of the smoothed signal, in genes.
  Defaults to `101L`.

- cap:

  Numeric. Symmetric cap on the per-gene log-ratio before smoothing.
  Defaults to `3.0`.

- bin_size:

  Integer. Kept genes per bin of the smoothed signal. Defaults to
  `100L`.

- init_k:

  Integer. Leaf clusters cut from the cell hierarchy. Defaults to `3L`.

- min_cells:

  Integer. A pseudobulk needs more than this many cells. Defaults to
  `50L`.

- t:

  Numeric. HMM transition probability between copy number states.
  Defaults to `1e-05`.

- logphi_min:

  Numeric. `log2` fold change of a single-copy event. Defaults to
  `0.25`.

- min_genes:

  Integer. Segments up to this many genes are smoothed away. Defaults to
  `10L`.

- min_llr:

  Numeric. Segments with a lower log-likelihood ratio count as neutral.
  Defaults to `5.0`.

- min_overlap:

  Numeric. Overlap fraction that links two segments in the consensus.
  Defaults to `0.45`.

- max_entropy:

  Numeric. Segments with a higher mean entropy of the posterior are not
  confident. Defaults to `0.5`.

- p_multi:

  Numeric. Probability threshold of the multi-state test. Defaults to
  `0.9999`.

- block_cells:

  Integer. Cells read from the store per block. Bounds the counts held
  in memory at once. Defaults to `8192L`.

## Value

A named list with the following elements:

- exclude - String. Genome build whose MHC, IG and TR loci are left out,
  or `"none"` to keep them. One of `c("hg38", "hg19", "none")`. Defaults
  to `"hg38"`.

- window - Integer. Running-mean window of the smoothed signal, in
  genes. Defaults to `101L`.

- cap - Numeric. Symmetric cap on the per-gene log-ratio before
  smoothing. Defaults to `3.0`.

- bin_size - Integer. Kept genes per bin of the smoothed signal.
  Defaults to `100L`.

- init_k - Integer. Leaf clusters cut from the cell hierarchy. Defaults
  to `3L`.

- min_cells - Integer. A pseudobulk needs more than this many cells.
  Defaults to `50L`.

- t - Numeric. HMM transition probability between copy number states.
  Defaults to `1e-05`.

- logphi_min - Numeric. `log2` fold change of a single-copy event.
  Defaults to `0.25`.

- min_genes - Integer. Segments up to this many genes are smoothed away.
  Defaults to `10L`.

- min_llr - Numeric. Segments with a lower log-likelihood ratio count as
  neutral. Defaults to `5.0`.

- min_overlap - Numeric. Overlap fraction that links two segments in the
  consensus. Defaults to `0.45`.

- max_entropy - Numeric. Segments with a higher mean entropy of the
  posterior are not confident. Defaults to `0.5`.

- p_multi - Numeric. Probability threshold of the multi-state test.
  Defaults to `0.9999`.

- block_cells - Integer. Cells read from the store per block. Bounds the
  counts held in memory at once. Defaults to `8192L`.

## References

Gao, et al., Nat Biotechnol, 2023.
