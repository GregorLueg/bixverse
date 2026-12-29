# Wrapper function for parameters for UCell

UCell is a Mann-Whitney U over the within-cell ranks, capped at
`max_rank` and normalised to `[0, 1]`. Only detected genes are ranked,
every undetected gene sits at the cap. Ties are averaged.

## Usage

``` r
params_sc_ucell(
  max_rank = 1500L,
  w_neg = 1,
  missing_genes = c("impute", "skip")
)
```

## Arguments

- max_rank:

  Integer. The rank cap. Set it to about the median number of detected
  genes per cell. 1500 suits 10x Chromium, targeted panels and ADT data
  want it far lower. Keep it the same across samples you want to
  compare. Defaults to `1500L`.

- w_neg:

  Numeric. Weight of the negative half of a signed gene set. The score
  is `max(0, ucell(pos) - w_neg * ucell(neg))`. Defaults to `1.0`.

- missing_genes:

  String. Genes of a gene set that are not in the data. `"impute"`
  counts them as undetected, right if lowly detected genes were filtered
  out. `"skip"` drops them, right for targeted panels where the gene was
  never measured. One of `c("impute", "skip")`. Defaults to `"impute"`.

## Value

A named list with the following elements:

- max_rank - Integer. The rank cap. Set it to about the median number of
  detected genes per cell. 1500 suits 10x Chromium, targeted panels and
  ADT data want it far lower. Keep it the same across samples you want
  to compare. Defaults to `1500L`.

- w_neg - Numeric. Weight of the negative half of a signed gene set. The
  score is `max(0, ucell(pos) - w_neg * ucell(neg))`. Defaults to `1.0`.

- missing_genes - String. Genes of a gene set that are not in the data.
  `"impute"` counts them as undetected, right if lowly detected genes
  were filtered out. `"skip"` drops them, right for targeted panels
  where the gene was never measured. One of `c("impute", "skip")`.
  Defaults to `"impute"`.

## References

Andreatta and Carmona, Comput Struct Biotechnol J, 2021; Andreatta and
Carmona, Bioinformatics, 2026
