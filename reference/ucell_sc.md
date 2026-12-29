# Calculate UCell scores

A Mann-Whitney U over the within-cell gene ranks, capped at `max_rank`
and normalised to `[0, 1]`. The scores only depend on the ranks within a
cell, so they do not change with the other cells in the data. Ranks the
raw counts, which order the genes of a cell as the normalised ones do.

## Usage

``` r
ucell_sc(
  object,
  gs_list,
  ucell_params = params_sc_ucell(),
  streaming = NULL,
  .verbose = TRUE
)
```

## Arguments

- object:

  `SingleCells`, `MetaCells` (or potentially other) class.

- gs_list:

  Named list. The elements have the gene identifiers of the respective
  gene sets. An element can also be a list with `"pos"` and `"neg"`
  (either can be left out), which gives the delta score
  `max(0, score(pos) - w_neg * score(neg))`.

- ucell_params:

  List with the UCell parameters, see
  [`params_sc_ucell()`](https://bixverse.github.io/bixverse/reference/params_sc_ucell.md)
  with the following elements:

  - max_rank - Integer. The rank cap.

  - w_neg - Numeric. Weight of the negative half of a signed gene set.

  - missing_genes - String. One of `c("impute", "skip")`. What to do
    with genes that are not in the data.

- streaming:

  Optional Boolean. Shall the data be streamed in. Useful for larger
  data sets where you wish to avoid loading in the whole data. If
  `NULL`, will automatically detect. Ignored when applied to
  `MetaCells`.

- .verbose:

  Boolean or integer. Controls verbosity and returns run times. `FALSE`
  -\> quiet, `TRUE` or `1L` -\> normal verbosity, `2L` -\> detailed
  verbosity.

## Value

UCell results in form of a matrix that is cells x gene sets or as
`ScMatrixRes` pending the input.

## References

Andreatta and Carmona, Comput Struct Biotechnol J, 2021; Andreatta and
Carmona, Bioinformatics, 2026

## Examples

``` r
# one plain and one signed gene set
sc <- demo_single_cells()
genes <- get_gene_names(sc)
gs_list <- list(
  type_1 = genes[1:10],
  type_1_not_2 = list(pos = genes[1:10], neg = genes[11:20])
)
res <- ucell_sc(
  sc,
  gs_list = gs_list,
  ucell_params = params_sc_ucell(max_rank = 50L),
  .verbose = FALSE
)
head(get_data(res))
#>       type_1 type_1_not_2 cell_idx
#>        <num>        <num>    <num>
#> 1: 0.9292135    0.7101123        1
#> 2: 0.3955056    0.0000000        2
#> 3: 0.6168540    0.2966292        3
#> 4: 0.9449438    0.4202247        4
#> 5: 0.3561798    0.0000000        5
#> 6: 0.5247191    0.1146068        6

unlink(sc@dir_data, recursive = TRUE, force = TRUE)
```
