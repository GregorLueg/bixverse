# Find markers that are specific to a cell group

This function scores one group of cells against every other group of a
column separately, instead of against all of them pooled together. That
difference matters for markers. A pooled test is dominated by whichever
rival contributes the most cells, so a gene that is high in the
reference and just as high in one small rival still comes out looking
like a clean marker. Here the gene has to hold up against every rival,
and the per-gene summaries (`min_auroc`, `median_auroc`, `min_rank`)
tell you whether it does.

Leave `reference_group` as `NULL` to run every group of the column as
the reference, or name one group to only get that arm. Either way,
everything is calculated in a single pass over the genes.

The summaries rank on AUROC rather than the p-value on purpose. Group
sizes vary a lot in practice and p-values scale with the group sizes, so
a large rival would otherwise crowd out a small one regardless of effect
size.

## Usage

``` r
find_specific_markers_sc(
  object,
  column_of_interest,
  reference_group = NULL,
  method = NULL,
  alternative = c("greater", "less", "twosided"),
  min_prop = 0.05,
  tie_correct = TRUE,
  modality = c("rna", "atac"),
  .verbose = TRUE
)
```

## Arguments

- object:

  `SingleCells` or `SingleCellsSubset` class.

- column_of_interest:

  String. The column in the obs table holding the groups, e.g. a cell
  type annotation or a clustering.

- reference_group:

  Optional string. The group to use as the reference. If `NULL`, every
  group of `column_of_interest` is used as the reference in turn.

- method:

  Optional string. One of `c("wilcox", "lr")`: the Wilcoxon rank sum
  test, or Seurat's logistic regression test (`LRDETest()`) with the
  library size as the latent variable. `NULL` picks `"lr"` on ATAC data
  and `"wilcox"` otherwise.

- alternative:

  String. Test alternative. One of `c("twosided", "greater", "less")`.
  This function will default to `"greater"`, i.e., genes upregulated in
  the reference group.

- min_prop:

  Numeric. The minimum proportion of cells that need to express the gene
  in at least one of the groups. Applied once, globally, so every
  comparison's FDR is calculated over the same gene set.

- tie_correct:

  Boolean. Correct the Wilcoxon variance for ties. `FALSE` gives
  scanpy's default, with smaller absolute `z_scores`. `"lr"` refuses it.

- modality:

  String. One of `c("rna", "atac")`. `"atac"` tests the features of the
  ATAC store of a `SingleCellsMultiModal`; on a `SingleCellsAtac` both
  name its own store. Results are then keyed by `feature_id`.

- .verbose:

  Boolean or integer. Controls verbosity and returns run times. `FALSE`
  -\> quiet, `TRUE` or `1L` -\> normal verbosity, `2L` -\> detailed
  verbosity.

## Value

A `ScSpecificMarkers` class with the following elements

- summary - data.table. Per gene and reference group, the summaries
  across all rivals: `prop_ref`, `mean_ref`, `median_auroc`,
  `min_auroc`, `mean_auroc`, `max_auroc`, `worst_rival` (the rival
  achieving `min_auroc`), `min_rank` (best AUROC rank the gene reaches
  against any single rival), the Simes-combined p-value with its FDR,
  and the maximum p-value with its FDR.

- per_comparison - data.table. Per gene, reference group and rival, the
  underlying `auroc`, `lfc`, `prop_ref`, `prop_rival`, `mean_ref`,
  `mean_rival`, `z_scores`, `p_values` and `fdr`.

- params - List. The parameters the run used.

## References

Soneson and Robinson, Nat Methods, 2018; Lun, et al., F1000Research,
2016

## Examples

``` r
# markers that hold up against every rival cell type
sc <- demo_single_cells()
res <- find_specific_markers_sc(
  sc,
  column_of_interest = "cell_grp",
  .verbose = FALSE
)
head(res$summary)
#>        ref_grp gene_id  prop_ref mean_ref median_auroc min_auroc mean_auroc
#>         <char>  <char>     <num>    <num>        <num>     <num>      <num>
#> 1: cell_type_1 gene_01 0.9880239 6.241538    0.9531267 0.9520958  0.9531267
#> 2: cell_type_1 gene_02 0.9880239 6.115239    0.9434446 0.9398312  0.9434446
#> 3: cell_type_1 gene_03 1.0000000 6.385685    0.9699717 0.9675348  0.9699717
#> 4: cell_type_1 gene_04 0.9580838 5.770892    0.9179307 0.9086916  0.9179307
#> 5: cell_type_1 gene_05 0.8383234 4.425813    0.8323234 0.8302915  0.8323234
#> 6: cell_type_1 gene_06 0.9760479 6.017194    0.9415449 0.9400656  0.9415449
#>    max_auroc worst_rival min_rank      simes_p    simes_fdr        max_p
#>        <num>      <char>    <int>        <num>        <num>        <num>
#> 1: 0.9541575 cell_type_3        4 6.581552e-47 8.226940e-46 1.432229e-46
#> 2: 0.9470580 cell_type_3        5 1.616002e-45 1.616002e-44 3.256185e-44
#> 3: 0.9724085 cell_type_3        2 1.378670e-50 3.446674e-49 1.178563e-49
#> 4: 0.9271697 cell_type_2        7 1.081713e-41 7.726525e-41 1.125245e-38
#> 5: 0.8343554 cell_type_2        9 2.159542e-27 1.199746e-26 5.644758e-27
#> 6: 0.9430242 cell_type_3        5 9.875505e-45 8.229587e-44 2.110136e-44
#>       max_p_fdr
#>           <num>
#> 1: 1.790287e-45
#> 2: 2.713487e-43
#> 3: 2.946408e-48
#> 4: 8.037462e-38
#> 5: 3.135977e-26
#> 6: 2.110136e-43

unlink(sc@dir_data, recursive = TRUE, force = TRUE)
```
