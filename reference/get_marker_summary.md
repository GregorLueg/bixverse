# Get the per-gene marker summaries across all rivals

Returns the summaries a marker is judged on: the AUROC of the reference
against its rivals reduced to one row per gene and reference group. Rank
on `median_auroc` for a marker that survives a single closely related
rival, or on `min_auroc` when it has to beat every rival unambiguously.

## Usage

``` r
get_marker_summary(x)

# S3 method for class 'ScSpecificMarkers'
get_marker_summary(x)
```

## Arguments

- x:

  `ScSpecificMarkers` object.

## Value

A copy of the summary data.table.

## Examples

``` r
# per gene summaries across every rival group
sc <- demo_single_cells()
res <- find_specific_markers_sc(
  sc,
  column_of_interest = "cell_grp",
  .verbose = FALSE
)
head(get_marker_summary(res))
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
