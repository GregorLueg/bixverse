# Differential abundance with Milo and MELD

## Intro

Differential expression asks whether cells changed what they express.
Differential abundance asks whether the cells that are there changed at
all. Both matter, and the second is the one people usually answer badly.

The obvious approach is to cluster, count cells per cluster per sample,
and test the proportions. It works, and it inherits every problem the
clustering had. If a condition shifts a subpopulation that your
resolution parameter merged into a bigger cluster, you see nothing. If
it shifts half a cluster, the proportion barely moves. The answer
depends on a choice you made before you asked the question.

Two methods here avoid that, in different ways.

[Milo](https://doi.org/10.1038/s41587-021-01033-z) tests overlapping
neighbourhoods of the kNN graph instead of clusters. Each neighbourhood
is a cell and its neighbours, so the resolution is the graph’s rather
than the clustering’s, and a shift that spans part of a cluster shows
up. Counts per neighbourhood per sample go through the same negative
binomial machinery bulk RNA-seq uses.

[MELD](https://doi.org/10.1038/s41587-020-00803-5) does not test
anything. It smooths the condition labels over the graph and returns,
per cell, how likely that cell is under each condition. It is a
continuous score rather than a set of calls, which suits a graded
response better than a discrete one.

They answer the same question and they should agree. At the end of this
vignette they do, which is a better check on both than either provides
alone.

``` r

library(bixverse)
library(bixverse.plots)
library(data.table)
library(SingleCellExperiment)
```

## The data

[Baran-Gale, et al.](https://doi.org/10.1242/dev.183996) profiled mouse
thymic epithelial cells at one, four and sixteen weeks. The thymus
involutes with age, so the cell type proportions genuinely move, which
is what makes this a sensible differential abundance example.

> **A stimulation experiment is a bad Milo example**
>
> It is tempting to reuse a treatment dataset here. Do not. In vitro
> stimulation moves cells a long way in embedding space without moving
> the cell type proportions much, so stimulated and control cells
> separate into different neighbourhoods and almost every neighbourhood
> comes out significant. The result looks spectacular and says nothing
> beyond “the treatment did something”, which you knew.
>
> Differential abundance needs a design where the *composition*
> plausibly changed.

The object carries no gene names at all, with the identifiers sitting in
the `rowData` instead.
[`load_sce()`](https://bixverse.github.io/bixverse/reference/load_sce.html)
falls back to the first metadata column and tells you it did. 336 genes
have no annotation whatsoever and get a generated identifier, which it
also tells you. Both warnings are expected here.

``` r

sce <- qs2::qs_read(download_thymus_ageing())

dir_thymus <- file.path(tempdir(), "thymus")
dir.create(dir_thymus, showWarnings = FALSE, recursive = TRUE)

sc_object <- SingleCells(dir_data = dir_thymus)
sc_object <- load_sce(
  object = sc_object,
  sce = sce,
  sc_qc_param = params_sc_min_quality(
    min_unique_genes = 200L,
    min_lib_size = 500L,
    min_cells = 20L,
    target_size = 1e4
  ),
  .verbose = TRUE
)
#> Pulling the raw counts out of the SingleCellExperiment.
#> Pulling the obs and var data out of the object
#> Warning in flatten(SummarizedExperiment::rowData(sce), rownames(sce), id_label
#> = "gene_id", : No gene names on the object. Using 'ensembl_gene_id' from the
#> metadata instead.
#> Warning in flatten(SummarizedExperiment::rowData(sce), rownames(sce), id_label
#> = "gene_id", : 336 gene(s) have no identifier. Generating one for each.
#> Writing counts to disk.
#> Generating gene-based data.
#>  Converting the cell-based data into the gene-based format.
#> Writing to the DuckDB.
#> Setting internal mapping.

sc_object
#> Single cell experiment (Single Cells).
#>   No cells (original): 69180
#>    To keep n: 69180
#>   No genes: 22719
#>   HVG calculated: FALSE
#>   PCA calculated: FALSE
#>   Other embeddings: none
#>   KNN generated: FALSE
#>   Graph generated: FALSE
#>   MAGIC imputed: none
#>   Residual model: none
#>   Stale artefacts: none
```

Now the design, and there is a trap in it. `samp_id` looks like the
sample. It is not: it is the sequencing run, and every run carries all
three ages, because the ages were hashed together and demultiplexed.

``` r

obs <- sc_object[[]]

table(obs$samp_id, obs$age)
#>          
#>            Wk1 Wk16  Wk4
#>   1stRun1 5160 3798 3902
#>   1stRun2 3360 4199 2355
#>   2ndRun1 4017 3728 4629
#>   2ndRun2 3897 3630 4551
#>   3rdRun1 3263 2981 3771
#>   3rdRun2 3745 3284 4910
```

The sample is the run and the age together, which gives eighteen. Using
`samp_id` as the sample would ask Milo whether abundance differs between
sequencing runs, and every run contains every age, so the answer would
be a flat no.

``` r

sc_object[["sample"]] <- paste(obs$samp_id, obs$age, sep = "_")
obs <- sc_object[[]]

table(obs$sample, obs$age)[1:6, ]
#>               
#>                 Wk1 Wk16  Wk4
#>   1stRun1_Wk1  5160    0    0
#>   1stRun1_Wk16    0 3798    0
#>   1stRun1_Wk4     0    0 3902
#>   1stRun2_Wk1  3360    0    0
#>   1stRun2_Wk16    0 4199    0
#>   1stRun2_Wk4     0    0 2355
```

## The embedding

Milo and MELD both run on the kNN graph, so the usual pipeline comes
first.

``` r

sc_object <- find_hvg_sc(sc_object, hvg_no = 2000L, .verbose = FALSE)
sc_object <- calculate_pca_sc(sc_object, no_pcs = 30L, .verbose = FALSE)
```

The default `k` of 15 is fine for clustering and too small for Milo. A
neighbourhood is the index cell, its `k` neighbours and every cell that
lists it as a neighbour, so it holds at least `k + 1` cells, and those
get spread over the samples. With eighteen samples and `k = 15` the
smallest neighbourhoods have under one cell per sample, and a negative
binomial fitted to counts that are mostly zero or one has very little to
work with.

Rough rule: pick `k` so the average neighbourhood holds at least a few
cells per sample. Eighteen samples and `k = 60` gives around eight here,
the neighbourhoods averaging just under 150 cells.

``` r

sc_object <- find_neighbours_sc(
  sc_object,
  neighbours_params = params_sc_neighbours(
    knn = list(k = 60L)
  ),
  .verbose = TRUE
)
#> 
#> Generating the snn graph.
```

## Milo

Sampling the neighbourhoods and counting the cells per sample is one
call. The counts come back as neighbourhoods by samples, with the
graph-overlap weighting and the k-th neighbour distances taken at the
same time, since all three are functions of the neighbourhood matrix
alone.

``` r

milo_obj <- get_miloR_abundances_sc(
  object = sc_object,
  sample_id_col = "sample",
  miloR_params = params_sc_miloR(prop = 0.1),
  .verbose = TRUE
)

dim(milo_obj$sample_counts)
#> [1] 5120   18
mean(rowSums(milo_obj$sample_counts))
#> [1] 148.1188
```

The test needs a design table with one row per sample, and its rownames
have to cover the sample names on the counts. Blocking on the run is
worth it: every run contributes all three ages, so run-to-run variation
is a nuisance term the model can remove.

``` r

samp_design <- unique(obs[, .(sample, samp_id, age)])

design_df <- data.frame(
  age = samp_design$age,
  run = samp_design$samp_id,
  row.names = samp_design$sample
)
design_df <- design_df[colnames(milo_obj$sample_counts), , drop = FALSE]

table(design_df$age, design_df$run)
#>       
#>        1stRun1 1stRun2 2ndRun1 2ndRun2 3rdRun1 3rdRun2
#>   Wk1        1       1       1       1       1       1
#>   Wk16       1       1       1       1       1       1
#>   Wk4        1       1       1       1       1       1
```

> **Check which coefficient you are testing**
>
> [`test_nhoods()`](https://bixverse.github.io/bixverse/reference/test_nhoods.md)
> defaults to the last column of the design, the way edgeR and limma do.
> With `age` as a factor, R orders the levels alphabetically: `Wk1`,
> `Wk16`, `Wk4`. The last coefficient is therefore **Wk4 against Wk1**,
> not the sixteen week contrast you probably wanted.
>
> Name the coefficient rather than trusting the default.

``` r

milo_obj <- test_nhoods(
  milo_obj,
  design = ~ run + age,
  design_df = design_df,
  coef = "ageWk16"
)

da_res <- get_differential_abundance_res(milo_obj)

da_res[SpatialFDR <= 0.1, .N]
#> [1] 3091
```

``` r

head(da_res[order(PValue), .(Nhood, logFC, F, PValue, FDR, SpatialFDR)], 6)
#>    Nhood    logFC        F       PValue          FDR  SpatialFDR
#>    <int>    <num>    <num>        <num>        <num>       <num>
#> 1:  4421 3.750100 88.53273 1.266891e-13 3.428697e-10 2.45849e-10
#> 2:  1669 3.342651 86.83193 1.815084e-13 3.428697e-10 2.45849e-10
#> 3:  1392 4.018169 84.66892 2.884821e-13 3.428697e-10 2.45849e-10
#> 4:  2119 3.359503 84.00337 3.331486e-13 3.428697e-10 2.45849e-10
#> 5:  3652 2.992114 83.34906 3.840464e-13 3.428697e-10 2.45849e-10
#> 6:  2836 3.484557 83.14170 4.018004e-13 3.428697e-10 2.45849e-10
```

A neighbourhood is not a cell type, so on its own a list of
neighbourhood indices is not much use.
[`add_nhoods_info()`](https://bixverse.github.io/bixverse/reference/add_nhoods_info.md)
tags each with the cell type its cells mostly belong to.

``` r

milo_obj <- add_nhoods_info(milo_obj, cell_info = obs$cluster_annot)
da_res <- get_differential_abundance_res(milo_obj)

sig <- da_res[SpatialFDR <= 0.1]
sig[, direction := ifelse(logFC > 0, "up at Wk16", "down at Wk16")]

dcast(
  sig[, .N, by = .(majority_celltype, direction)],
  majority_celltype ~ direction,
  value.var = "N",
  fill = 0
)[order(-`up at Wk16`)]
#>      majority_celltype down at Wk16 up at Wk16
#>                 <char>        <int>      <int>
#>  1: Intertypical.TEC.1          559        388
#>  2: Intertypical.TEC.2           45        362
#>  3: Intertypical.TEC.4          165        341
#>  4: Intertypical.TEC.3           42        235
#>  5:             mTEC.2          143         55
#>  6:             cTEC.2           44         49
#>  7:             mTEC.1          248         23
#>  8:             mTEC.4            0         21
#>  9:             mTEC.3            0         16
#> 10:             mTEC.6            0         16
#> 11:          New.TEC.2            0         10
#> 12:    PostAire.mTEC.1           20          9
#> 13:              eTEC1            0          7
#> 14:        Tuft.mTEC.2           19          6
#> 15:    PostAire.mTEC.2            3          0
#> 16:       Prolif.TEC.2           93          0
#> 17:       Prolif.TEC.3           95          0
#> 18:         Sca1.TEC.1           11          0
#> 19:        Tuft.mTEC.1            1          0
#> 20:             cTEC.1           36          0
#> 21:             mTEC.5           27          0
#> 22:             mTEC.7            2          0
#>      majority_celltype down at Wk16 up at Wk16
#>                 <char>        <int>      <int>
```

The two proliferating populations are the most strongly depleted of
anything here, which is the clearest ageing signal the tissue has: an
involuting thymus stops making new cells. The intertypical TECs dominate
the enriched side.

The medullary subsets split both ways, so “mTECs go up” would be the
wrong summary to take away. That is the point of testing neighbourhoods
rather than clusters: a cluster level test would have averaged those
subsets into one number and reported whichever direction happened to
win.

### On the embedding

The figure everyone expects from Milo is the neighbourhood graph on a
UMAP. Each neighbourhood sits at its index cell, sized by how many cells
it holds and connected to the neighbourhoods it shares cells with.
Significant ones are coloured by logFC, the rest stay white. The UMAP is
only for the picture, the test above never touched it.

``` r

sc_object <- umap_sc(sc_object, .verbose = FALSE)
#> Warning in .manifold_inputs(object = object, use_knn = use_knn, embd_to_use =
#> embd_to_use, : Using the cached kNN graph with 60 neighbours; `k = 15`,
#> `knn_method` and `nn_params` only apply with `use_knn = FALSE`.
```

``` r

milo_nhood_plot_sc(sc_object, milo_obj, embedding = "umap", alpha = 0.1)
```

![](differential_abundance_files/figure-html/milo-graph-1.png)

`colour_by = "majority_celltype"` swaps the logFC for the annotation
from
[`add_nhoods_info()`](https://bixverse.github.io/bixverse/reference/add_nhoods_info.md),
which helps to read the logFC plot next to it.

``` r

milo_nhood_plot_sc(
  sc_object,
  milo_obj,
  embedding = "umap",
  colour_by = "majority_celltype"
)
```

![](differential_abundance_files/figure-html/milo-graph-ct-1.png)

### On the spatial FDR

Neighbourhoods overlap, so their tests are not independent and a plain
Benjamini-Hochberg adjustment is anti-conservative. Milo’s spatial FDR
weights each p-value by the reciprocal of its connectivity and runs the
step-up on those weights.

``` r

data.table(
  plain_fdr = da_res[FDR <= 0.1, .N],
  spatial_fdr = da_res[SpatialFDR <= 0.1, .N]
)
#>    plain_fdr spatial_fdr
#>        <int>       <int>
#> 1:      3072        3091
```

On this data the two barely differ. That is worth knowing rather than
disappointing: the correction bites when neighbourhoods overlap heavily
and the connectivity varies a lot between them, and here it does not. Do
not assume it is always doing work.

The weighting scheme is a choice. `"k-distance"` weights by the distance
to the k-th neighbour, `"graph-overlap"` by how many cells a
neighbourhood shares with the others. Both are precomputed, so switching
is cheap.

### Grouping neighbourhoods

A few hundred significant neighbourhoods is a lot to read.
[`group_nhoods()`](https://bixverse.github.io/bixverse/reference/group_nhoods.md)
does what miloR’s `groupNhoods()` does: it links significant
neighbourhoods that share cells and move in the same direction, then
runs Louvain on that graph. Anything above the FDR cut-off stays
unassigned and cannot bridge two groups, so an up and a down region next
to each other stay apart.

``` r

milo_obj <- group_nhoods(milo_obj, da_fdr = 0.1)
da_res <- get_differential_abundance_res(milo_obj)

nhood_groups <- da_res[
  !is.na(NhoodGroup),
  .(
    n_nhoods = .N,
    mean_logfc = mean(logFC),
    top_celltype = names(which.max(table(majority_celltype)))
  ),
  by = NhoodGroup
][order(-n_nhoods)]

head(nhood_groups, 8)
#>    NhoodGroup n_nhoods mean_logfc       top_celltype
#>         <int>    <int>      <num>             <char>
#> 1:         11      557   1.750384 Intertypical.TEC.2
#> 2:          2      424   1.782290 Intertypical.TEC.3
#> 3:          4      416  -1.994604 Intertypical.TEC.1
#> 4:          5      383  -1.457052             mTEC.1
#> 5:         10      333   1.808344 Intertypical.TEC.4
#> 6:          6      230  -1.449748 Intertypical.TEC.1
#> 7:          3      196  -1.919110       Prolif.TEC.3
#> 8:          9      169  -1.354779 Intertypical.TEC.4
```

Each group is now a region of the manifold that changed in one
direction. What sets it apart?
[`find_nhood_group_markers_sc()`](https://bixverse.github.io/bixverse/reference/find_nhood_group_markers_sc.md)
pseudobulks the group’s cells per sample against the cells of every
other group in the same sample. A fixed effect per sample absorbs the
age, and what is left is the group itself. Cells in two groups sit on
neither side.

The groups came out of differential abundance on the same data, so treat
the p-values as exploratory: the test has no idea how the groups were
picked.

``` r

hvgs <- get_gene_names_from_idx(
  sc_object,
  get_hvg(sc_object),
  rust_based = TRUE
)
largest <- nhood_groups$NhoodGroup[1]

group_markers <- find_nhood_group_markers_sc(
  sc_object,
  milo_obj,
  group = largest,
  gene_ids = hvgs,
  .verbose = FALSE
)

head(group_markers[fdr <= 0.05][order(-log_fc)], 10)
#>                gene_id   log_fc   log_cpm    f_stat      p_value          fdr
#>                 <char>    <num>     <num>     <num>        <num>        <num>
#>  1: ENSMUSG00000026043 6.140847  9.907139  726.8236 6.202280e-23 2.650441e-21
#>  2: ENSMUSG00000020676 6.048341 15.294683 2289.0080 2.107365e-30 1.034793e-27
#>  3: ENSMUSG00000021508 5.875059 10.910471 2441.1490 7.952159e-31 7.646001e-28
#>  4: ENSMUSG00000052974 5.372047 11.627789 2229.3236 3.145353e-30 1.209703e-27
#>  5: ENSMUSG00000089901 5.236584 12.643456 2685.6469 1.866310e-31 3.588915e-28
#>  6: ENSMUSG00000035783 5.188613 14.568520 2285.8124 2.152457e-30 1.034793e-27
#>  7: ENSMUSG00000018339 5.045262 13.301064 1344.9641 6.444109e-27 1.032669e-24
#>  8: ENSMUSG00000046167 5.030842  4.881395  234.1846 7.292575e-16 7.459373e-15
#>  9: ENSMUSG00000039476 4.989875  5.947718  491.5617 2.088718e-20 5.502198e-19
#> 10: ENSMUSG00000040809 4.747160 10.217951  358.9900 1.702756e-18 3.031851e-17
```

[`test_nhood_group_dge_sc()`](https://bixverse.github.io/bixverse/reference/test_nhood_group_dge_sc.md)
asks the other question: within one group, which genes change with age?
Same design as the abundance test, one pseudobulk per sample.

``` r

group_dge <- test_nhood_group_dge_sc(
  sc_object,
  milo_obj,
  group = largest,
  design = ~ run + age,
  design_df = design_df,
  coef = "ageWk16",
  gene_ids = hvgs,
  .verbose = FALSE
)

head(group_dge[order(p_value)], 6)
#>               gene_id     log_fc   log_cpm    f_stat      p_value          fdr
#>                <char>      <num>     <num>     <num>        <num>        <num>
#> 1: ENSMUSG00000040118  1.5122761  8.029421 225.95295 3.232597e-10 2.046234e-07
#> 2: ENSMUSG00000020676  1.0177731 14.960679 197.14386 8.134158e-10 2.574461e-07
#> 3: ENSMUSG00000026989  0.8346079 12.330008 140.61524 7.763891e-09 1.638181e-06
#> 4: ENSMUSG00000030717  1.0938794 10.032264 125.98126 1.595959e-08 2.525605e-06
#> 5: ENSMUSG00000033585 -1.5071997  7.008931  96.56412 8.856585e-08 1.121244e-05
#> 6: ENSMUSG00000000184 -0.5967628 10.876131  88.30402 1.550922e-07 1.636223e-05
```

## MELD

MELD needs no design and no neighbourhood sampling. Hand it the
condition column and it smooths the indicator over the graph.

``` r

meld_res <- meld_sc(
  object = sc_object,
  sample_id_col = "age",
  .verbose = FALSE
)

dim(meld_res$norm_scores)
#> [1] 69180     3
head(round(meld_res$norm_scores, 3), 4)
#>                                             Wk1  Wk16   Wk4
#> Ageing_ZsG_1stRun1_HTO_AAACCCAAGATAGCAT-1 0.298 0.387 0.315
#> Ageing_ZsG_1stRun1_HTO_AAACCCAAGCTGACCC-1 0.495 0.182 0.323
#> Ageing_ZsG_1stRun1_HTO_AAACCCAAGGGAGAAT-1 0.345 0.353 0.302
#> Ageing_ZsG_1stRun1_HTO_AAACCCACAAGACCGA-1 0.196 0.496 0.308
```

The normalised scores are clamped at zero and L1 normalised per cell, so
each row is a likelihood over the three ages. A cell sitting at 0.6 for
Wk16 lives in a part of the manifold that is enriched for sixteen week
old thymus.

Averaging per cell type turns that into something readable.

``` r

meld_dt <- data.table(
  cluster = obs$cluster_annot,
  as.data.table(meld_res$norm_scores)
)

per_celltype <- meld_dt[, lapply(.SD, mean), by = cluster]

head(per_celltype[order(-Wk16)], 8)
#>               cluster       Wk1      Wk16       Wk4
#>                <char>     <num>     <num>     <num>
#> 1:             mTEC.6 0.1771155 0.5681600 0.2547245
#> 2:             mTEC.4 0.2855769 0.4333095 0.2811136
#> 3: Intertypical.TEC.2 0.2703627 0.4047326 0.3249047
#> 4: Intertypical.TEC.4 0.3056957 0.3968837 0.2974205
#> 5:          New.TEC.2 0.3010389 0.3924594 0.3065017
#> 6:             mTEC.3 0.3254504 0.3683630 0.3061866
#> 7: Intertypical.TEC.3 0.2877452 0.3647165 0.3475383
#> 8:          New.TEC.1 0.3712567 0.3629481 0.2657952
```

## Do they agree

They are different methods on the same graph, so this is a real check
rather than a formality. Milo’s mean log fold change per cell type
against MELD’s mean Wk16 likelihood per cell type.

``` r

milo_per_ct <- sig[,
  .(milo_logfc = mean(logFC)),
  by = .(cluster = majority_celltype)
]
comparison <- merge(per_celltype, milo_per_ct, by = "cluster")

comparison[order(-milo_logfc), .(cluster, Wk1, Wk16, milo_logfc)]
#>                cluster       Wk1      Wk16 milo_logfc
#>                 <char>     <num>     <num>      <num>
#>  1:             mTEC.6 0.1771155 0.5681600  1.8318736
#>  2: Intertypical.TEC.2 0.2703627 0.4047326  1.6252137
#>  3:             mTEC.3 0.3254504 0.3683630  1.3882649
#>  4: Intertypical.TEC.3 0.2877452 0.3647165  1.3736653
#>  5:             mTEC.4 0.2855769 0.4333095  1.1347464
#>  6:              eTEC1 0.3353540 0.3468850  0.9948532
#>  7:          New.TEC.2 0.3010389 0.3924594  0.9687086
#>  8: Intertypical.TEC.4 0.3056957 0.3968837  0.7252857
#>  9:             cTEC.2 0.3055970 0.3373262  0.2119255
#> 10: Intertypical.TEC.1 0.3343380 0.3136782 -0.4781484
#> 11:             mTEC.2 0.3794624 0.2840831 -0.5272524
#> 12:    PostAire.mTEC.1 0.3753246 0.2747544 -0.5335411
#> 13:        Tuft.mTEC.2 0.3230802 0.2527809 -0.7392843
#> 14:    PostAire.mTEC.2 0.3359552 0.3439315 -1.0786158
#> 15:             mTEC.5 0.4041101 0.2327680 -1.1244649
#> 16:        Tuft.mTEC.1 0.3345522 0.2984122 -1.1355473
#> 17:             mTEC.7 0.3852279 0.2806545 -1.3142680
#> 18:             mTEC.1 0.4463786 0.2144301 -1.3338357
#> 19:         Sca1.TEC.1 0.4224206 0.1967160 -1.4868336
#> 20:             cTEC.1 0.4648836 0.2660790 -1.5991863
#> 21:       Prolif.TEC.2 0.4804889 0.1792038 -1.7230453
#> 22:       Prolif.TEC.3 0.5147081 0.1555746 -2.0714114
#>                cluster       Wk1      Wk16 milo_logfc
#>                 <char>     <num>     <num>      <num>
```

``` r

cor(comparison$Wk16, comparison$milo_logfc, method = "spearman")
#> [1] 0.9096556
```

Strong agreement, and the disagreements are informative rather than
embarrassing. Milo tests neighbourhoods and reports only the ones that
clear a threshold, so a cell type that shifted a little everywhere can
score low on the Milo axis while MELD still registers the shift. The two
are measuring related but not identical things.

## The cluster level answer

The intro was rude about counting cells per cluster. Worth running
anyway: it is the answer a reviewer will ask for, and when it agrees
with Milo you have lost nothing.
[`test_proportions_sc()`](https://bixverse.github.io/bixverse/reference/test_proportions_sc.md)
is edgeR’s quasi-binomial test (`binQLFit()` and `binQLFTest()`, new in
edgeR 5): per sample, the cells of each annotated population out of the
sample’s total, with the samples as the replicates. No normalisation,
the totals are the binomial weights, and the same design as Milo goes
in.

``` r

props <- test_proportions_sc(
  sc_object,
  sample_col = "sample",
  group_col = "cluster_annot",
  design = ~ run + age,
  design_df = design_df,
  coef = "ageWk16"
)

props[order(p_value)]
#>                  group       log_or         prop       f_stat      p_value
#>                 <char>        <num>        <num>        <num>        <num>
#>  1:       Prolif.TEC.3 -2.119540661 0.0168545822 57.670028632 5.312331e-06
#>  2: Intertypical.TEC.2  0.769022947 0.1412691529 47.698191385 1.394808e-05
#>  3:       Prolif.TEC.2 -1.552601872 0.0194564903 32.489961431 8.823685e-05
#>  4:             mTEC.1 -1.240941426 0.0608268286 23.083213680 3.950060e-04
#>  5:             mTEC.6  1.882908513 0.0013298641 17.036153256 7.275858e-04
#>  6:             mTEC.4  0.727349569 0.0072419775 14.681475015 2.132702e-03
#>  7: Intertypical.TEC.3  0.417174373 0.0970222608  8.804676792 1.142261e-02
#>  8:             cTEC.1 -1.341402069 0.0078346343  7.691828031 1.645909e-02
#>  9:         Sca1.TEC.1 -1.006703435 0.0029488291  7.379127502 1.796724e-02
#> 10: Intertypical.TEC.4  0.381528442 0.1790257300  7.407763380 1.811846e-02
#> 11:          New.TEC.2  0.542414581 0.0100462561  5.314484845 3.854266e-02
#> 12:             mTEC.2 -0.376330903 0.0903006649  4.924383521 4.587938e-02
#> 13:             mTEC.3  0.479657587 0.0107979185  4.862478860 4.632541e-02
#> 14:             mTEC.5 -0.852017636 0.0181266262  4.742399204 4.947952e-02
#> 15:       Prolif.TEC.1 -0.757043882 0.0007516623  2.224604095 1.574999e-01
#> 16:    PostAire.mTEC.1 -0.329723177 0.0131830009  2.242774568 1.584598e-01
#> 17:        Tuft.mTEC.1 -0.400315063 0.0056663776  1.360747727 2.646743e-01
#> 18:        Tuft.mTEC.2 -0.164531003 0.0146863255  0.293997348 5.973030e-01
#> 19:             mTEC.7 -0.232488892 0.0023995374  0.260953420 6.181762e-01
#> 20:             cTEC.2 -0.173610377 0.0321769297  0.242233639 6.312152e-01
#> 21:              eTEC1  0.152712800 0.0037294016  0.227884858 6.411656e-01
#> 22:    PostAire.mTEC.2 -0.109028241 0.0047412547  0.168322114 6.883924e-01
#> 23: Intertypical.TEC.1 -0.047709578 0.2522549870  0.130794273 7.237112e-01
#> 24:          New.TEC.1 -0.005611765 0.0073287077  0.002132568 9.638794e-01
#>                  group       log_or         prop       f_stat      p_value
#>                 <char>        <num>        <num>        <num>        <num>
#>              fdr
#>            <num>
#>  1: 0.0001274959
#>  2: 0.0001673769
#>  3: 0.0007058948
#>  4: 0.0023700358
#>  5: 0.0034924119
#>  6: 0.0085308079
#>  7: 0.0391632352
#>  8: 0.0434842971
#>  9: 0.0434842971
#> 10: 0.0434842971
#> 11: 0.0840930836
#> 12: 0.0848220271
#> 13: 0.0848220271
#> 14: 0.0848220271
#> 15: 0.2376896257
#> 16: 0.2376896257
#> 17: 0.3736578944
#> 18: 0.7327606713
#> 19: 0.7327606713
#> 20: 0.7327606713
#> 21: 0.7327606713
#> 22: 0.7509735625
#> 23: 0.7551769384
#> 24: 0.9638793605
#>              fdr
#>            <num>
```

Proportions are compositional: when one population grows the others have
to shrink, so every hit here is relative to the sample total. A
population that stood still while a neighbour exploded comes out
depleted. If you have a better denominator (every cell before QC, say),
put it in `design_df` and pass `denominator_col`.

Want only the populations that moved by a margin worth talking about?
`lor` sets a log2 odds ratio threshold, so a small but very consistent
shift no longer makes the cut. Milo and pseudobulk differential
expression have the same thing as `lfc`.

``` r

props_lor <- test_proportions_sc(
  sc_object,
  sample_col = "sample",
  group_col = "cluster_annot",
  design = ~ run + age,
  design_df = design_df,
  coef = "ageWk16",
  binomial_params = params_edger_binomial(lor = 1)
)

data.table(
  any_change = props[fdr <= 0.05, .N],
  above_twofold = props_lor[fdr <= 0.05, .N]
)
#>    any_change above_twofold
#>         <int>         <int>
#> 1:         10             1
```

## Expression within neighbourhoods

Abundance is half the story. A region can keep its size and still change
what it expresses. [MiloDE](https://doi.org/10.1186/s13059-024-03334-3)
tests expression within each neighbourhood: pseudobulk the cells of a
neighbourhood per sample, run edgeR, repeat for the next one. No
clustering anywhere, again.

Two things change against the abundance test. The neighbourhoods are
second order, every cell within two edges of the index cell, which gives
each pseudobulk enough cells to be worth fitting. That makes them big,
so a smaller `k` than the 60 above. And because they overlap heavily,
[`filter_nhoods()`](https://bixverse.github.io/bixverse/reference/filter_nhoods.md)
thins them to a greedy cover of the cells first, so the fits go to
neighbourhoods that add something.

``` r

sc_object <- find_neighbours_sc(
  sc_object,
  neighbours_params = params_sc_neighbours(knn = list(k = 20L)),
  .verbose = FALSE
)

milo_second <- get_miloR_abundances_sc(
  object = sc_object,
  sample_id_col = "sample",
  miloR_params = params_sc_miloR(prop = 0.1),
  order = "second",
  .verbose = FALSE
)

keep <- filter_nhoods(milo_second)

c(
  all = nrow(milo_second$sample_counts),
  kept = length(keep),
  mean_cells = round(mean(rowSums(milo_second$sample_counts[keep, ])))
)
#>        all       kept mean_cells 
#>       5120        413        575
```

One edgeR fit per neighbourhood, so hand it a gene set: the HVGs here. A
sample with fewer than three cells in a neighbourhood drops out of that
fit. A neighbourhood that cannot support the design is skipped and says
why in `status`.

``` r

milo_de <- de_nhoods_sc(
  sc_object,
  milo_second,
  design = ~ run + age,
  design_df = design_df,
  nhoods = keep,
  coef = "ageWk16",
  gene_ids = hvgs
)

milo_de$nhoods[, .N, by = status]
#>            status     N
#>            <char> <int>
#> 1:         tested   408
#> 2: rank_deficient     5
```

Every gene gets two corrections. `FDR` is Benjamini-Hochberg across the
genes of one neighbourhood. `SpatialFDR` runs across the neighbourhoods
that tested the gene, weighted by their overlap as Milo does for
abundance. Filter on the second when the question is where on the
manifold a gene changes.

``` r

head(
  milo_de$results[
    SpatialFDR <= 0.1,
    .(n_nhoods = .N, mean_logfc = mean(logFC)),
    by = gene_id
  ][order(-n_nhoods)],
  10
)
#>                gene_id n_nhoods mean_logfc
#>                 <char>    <int>      <num>
#>  1: ENSMUSG00000044349      206   1.261591
#>  2: ENSMUSG00000004951      184   1.292390
#>  3: ENSMUSG00000044678      166   2.037455
#>  4: ENSMUSG00000021250      164   1.004928
#>  5: ENSMUSG00000032085      162  -1.209574
#>  6: ENSMUSG00000026989      156   1.062560
#>  7: ENSMUSG00000068220      150  -1.359533
#>  8: ENSMUSG00000020676      143   1.538137
#>  9: ENSMUSG00000000184      142  -1.472272
#> 10: ENSMUSG00000026728      135  -1.028479
```

## Which one to reach for

Milo when you want calls with error control: a list of regions that
changed, with p-values you can defend and a multiple testing correction
that accounts for the overlap. It needs a real design, enough samples to
fit a negative binomial, and a `k` large enough that the counts are not
mostly zero.

MELD when the response is graded, when you want a per-cell score to
carry into downstream analysis, or when the design is too thin for a
test. It gives you no p-values, which is a feature when you have four
samples and would only have been fooling yourself.

Running both costs almost nothing once the graph is built, and their
agreement is the most useful diagnostic either one has. Add
[`test_proportions_sc()`](https://bixverse.github.io/bixverse/reference/test_proportions_sc.md)
when the annotation is good and someone will ask for the cluster level
answer.

## Where next

The other half of this is differential *expression* with the same donor
structure, which has its own
[vignette](https://bixverse.github.io/bixverse/articles/differential_expression.html).
MiloDE above covers the neighbourhood level, the pseudobulk and NEBULA
routes there the cell type level.
