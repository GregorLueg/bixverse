# Gene set analysis and GRN inference on PBMCs

## Intro

This vignette demonstrates the gene set scoring, spatial
autocorrelation, and gene regulatory network (GRN) inference methods
available in `bixverse`. It picks up where the [PBMC
vignette](https://bixverse.github.io/bixverse/articles/pbmc_single_cell.html)
left off: QC, normalisation, PCA, nearest neighbours, clustering and
UMAP are all assumed to be done already. If you have not read the
[design
choices](https://bixverse.github.io/bixverse/articles/design_single_cell.html)
and the [introductory
vignette](https://bixverse.github.io/bixverse/articles/thinking_single_cell.html),
please do so first.

The methods fall into four broad categories:

- The first, module scores, AUCell, UCell and VISION, takes
  *pre-defined* gene sets and scores them per cell. ULM and MLM do the
  same for signed networks and show up after SCENIC, scoring its
  TF-to-gene links.
- The second, Hotspot and SCENIC, *discovers* gene programmes and
  regulatory relationships from the data itself.
- The third, NMF, also *discovers* gene programmes and regulatory
  relationships via matrix factorisation which is different from SCENIC
  and Hotspot.
- The fourth, LDA, is a topic model over a binary matrix. It picks up
  where SCENIC leaves off: binarise the regulon activity, then sort the
  TFs into topics.

We use the PBMC3k dataset throughout. At 2,700 cells this is likely too
small for the GRN methods to produce biologically meaningful results,
but it is large enough to show the API and the workflow end to end. On
real datasets with tens of thousands of cells the same code applies
unchanged.

``` r

library(bixverse)
library(bixverse.plots)
library(ggplot2)
library(data.table)
#> 
#> Attaching package: 'data.table'
#> The following object is masked from 'package:base':
#> 
#>     %notin%
library(magrittr)
```

### Rebuilding the processed object

We reconstruct the processed `SingleCells` object from the PBMC
vignette. The chunk is hidden for brevity: it downloads the data, runs
QC, HVG selection, PCA, neighbour computation, Leiden clustering and
UMAP.

Rebuild the PBMC3k object (click to expand)

``` r

pbmc3k_path <- download_pbmc3k()
tempdir_pbmc <- tempdir()

sc_object <- SingleCells(dir_data = tempdir_pbmc)
mtx_io_params <- get_cell_ranger_params(pbmc3k_path)

sc_object <- load_mtx(
  object = sc_object,
  sc_mtx_io_param = mtx_io_params,
  .verbose = FALSE
)

setnames_sc(sc_object, table = "var", old = "column1", new = "gene_symbol")

var <- get_sc_var(sc_object)
ensembl_to_symbol <- setNames(var$gene_symbol, var$gene_id)
symbol_to_ensembl <- setNames(var$gene_id, var$gene_symbol)

# gene set proportions for QC
gs_of_interest <- list(
  MT = var[grepl("^MT-", gene_symbol), gene_id],
  Ribo = var[grepl("^RPS|^RPL", gene_symbol), gene_id]
)
sc_object <- gene_set_proportions_sc(
  sc_object,
  gs_of_interest,
  streaming = FALSE,
  .verbose = FALSE
)

# MAD QC
qc_df <- sc_object[[c("cell_id", "lib_size", "nnz", "MT")]]
metrics <- list(
  log10_lib_size = log10(qc_df$lib_size),
  log10_nnz = log10(qc_df$nnz),
  MT = qc_df$MT
)
directions <- c(
  log10_lib_size = "twosided",
  log10_nnz = "twosided",
  MT = "above"
)
qc <- run_cell_qc(
  metrics = metrics,
  cells_to_keep = get_cells_to_keep(sc_object),
  directions = directions,
  threshold = 3
)
sc_object[["outlier"]] <- qc$combined
cells_to_keep <- qc_df[!qc$combined, cell_id]
sc_object <- set_cells_to_keep(sc_object, cells_to_keep)

# HVG, PCA, neighbours, clustering, UMAP
sc_object <- find_hvg_sc(sc_object, hvg_no = 2000L, .verbose = FALSE)
sc_object <- calculate_pca_sc(sc_object, no_pcs = 30L, sparse_svd = TRUE)
#> Using sparse SVD solving on scaled data on 2000 HVG.
sc_object <- find_neighbours_sc(
  sc_object,
  neighbours_params = params_sc_neighbours(
    knn = list(knn_method = "exhaustive")
  )
)
#> 
#> Generating the snn graph.
sc_object <- find_clusters_sc(sc_object, res = 1.5, name = "leiden_clusters")
#> Running leiden clustering at resolution 1.5.
sc_object <- umap_sc(sc_object, knn_method = "annoy")
#> Running UMAP.

# UMAP coordinates for reuse
umap_dt <- extract_embedding_data(sc_object, embedding = "umap")
setnames(
  umap_dt,
  old = c("dim_1", "dim_2"),
  new = c("umap_1", "umap_2"),
  skip_absent = TRUE
)
```

## Gene set scoring

### Module scores

The simplest approach to gene set activity is the module score from
[Tirosh et
al. (2016)](https://www.science.org/doi/10.1126/science.aad0501): for
each cell, compute the mean expression of the gene set and subtract the
mean expression of a size-matched control set drawn from the same
expression bins. We will just use some lineage-specific genes to have
pretty visualisations.

``` r

lineage_sets <- list(
  `T cell` = symbol_to_ensembl[c(
    "CD3D",
    "CD3E",
    "CD3G",
    "CD2",
    "IL7R",
    "CD7",
    "LEF1",
    "TCF7",
    "LTB",
    "TRAC"
  )],
  `Cytotoxic NK` = symbol_to_ensembl[c(
    "NKG7",
    "GNLY",
    "GZMA",
    "GZMB",
    "GZMH",
    "PRF1",
    "CST7",
    "KLRD1",
    "KLRB1",
    "FGFBP2"
  )],
  `B cell` = symbol_to_ensembl[c(
    "CD79A",
    "CD79B",
    "MS4A1",
    "BANK1",
    "IGHM",
    "IGHD",
    "CD74",
    "HLA-DQA1",
    "TCL1A",
    "VPREB3"
  )],
  `Monocyte` = symbol_to_ensembl[c(
    "CD14",
    "LYZ",
    "S100A8",
    "S100A9",
    "S100A12",
    "CST3",
    "FCN1",
    "VCAN",
    "MNDA",
    "TYROBP"
  )]
)

# drop any NAs
lineage_sets <- lapply(lineage_sets, function(x) x[!is.na(x)])

module_scores <- module_scores_sc(
  object = sc_object,
  gs_list = lineage_sets,
  .verbose = FALSE
)

# you need to unclass here
ms_dt <- as.data.table(unclass(module_scores), keep.rownames = "cell_id")
ms_dt <- merge(ms_dt, umap_dt, by = "cell_id")

ms_long <- melt(
  ms_dt,
  id.vars = c("cell_id", "umap_1", "umap_2"),
  measure.vars = names(lineage_sets),
  variable.name = "phase",
  value.name = "score"
)

# scale the scores to make them more comparable across
ms_long[,
  score_scaled := (score - min(score)) / (max(score) - min(score)),
  by = phase
]

ggplot(ms_long, aes(x = umap_1, y = umap_2)) +
  geom_point(aes(colour = score_scaled), size = 0.3) +
  scale_colour_viridis_c() +
  facet_wrap(~phase, ncol = 2) +
  theme_bw() +
  labs(colour = "Module\nscore\n(scaled)")
```

![](bag_of_genes_single_cells_files/figure-html/module-scores-1.png)

Module scores for lineage genes projected onto UMAP

Let’s imagine you want to add the scores to the internal DB. There are
helpers for this, too. The
[`get_data()`](https://bixverse.github.io/bixverse/reference/get_data.md)
helper in combination with
[`add_sc_new_obs()`](https://bixverse.github.io/bixverse/reference/add_sc_new_obs.md)
does the job.

``` r

sc_object <- add_sc_new_obs(
  object = sc_object,
  obs_data = get_data(module_scores)
)

head(sc_object)
#>    cell_idx          cell_id   nnz lib_size to_keep          MT      Ribo
#>       <num>           <char> <num>    <num>  <lgcl>       <num>     <num>
#> 1:        1 AAACATACAACCAC-1   778     2418    TRUE 0.030190241 0.4371381
#> 2:        2 AAACATTGAGCTAC-1  1346     4896    TRUE 0.037990198 0.4246323
#> 3:        3 AAACATTGATCAGC-1  1126     3144    TRUE 0.008905852 0.3171120
#> 4:        4 AAACCGTGCTTCCG-1   953     2632    TRUE 0.017477203 0.2431611
#> 5:        5 AAACCGTGTATGCG-1   520      979    TRUE 0.012257406 0.1491318
#> 6:        6 AAACGCACTGGTAC-1   779     2154    TRUE 0.016713092 0.3635097
#>    outlier leiden_clusters     T cell Cytotoxic NK     B cell   Monocyte
#>     <lgcl>           <int>      <num>        <num>      <num>      <num>
#> 1:   FALSE               0  0.4200122   -0.2183525 -0.2555881 -0.7102988
#> 2:   FALSE               2 -0.6065122   -0.4185905  1.3588657 -0.6483604
#> 3:   FALSE               0  0.3627470   -0.3342708 -0.3331805 -0.6305007
#> 4:   FALSE               3 -1.0204870   -0.2178503  0.1268660  1.2985370
#> 5:   FALSE               6 -0.5453056    1.8618100 -0.1233372 -0.4329329
#> 6:   FALSE               0 -0.1128012   -0.4933720 -0.2151754 -0.6869632
```

As we can appreciate, this has now added the new columns.

### AUCell

[AUCell](https://www.nature.com/articles/nmeth.4463) ranks genes within
each cell by expression and summarises where the gene set lands in that
ranking. More robust to outliers than a simple mean. `bixverse` gives
you three statistics via
[`params_sc_aucell()`](https://bixverse.github.io/bixverse/reference/params_sc_aucell.md),
all reading the same ranking but weighting it differently:

- `"recovery"`, the default, is the recovery-curve AUC under a rank
  cutoff, i.e. what Aibar et al. published. Top-heavy: only genes inside
  the top `max_rank` contribute, so it is the sharper instrument for
  marker sets and the one to use for SCENIC.
- `"wilcox"` is the AUC from the Mann-Whitney U statistic over the full
  ranking. Its null sits at 0.5 whatever the gene set size, which makes
  it a safe pick for pathway activity, but the flatter score does not
  split into on/off populations.
- `"ap"` is average precision. Most top-heavy of the three, but its null
  tracks gene set prevalence, so don’t compare raw values across sets of
  different size unless you switch `standardise` on.

We use the `"wilcox"` here.

``` r

auc_scores <- aucell_sc(
  object = sc_object,
  gs_list = lineage_sets,
  aucell_params = params_sc_aucell(auc_type = "wilcox"),
  .verbose = FALSE
)

auc_dt <- as.data.table(unclass(auc_scores), keep.rownames = "cell_id")
auc_dt <- merge(auc_dt, umap_dt, by = "cell_id")

auc_long <- melt(
  auc_dt,
  id.vars = c("cell_id", "umap_1", "umap_2"),
  measure.vars = names(lineage_sets),
  variable.name = "phase",
  value.name = "auc"
)

ggplot(auc_long, aes(x = umap_1, y = umap_2)) +
  geom_point(aes(colour = auc), size = 0.3) +
  scale_colour_viridis_c() +
  facet_wrap(~phase) +
  theme_bw() +
  labs(colour = "AUC")
```

![](bag_of_genes_single_cells_files/figure-html/aucell-1.png)

AUCell scores for lineage genes projected onto UMAP

### UCell

[UCell](https://doi.org/10.1093/bioinformatics/btag055) is a close
cousin of the `"wilcox"` AUC: a Mann-Whitney U over the within-cell gene
ranks, scaled to `[0, 1]`. The twist is the rank cap `max_rank`. Only
detected genes get a rank; anything past the cap, and every undetected
gene, sits at the cap. So the long tail of zeros can’t wash out the
signal, and the score of a cell doesn’t depend on what else is in the
data. The authors suggest setting `max_rank` to about the median number
of detected genes per cell.

``` r

plot_scores <- function(scores, label) {
  dt <- as.data.table(unclass(scores), keep.rownames = "cell_id")
  dt <- melt(
    merge(dt, umap_dt, by = "cell_id"),
    id.vars = c("cell_id", "umap_1", "umap_2"),
    measure.vars = colnames(scores),
    variable.name = "gene_set",
    value.name = "score"
  )

  ggplot(dt, aes(x = umap_1, y = umap_2)) +
    geom_point(aes(colour = score), size = 0.3) +
    scale_colour_viridis_c() +
    facet_wrap(~gene_set) +
    theme_bw() +
    labs(colour = label)
}

median_nnz <- as.integer(median(qc_df[cell_id %in% cells_to_keep, nnz]))
ucell_params <- params_sc_ucell(max_rank = median_nnz)

ucell_scores <- ucell_sc(
  object = sc_object,
  gs_list = lineage_sets,
  ucell_params = ucell_params,
  .verbose = FALSE
)

plot_scores(ucell_scores, "UCell")
```

![](bag_of_genes_single_cells_files/figure-html/ucell-1.png)

UCell scores for lineage genes projected onto UMAP

#### Signed gene sets

UCell also takes positive and negative genes in one signature and
returns `max(0, score(pos) - w_neg * score(neg))`. Handy when two
populations share a programme: the cytotoxic NK markers also pick up
cytotoxic T cells, and subtracting the T cell genes should leave the NK
cells. The same `pos`/`neg` shape works in
[`aucell_sc()`](https://bixverse.github.io/bixverse/reference/aucell_sc.md),
as long as `standardise` stays off.

``` r

signed_sets <- list(
  `Cytotoxic NK` = list(pos = lineage_sets[["Cytotoxic NK"]]),
  `Cytotoxic NK, not T` = list(
    pos = lineage_sets[["Cytotoxic NK"]],
    neg = lineage_sets[["T cell"]]
  )
)

signed_scores <- ucell_sc(
  object = sc_object,
  gs_list = signed_sets,
  ucell_params = ucell_params,
  .verbose = FALSE
)

plot_scores(signed_scores, "UCell")
```

![](bag_of_genes_single_cells_files/figure-html/ucell-signed-1.png)

UCell scores with and without the T cell genes as negatives

### Smoothing scores over the kNN

Single cell data are sparse, so per-cell scores are noisy and small
marker sets leave plenty of cells at exactly zero.
[`smooth_scores_sc()`](https://bixverse.github.io/bixverse/reference/smooth_scores_sc.md)
turns each cell into the weighted mean of itself and its neighbours, the
r-th neighbour weighted `(1 - decay)^r`. `decay = 0` is the plain
neighbourhood mean, `decay = 1` does nothing. It takes any score matrix
(UCell, AUCell, module scores) and uses the kNN that
[`find_neighbours_sc()`](https://bixverse.github.io/bixverse/reference/find_neighbours_sc.md)
cached. The columns come back with a `_knn` suffix, so both versions can
sit in obs.

``` r

ucell_smoothed <- smooth_scores_sc(
  object = sc_object,
  scores = ucell_scores,
  k = 10L,
  decay = 0.1
)

plot_scores(ucell_smoothed, "UCell\n(smoothed)")
```

![](bag_of_genes_single_cells_files/figure-html/ucell-smoothed-1.png)

UCell scores smoothed over the kNN graph

How many cells sit at exactly zero, before and after:

``` r

data.table(
  gene_set = colnames(ucell_scores),
  zero_raw = colMeans(unclass(ucell_scores) == 0),
  zero_smoothed = colMeans(unclass(ucell_smoothed) == 0)
)
#>        gene_set  zero_raw zero_smoothed
#>          <char>     <num>         <num>
#> 1:       T cell 0.1297189    0.00000000
#> 2: Cytotoxic NK 0.5068273    0.02449799
#> 3:       B cell 0.1156627    0.00000000
#> 4:     Monocyte 0.1807229    0.00000000
```

### VISION with spatial autocorrelation

Scoring gene sets is useful, but a natural follow-up question is: *are
these scores spatially structured on the cell neighbourhood graph, or
just noise?*
[VISION](https://www.nature.com/articles/s41467-019-12235-0) provides a
permutation-based test of spatial autocorrelation (Geary’s C) on the kNN
graph. Gene sets with significant autocorrelation are those whose
activity varies smoothly across cell neighbourhoods, a strong indication
that the signal is biologically meaningful rather than random.

VISION expects gene sets in a signed format with `pos` and (optionally)
`neg` components. In the case of our cell lineage genes, we could use
the other cell type’s markers as negatives, but we will just leave it
blank here.

``` r

vision_gs <- lapply(lineage_sets, function(genes) list(pos = genes))

vision_res <- vision_w_autocor_sc(
  object = sc_object,
  gs_list = vision_gs,
  embd_to_use = "pca",
  vision_params = params_sc_vision(n_perm = 500L),
  .verbose = FALSE
)

head(vision_res$auto_cor_dt)
#>    gene_set_name  auto_cor       p_val         fdr
#>           <char>     <num>       <num>       <num>
#> 1:        T cell 0.7722857 0.001996008 0.003992016
#> 2:  Cytotoxic NK 0.4605682 0.017964072 0.017964072
#> 3:        B cell 0.6079578 0.005988024 0.007984032
#> 4:      Monocyte 0.6074405 0.001996008 0.003992016
```

Unsurprisingly, all of these gene sets show highly significant spatial
correlation.

## Hotspot

Where the methods above test *pre-defined* gene sets, Hotspot ([DeTomaso
& Yosef,
2021](https://www.cell.com/cell-systems/fulltext/S2405-4712(21)00114-9))
discovers gene programmes *de novo* by testing each gene for spatial
autocorrelation on the kNN graph and then grouping the significant genes
by their local correlation structure.

### Gene autocorrelation

The first step computes Geary’s C for every gene against the neighbour
graph. Genes with significant autocorrelation are those whose expression
varies smoothly across neighbouring cells, i.e., genes that mark
spatially coherent programmes.

``` r

hotspot_autocor <- hotspot_autocor_sc(
  object = sc_object,
  .verbose = FALSE
)

hotspot_autocor[, gene_symbol := ensembl_to_symbol[gene_id]]

head(hotspot_autocor[order(fdr)], 25L)
#>             gene_id  gearys_c   z_score  pval   fdr  gene_symbol
#>              <char>     <num>     <num> <num> <num>       <char>
#>  1: ENSG00000162444 0.2836770  43.79258     0     0         RBP7
#>  2: ENSG00000142676 0.2259659  45.55898     0     0        RPL11
#>  3: ENSG00000126709 0.2790734  41.43810     0     0         IFI6
#>  4: ENSG00000119535 0.3052772  54.66907     0     0        CSF3R
#>  5: ENSG00000234184 0.2899699  46.08349     0     0 RP5-887A10.1
#>  6: ENSG00000122406 0.2416131  39.03294     0     0         RPL5
#>  7: ENSG00000155366 0.4086644  43.81197     0     0         RHOC
#>  8: ENSG00000163131 0.4445880  62.75174     0     0         CTSS
#>  9: ENSG00000163191 0.4440960  64.86522     0     0      S100A11
#> 10: ENSG00000163220 0.7051990 130.27544     0     0       S100A9
#> 11: ENSG00000143546 0.6803735 152.81352     0     0       S100A8
#> 12: ENSG00000197956 0.5936436 103.84288     0     0       S100A6
#> 13: ENSG00000196154 0.6354455  98.58724     0     0       S100A4
#> 14: ENSG00000177954 0.6160047 103.23714     0     0        RPS27
#> 15: ENSG00000158869 0.6881428  71.41599     0     0       FCER1G
#> 16: ENSG00000203747 0.6843097  65.39972     0     0       FCGR3A
#> 17: ENSG00000198574 0.2044806  38.58902     0     0       SH2D1B
#> 18: ENSG00000198821 0.2564760  66.56027     0     0        CD247
#> 19: ENSG00000143185 0.3981460  65.64847     0     0         XCL2
#> 20: ENSG00000143184 0.4014015  70.79939     0     0         XCL1
#> 21: ENSG00000116667 0.1977741  42.42645     0     0      C1orf21
#> 22: ENSG00000143947 0.3699049  66.66759     0     0       RPS27A
#> 23: ENSG00000115523 0.6020186 156.34666     0     0         GNLY
#> 24: ENSG00000153563 0.2452351  51.12196     0     0         CD8A
#> 25: ENSG00000172116 0.2992596  59.66842     0     0         CD8B
#>             gene_id  gearys_c   z_score  pval   fdr  gene_symbol
#>              <char>     <num>     <num> <num> <num>       <char>
```

You should get a set of well known cell type markers here…

### Gene-gene local correlations and modules

Taking the significant genes forward, we compute pairwise local
correlations and cluster them into modules. Each module represents a
group of genes that are not only individually autocorrelated but also
co-vary locally - a much stronger signal than global correlation alone.

``` r

sig_genes <- hotspot_autocor[fdr <= 0.05, gene_id]

hotspot_cor <- hotspot_gene_cor_sc(
  object = sc_object,
  genes_to_take = sig_genes,
  .verbose = TRUE
)

hotspot_cor
#> Hotspot gene-gene local correlation results
#>   Genes: 2786
#>   Cells: 2490
#>   Modules: not yet computed (see generate_hotspot_membership)
```

This returns a HotSpot result. Let’s add the membership and plot it.

``` r

hotspot_cor <- generate_hotspot_membership(hotspot_cor)

# the largest modules, at most 500 genes, subsampled in proportion to module
# size. top_k = NULL gives you every module
hotspot_top_k <- 6L

plot(hotspot_cor, top_k = hotspot_top_k)
```

![](bag_of_genes_single_cells_files/figure-html/hotspot%20-%20plot%20modules-1.png)

Genes are ordered within each module by hierarchical clustering, so the
blocks on the diagonal show whatever substructure is there rather than a
flat square.

Let’s pull out the genes:

``` r

membership <- get_hotspot_membership(hotspot_cor)
membership[, gene_symbol := ensembl_to_symbol[gene_id]]

membership <- membership[!is.na(cluster_member)]

head(membership[order(cluster_member)], 20L)
#>             gene_id cluster_member gene_symbol
#>              <char>          <num>      <char>
#>  1: ENSG00000197530              0        MIB2
#>  2: ENSG00000189409              0      MMP23B
#>  3: ENSG00000116663              0       FBXO6
#>  4: ENSG00000160050              0     CCDC28B
#>  5: ENSG00000143119              0        CD53
#>  6: ENSG00000117281              0       CD160
#>  7: ENSG00000027869              0      SH2D2A
#>  8: ENSG00000163564              0      PYHIN1
#>  9: ENSG00000181036              0       FCRL6
#> 10: ENSG00000026751              0      SLAMF7
#> 11: ENSG00000198574              0      SH2D1B
#> 12: ENSG00000198821              0       CD247
#> 13: ENSG00000143185              0        XCL2
#> 14: ENSG00000143184              0        XCL1
#> 15: ENSG00000117560              0       FASLG
#> 16: ENSG00000116667              0     C1orf21
#> 17: ENSG00000134308              0       YWHAQ
#> 18: ENSG00000115956              0        PLEK
#> 19: ENSG00000115523              0        GNLY
#> 20: ENSG00000171596              0       NMUR1
#>             gene_id cluster_member gene_symbol
#>              <char>          <num>      <char>
```

The resulting modules should roughly correspond to the major cell-type
programmes in PBMCs (T cell, monocyte, B cell, NK cell signatures,
etc.). Let’s score the same modules the heatmap showed with VISION and
put them on the UMAP.

``` r

# same ranking plot.Hotspot() uses: largest by gene count, ties broken by id
module_sizes <- membership[, .N, by = cluster_member][order(-N, cluster_member)]
top_modules <- head(module_sizes$cluster_member, hotspot_top_k)

hotspot_gene_sets <- membership[cluster_member %in% top_modules] %$%
  split(gene_id, cluster_member)

hotspot_gene_sets <- lapply(hotspot_gene_sets, function(genes) {
  list(pos = genes)
})

vision_scores_hotspot <- vision_sc(
  object = sc_object,
  gs_list = hotspot_gene_sets,
  .verbose = FALSE
)

vision_scores_dt <- as.data.table(
  unclass(vision_scores_hotspot),
  keep.rownames = "cell_id"
)
vision_scores_dt <- merge(vision_scores_dt, umap_dt, by = "cell_id")


vision_scores_long <- melt(
  vision_scores_dt,
  id.vars = c("cell_id", "umap_1", "umap_2"),
  measure.vars = names(hotspot_gene_sets),
  variable.name = "gene_set",
  value.name = "vision_score"
)

# min max individually for prettier visualisations
vision_scores_long[,
  vision_score_scaled := (vision_score - min(vision_score)) /
    (max(vision_score) - min(vision_score)),
  by = gene_set
]

ggplot(vision_scores_long, aes(x = umap_1, y = umap_2)) +
  geom_point(aes(colour = vision_score_scaled), size = 0.3) +
  scale_colour_viridis_c() +
  facet_wrap(~gene_set) +
  theme_bw() +
  labs(colour = "Vision (scaled)")
```

![](bag_of_genes_single_cells_files/figure-html/hotspot%20-%20plot%20the%20gene%20sets-1.png)

## SCENIC

[SCENIC](https://www.nature.com/articles/nmeth.4463) infers gene
regulatory networks by asking: for each gene, which transcription
factors (TFs) best predict its expression? The original implementation
uses either random forests or GRNBoost2 (gradient boosted trees) to
regress each target gene on all TFs, then extracts feature importances
as a proxy for regulatory strength.

The `bixverse` implementation re-implements this in Rust with several
optimisations that make the RF and ExtraTrees paths substantially faster
than the single-target-at-a-time approach used by GRNBoost2:

- **Quantisation**: TF expression values are discretised into 256 bins
  (u8), so histogram construction during tree building operates on
  single bytes and fits comfortably in L1 cache.
- **Multi-output batching**: up to 64 target genes share a single tree
  structure. The histogram construction cost is paid once per node per
  feature, but the split score aggregates variance reduction across all
  targets in the batch. This amortises the dominant cost of tree
  building across targets.
- **Correlated gene batching**: rather than assigning genes to batches
  randomly, an optional SVD + k-means step groups co-expressed genes
  together so that the shared tree structure is more informative for
  each target in the batch.
- **GRNBoost2 with histogram subtraction**: for the gradient boosted
  path (single-target), the code builds full-feature histograms at each
  node and derives the larger child via parent-minus-smaller
  subtraction, avoiding a redundant scan of the larger child’s samples.
  OOB early stopping prevents overfitting and is the main source of
  speedup.

On the 2,700-cell PBMC3k dataset these optimisations are not that
noticeable… The data is too small for any method to take long. On
datasets with tens of thousands of cells and thousands of TFs, the RF/ET
multi-output path comfortably outperforms GRNBoost2. You need to just
decide if you are okay with the batching of genes. Generally speaking,
the big signals will be recovered again and again (from empirical
testing).

### Gene filtering

SCENIC first filters genes by minimum total counts and minimum
proportion of expressing cells to remove uninformative targets.

``` r

scenic_genes <- scenic_gene_filter_sc(
  object = sc_object,
  scenic_params = params_scenic(min_counts = 50L),
  .verbose = FALSE
)

length(scenic_genes)
#> [1] 5494
```

### Transcription factor list

We need a list of known TFs. The Aerts lab provides a curated list for
human (`allTFs_hg38.txt` from their [cisTarget
resources](https://resources.aertslab.org/cistarget/tf_lists/)). A copy
ships with `bixverse`, so
[`load_scenic_tfs_hg38()`](https://bixverse.github.io/bixverse/reference/load_scenic_tfs_hg38.md)
works offline; we map it to Ensembl IDs.

``` r

tf_dt <- data.table::data.table(tf = load_scenic_tfs_hg38())
tf_dt[, gene_id := symbol_to_ensembl[tf]]
tf_dt <- tf_dt[!is.na(gene_id)]

nrow(tf_dt)
#> [1] 1100
```

### GRN inference

With genes and TFs in hand, we run the GRN inference step. Here we use
random forests with a batch size of 64 to illustrate the multi-output
path.

``` r

scenic_res <- scenic_grn_sc(
  object = sc_object,
  tf_ids = tf_dt$gene_id,
  genes_to_take = scenic_genes,
  scenic_params = params_scenic(
    learner_type = "randomforest",
    gene_batch_size = 64L
  ),
  .verbose = TRUE
)
#> SCENIC: 5494 target genes, 482 TFs, 2490 cells

scenic_res
#> ScenicGrn (GRN results)
#>   No genes:                 5494 
#>   No TFs:                   482 
#>   Applied learner:          randomforest 
#>   TF to gene generated:     FALSE 
#>   CisTarget res generated:  FALSE
```

If you are bored, you can run both methods
(`learner_type = "grnboost2"`) and compare the importance scores. You
will see very high correlations here (and can explore the speed
differences…)

### TF-to-gene refinement

The raw importance matrix is large and noisy. The next steps winnow it
down to a candidate regulatory network by keeping only the top TF-gene
pairs and filtering by pairwise expression correlation. The approach
used here is that per gene only TFs with an
`importance score ≥ mean(importance_score) + n_sd * sd(importance_score)`
per given gene are kept. Note that `n_sd` should be adjusted depending
on the learner: RF and ExtraTrees spread importance more evenly across
TFs than GRNBoost2, so a lower threshold (e.g. `n_sd = 1`) is
appropriate, whereas GRNBoost2 concentrates importance onto fewer TFs
and tolerates `n_sd = 1.5` or even `n_sd = 2`.

``` r

scenic_res <- identify_tf_to_genes(
  scenic_res,
  n_sd = 2,
  .verbose = TRUE
)
#> Extracting TF to gene associations via per-gene threshold (mean + 2.0 * SD).

scenic_res <- tf_to_genes_correlations(
  x = scenic_res,
  object = sc_object,
  .verbose = TRUE
)
#> Calculating the pairwise correlations between the TFs and genes
#> Keeping activating TF <> gene links at |rho| > 0.030
#> Removing self loops (TF controlling its own expression

tf_gene_dt <- get_tf_to_gene(scenic_res)
tf_gene_dt[, tf_symbol := ensembl_to_symbol[tf]]
tf_gene_dt[, gene_symbol := ensembl_to_symbol[gene]]

head(tf_gene_dt[order(-importance)], 5L)
#>                 tf            gene importance pairwise_cor cor_sign tf_symbol
#>             <char>          <char>      <num>        <num>    <int>    <char>
#> 1: ENSG00000171223 ENSG00000170345  0.2927782    0.3892581        1      JUNB
#> 2: ENSG00000170345 ENSG00000171223  0.2870492    0.3892581        1       FOS
#> 3: ENSG00000139187 ENSG00000113088  0.2480879    0.2582080        1     KLRG1
#> 4: ENSG00000170345 ENSG00000120129  0.2346225    0.3414763        1       FOS
#> 5: ENSG00000066336 ENSG00000168961  0.2326459    0.3454227        1      SPI1
#>    gene_symbol
#>         <char>
#> 1:         FOS
#> 2:        JUNB
#> 3:        GZMK
#> 4:       DUSP1
#> 5:      LGALS9
```

### CisTarget motif enrichment

The final (and optional) step in the SCENIC pipeline validates the
predicted TF-gene links against known motif binding sites. This requires
downloading the CisTarget motif ranking database and motif-to-TF
annotation files from the [Aerts lab
resources](https://resources.aertslab.org/cistarget/), which together
are roughly 400 MB. We therefore show the code but do not evaluate it by
default.

``` r

# Download the CisTarget reference files (cached after first download)
paths <- download_cistarget_hg38()

rankings <- read_motif_ranking(paths$rankings)
annotations <- read_motif_annotation_file(paths$motif_annotations)

# Run motif enrichment on the TF-gene links
scenic_res <- tf_to_genes_motif_enrichment(
  x = scenic_res,
  motif_rankings = rankings,
  annot_data = annotations,
  # we store everything as Ensembl... The SCENIC data has gene symbols, hence,
  # the need to provide conversion
  gene_id_to_symbol = ensembl_to_symbol,
  cis_target_params = params_cistarget(),
  only_high_conf_tf = FALSE,
  .verbose = TRUE
)

# CisTarget results per TF
cistarget_dt <- get_cistarget_res(scenic_res)
head(cistarget_dt[order(-nes)])

# The TF-to-gene table now has a leading_edge column indicating which
# genes fall within the motif recovery curve
tf_gene_final <- get_tf_to_gene(scenic_res)

head(tf_gene_final[(in_leading_edge)][order(-importance)])
```

CisTarget is not a pass/fail filter on the module. Per enriched motif it
builds a recovery curve, compares it against the mean + 2 SD curve
across every motif in the database, and keeps only the genes above the
point of maximum separation. So expect the regulons coming out of
[`build_regulons()`](https://bixverse.github.io/bixverse/reference/build_regulons.md)
to be a good deal smaller than the modules going in.

[`build_regulons()`](https://bixverse.github.io/bixverse/reference/build_regulons.md)
applies that filter, adds the TF back to its own set and drops anything
too small. Since we skipped the CisTarget download above, we pass
`use_leading_edge = FALSE` and it warns and carries on without the motif
filter. The regulons that come out are a lot bigger and noisier than a
proper SCENIC run would give you, so read the biology below with that in
mind. The API is identical either way.

``` r

regulons <- build_regulons(scenic_res, use_leading_edge = FALSE)
#> Built 239 regulons (191 dropped below 10 genes). Median size: 23

length(regulons)
#> [1] 239
summary(lengths(regulons))
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>    10.0    14.0    23.0   169.8   103.5  2206.0
```

That is what you hand to
[`aucell_sc()`](https://bixverse.github.io/bixverse/reference/aucell_sc.md),
which scores every regulon in every cell.

``` r

auc_regulons <- aucell_sc(
  object = sc_object,
  gs_list = regulons,
  aucell_params = params_sc_aucell()
)
```

The AUC scores are continuous, and for most downstream purposes you want
an on/off call instead.
[`binarise_regulon_activity()`](https://bixverse.github.io/bixverse/reference/binarise_regulon_activity.md)
fits a two-component Gaussian mixture per regulon, compares it against a
single Gaussian by BIC, and puts the threshold at the trough between the
two component means. Regulons that are not bimodal fall back to
`mean + 2 * sd`.

``` r

binarised_regulons <- binarise_regulon_activity(auc_regulons)
#> Binarised 239 regulons, 78 of which were bimodal.

binary_matrix <- binarised_regulons$binary
colnames(binary_matrix) <- ensembl_to_symbol[colnames(binary_matrix)]

head(binarised_regulons$thresholds[order(-n_cells_on)])
#>            regulon  threshold bimodal n_cells_on
#>             <char>      <num>  <lgcl>      <num>
#> 1: ENSG00000127022 0.01926748    TRUE       1791
#> 2: ENSG00000177606 0.03636793    TRUE       1732
#> 3: ENSG00000124614 0.09761074    TRUE       1698
#> 4: ENSG00000171223 0.07701395    TRUE       1682
#> 5: ENSG00000198034 0.10174376    TRUE       1680
#> 6: ENSG00000136942 0.14372052    TRUE       1606
```

``` r

sc_object[["SPI1_active"]] <- binary_matrix[, "SPI1"]

embedding_plot_sc(
  object = sc_object,
  embedding = "umap",
  colour_by = "SPI1_active",
  palette = "viridis"
)
```

![](bag_of_genes_single_cells_files/figure-html/scenic-plot-spi1-1.png)

### Visualising the binary matrix

One regulon at a time on the UMAP is fine, but the whole matrix is the
more interesting picture: which regulons switch on together, and in
which cells. Drawing a cells x regulons heatmap naively gets heavy fast,
so the work is split in two.
[`extract_binary_heatmap_data()`](https://bixverse.github.io/bixverse/reference/extract_binary_heatmap_data.md)
drops regulons that are on almost nowhere or almost everywhere, clusters
the regulons on the Jaccard distance and orders the cells within each
group. With more cells than `max_cols` it bins them within their group
into fraction-on columns, see
[`params_binary_heatmap()`](https://bixverse.github.io/bixverse/reference/params_binary_heatmap.md).
[`bixverse.plots::plot_binary_heatmap()`](https://gregorlueg.github.io/bixverse.plots/reference/plot_binary_heatmap.html)
then draws every block as a single raster, black for on, in the style of
the SCENIC paper. Give it the logical matrix and it calls the extractor
for you.

``` r

obs_kept <- get_sc_obs(sc_object, filtered = TRUE)

cell_clusters <- setNames(
  factor(obs_kept$leiden_clusters),
  obs_kept$cell_id
)

plot_binary_heatmap(
  binary_matrix,
  sample_groups = cell_clusters[rownames(binary_matrix)]
)
```

![](bag_of_genes_single_cells_files/figure-html/scenic-binary-heatmap-1.png)

Regulon on/off calls per cell, grouped by Leiden cluster.

With the cells grouped by cluster the lineage regulons come out as
blocks that sit in a few clusters only, while the housekeeping-like ones
run across the whole width.

### ULM and MLM on the TF-to-gene links

AUCell only looks at whether the targets rank high in a cell. The
TF-to-gene table carries more than that:
[`tf_to_genes_correlations()`](https://bixverse.github.io/bixverse/reference/tf_to_genes_correlations.md)
gave every link a sign.
[`lm_activity_sc()`](https://bixverse.github.io/bixverse/reference/lm_activity_sc.md)
uses it. It is the
[decoupler](https://academic.oup.com/bioinformaticsadvances/article/2/1/vbac016/6544613)
ULM/MLM: per cell, regress the normalised counts of all genes on the
weights of a TF’s targets and take the t-value as the activity.
Activated targets up and repressed ones down gives a positive score.
Normally you would use a curated network like
[CollecTRI](https://academic.oup.com/nar/article/52/D1/D1029/7386439)
here; the inferred links do for the demo and keep the vignette offline.

``` r

lm_net <- tf_gene_dt[
  cor_sign != 0L,
  .(source = tf_symbol, target = gene, weight = cor_sign)
]

head(lm_net)
#>    source          target weight
#>    <char>          <char>  <int>
#> 1:  STAT1 ENSG00000188976      1
#> 2:  STAT3 ENSG00000188976      1
#> 3:   ENO1 ENSG00000188976      1
#> 4: ZNF706 ENSG00000188976      1
#> 5:   BDP1 ENSG00000188976      1
#> 6:  H2AFZ ENSG00000188976      1
```

``` r

ulm_scores <- lm_activity_sc(
  object = sc_object,
  net = lm_net,
  lm_params = params_lm_activity(method = "ulm")
)

dim(ulm_scores)
#> [1] 2490  314
```

``` r

sc_object[["SPI1_ulm"]] <- ulm_scores[, "SPI1"]

embedding_plot_sc(
  object = sc_object,
  embedding = "umap",
  colour_by = "SPI1_ulm",
  palette = "viridis"
)
```

![](bag_of_genes_single_cells_files/figure-html/lm-activity-plot-1.png)

ULM activity of SPI1 on the UMAP

`method = "mlm"` fits all TFs in one model, so TFs sharing many targets
compete for the signal instead of both lighting up. It errors on
collinear TFs, i.e., two regulons with identical or proportional target
sets. Unlike decoupler, genes that are zero in every cell stay in the
model; on real data that shifts the scores a little. `p_values = TRUE`
adds p-values and an FDR per cell, but with thousands of correlated
genes in each fit treat them as descriptive.

``` r

mlm_scores <- lm_activity_sc(
  object = sc_object,
  net = lm_net,
  lm_params = params_lm_activity(method = "mlm")
)

cor(ulm_scores[, "SPI1"], mlm_scores[, "SPI1"])
#> [1] 0.1605902
```

This is how you work with all types of `"bag of genes"` analyses for
single cell in `bixverse`.

## Topic models with LDA

Binarising the regulons gives us a cells x regulons matrix of ones and
zeros, which is exactly the shape a topic model wants: cells are
documents, regulons are terms. This is the trick behind
[cisTopic](https://doi.org/10.1038/s41592-019-0367-1), which runs latent
Dirichlet allocation over binarised scATAC to get a cell-topic
distribution for clustering and a topic-region distribution for region
set discovery. Nothing about it is ATAC-specific, so swapping regions
for regulons gives you TF activity sorted into topics.

Why binarise at all? Because LDA on raw single cell counts is dominated
by library size. Every cell’s “document length” is its total count, deep
cells dominate the corpus, and the topics you get back are largely a
rediscovery of sequencing depth. Thresholding to on/off throws that away
and leaves the model looking at co-occurrence, which is the thing you
actually care about.

`bixverse` implements variational Bayes LDA in Rust, following [Hoffman,
et
al.](https://papers.nips.cc/paper/2010/hash/71f6278d140af599e06ad9bf1ba03cb0-Abstract.html),
with the same knobs and defaults pycisTopic exposes.

### Picking the number of topics

Same eternal question as with NMF, and
[`lda_k_sweep()`](https://bixverse.github.io/bixverse/reference/lda_k_sweep.md)
gives you three different answers to argue with. Arun 2010 compares the
singular values of the topic-term matrix against the document length
distribution; Cao Juan 2009 is the mean pairwise cosine similarity
between topics, which climbs once `k` gets large enough that topics
start duplicating each other; Mimno 2011 is UMass coherence.
`combined_score` rescales all three onto `[0, 1]` and adds them up.

``` r

sweep_res <- lda_k_sweep(binary_matrix, k_range = 5:12)

sweep_res
#> LdaKSweepResult (LDA topic count sweep)
#>   k range:          5 to 12
#>   Best k:           11
#>   Metrics:          arun_2010 and cao_juan_2009 lower is better, mimno_2011 higher
#> 
#>        k  arun_2010 cao_juan_2009 mimno_2011     bound perplexity
#>    <int>      <num>         <num>      <num>     <num>      <num>
#> 1:     5 0.15570210    0.21784370 -1.0884719 -406739.0   141.1026
#> 2:     6 0.17367250    0.20475788 -1.0959805 -406822.1   141.2455
#> 3:     7 0.18231660    0.20415375 -1.0360868 -407018.3   141.5831
#> 4:     8 0.17998974    0.18852470 -0.9406788 -407446.6   142.3228
#> 5:     9 0.13356773    0.13177620 -1.1682566 -407279.6   142.0340
#> 6:    10 0.11377947    0.12116054 -1.1908887 -407386.8   142.2194
#> 7:    11 0.10613219    0.10598842 -1.0998604 -407599.3   142.5876
#> 8:    12 0.08150342    0.08002964 -1.2755369 -407586.0   142.5646
#>    combined_score converged
#>             <num>    <lgcl>
#> 1:       1.822638      TRUE
#> 2:       1.620232      TRUE
#> 3:       1.489678      TRUE
#> 4:       1.413360      TRUE
#> 5:       1.799990      TRUE
#> 6:       1.881152      TRUE
#> 7:       2.091968      TRUE
#> 8:       2.015407      TRUE
```

``` r

plot(sweep_res)
```

![](bag_of_genes_single_cells_files/figure-html/lda-sweep-plot-1.png)

The three selection metrics and the combined score against k.

One caveat that will bite you if you do not know about it. Any `k` below
five is struck out of the selection entirely, because coherence
saturates on small topic counts and would otherwise always win. That is
inherited from pycisTopic, so `best_k` can never come back below five
however good the raw metrics of a smaller `k` look. Sweep below the
floor and you get a warning plus `NA` in `combined_score` for those
rows; the metrics themselves are still reported, so read them off the
table and pass the `k` you want to
[`get_best_model()`](https://bixverse.github.io/bixverse/reference/get_best_model.md).

### Reading the topics

[`get_best_model()`](https://bixverse.github.io/bixverse/reference/get_best_model.md)
pulls the winning fit straight out of the sweep, no refitting.

``` r

lda_res <- get_best_model(sweep_res)

lda_res
#> LdaResult (latent Dirichlet allocation)
#>   Documents:        2490
#>   Terms:            239
#>   Topics:           11
#>   Bound (ELBO):     -407599
#>   Perplexity:       142.588
#>   Iterations:       90
```

[`get_top_terms()`](https://bixverse.github.io/bixverse/reference/get_top_terms.md)
is where the interpretation happens: per topic, the regulons carrying
the most probability mass.

``` r

top_tfs <- get_top_terms(lda_res, n = 8L)

top_tfs[, .(tfs = paste(term, collapse = ", ")), by = topic]
#>        topic                                                        tfs
#>       <char>                                                     <char>
#>  1: topic_01     MAX, HDAC2, TERF1, CDC5L, ARID5A, EWSR1, GTF2F1, UTP18
#>  2: topic_02           RPL35, TCF7, RPL6, RPS4X, LEF1, RPS10, JUNB, JUN
#>  3: topic_03   SFT2D1, KLRG1, ASCL2, STAT4, TBX21, RUNX3, ZNF276, HSPA5
#>  4: topic_04      GTF2A2, RFXANK, ZNF24, CANX, PRNP, ACAA1, SFT2D1, CAT
#>  5: topic_05         LSM6, SND1, ZNF655, PQBP1, CANX, TAF9, HDAC1, PRNP
#>  6: topic_06     NCBP2, ETS1, RBM17, HDAC2, KMT2A, NFATC3, NR4A2, RBM22
#>  7: topic_07        POU2F2, LYL1, MAFB, KLF4, H2AFY, CEBPD, CEBPB, SPI1
#>  8: topic_08          JUN, JUNB, RPS10, SATB1, GIT2, RPS4X, RPL6, RPL35
#>  9: topic_09  ZNF101, GPBP1L1, PHF20, RELA, SMARCA5, TROVE2, ODC1, CHD2
#> 10: topic_10       EZR, SPIB, CXXC5, NFATC3, SFT2D1, EWSR1, DDIT3, LYL1
#> 11: topic_11 NR4A2, HNRNPH3, SPAG7, ARID5B, SNRNP70, ZNF207, CAT, ACAA1
```

On PBMC3k the myeloid topic is usually unmistakable: `SPI1`, `CEBPD`,
`KLF4` and friends land together, because those regulons switch on in
the same cells. The T cell topics split along the naive/cytotoxic axis,
with `TCF7` and `LEF1` on one side and `STAT4`, `RUNX3`, `ETS1` on the
other. Which topic index gets which programme is arbitrary and changes
with the seed, so always read the loadings rather than trusting the
numbering.

The other half of the model is the cell-topic matrix, which is a soft
assignment: every cell gets a distribution over topics summing to one.
Drop a column into the object and it plots like any other cell-level
covariate.

``` r

doc_topic <- as.matrix(lda_res, "doc_topic")

for (topic in colnames(doc_topic)) {
  sc_object[[topic]] <- doc_topic[, topic]
}

topic_plots <- purrr::map(colnames(doc_topic)[1:4], \(topic) {
  embedding_plot_sc(
    object = sc_object,
    embedding = "umap",
    colour_by = topic
  ) +
    ggplot2::ggtitle(topic)
})

patchwork::wrap_plots(topic_plots, ncol = 2)
```

![](bag_of_genes_single_cells_files/figure-html/lda-umap-1.png)

Topic proportions per cell on the UMAP.

Because the assignment is soft, a cell sitting between two programmes
shows up as genuinely intermediate rather than being forced into one
cluster. That is the main thing a topic model buys you over hard
clustering on the same matrix.

The topics also give you a grouping for the regulons. Assign each
regulon to the topic it carries the most mass in and hand that to the
binary heatmap as `feature_groups`: the topics then show up as row
blocks, and you can check by eye whether they line up with the clusters.

``` r

term_topic <- as.matrix(lda_res, "term_topic")

regulon_topics <- setNames(
  colnames(term_topic)[max.col(term_topic, ties.method = "first")],
  rownames(term_topic)
)

plot_binary_heatmap(
  binary_matrix,
  sample_groups = cell_clusters[rownames(binary_matrix)],
  feature_groups = regulon_topics
)
```

![](bag_of_genes_single_cells_files/figure-html/lda-binary-heatmap-1.png)

Regulon on/off calls, regulons grouped by their top LDA topic.

## NMF on single cells

The methods so far have all started from either a pre-defined gene set,
a graph-based notion of locality, or a TF-centric regression framework.
NMF (non-negative matrix factorisation) takes yet another angle: it
factorises the expression matrix `V ≈ W H` into a small number of latent
factors, where `W` carries non-negative gene loadings and `H` carries
non-negative cell activations. The non-negativity constraint tends to
push the factors into something interpretable as additive gene
programmes rather than abstract directions of variance like PCA.
`bixverse` implements
[HALS](https://proceedings.mlr.press/v39/kimura14.pdf) (Hierarchical
Alternating Least Squares) in Rust, which converges fast and scales
nicely.

A few practical notes before diving in:

- NMF is non-convex: different random initialisations land in different
  local optima. The package therefore provides
  [`nmf_sc()`](https://bixverse.github.io/bixverse/reference/nmf_sc.md)
  for a single run,
  [`stabilised_nmf_sc()`](https://bixverse.github.io/bixverse/reference/stabilised_nmf_sc.md)
  for multiple restarts, and
  [`consensus_nmf_sc()`](https://bixverse.github.io/bixverse/reference/consensus_nmf_sc.md)
  which takes those restarts and returns the programmes they agree on.
  The last one is the right default for any serious analysis.
- Picking `k` is the eternal question. Too small and programmes get
  smushed together; too large and they fragment into redundant copies.
  [`nmf_k_sweep_sc()`](https://bixverse.github.io/bixverse/reference/nmf_k_sweep_sc.md)
  turns that into something you can actually look at: stability against
  reconstruction error across a range of `k`. It is not a free lunch,
  but it beats licking your finger and seeing from where the wind comes…
  (Joke)
- NMF on a heterogeneous dataset often just rediscovers the obvious
  cell-type axis. The interesting use case is running it *within* a cell
  type to find finer-grained programmes (activation, exhaustion,
  cycling, etc.). We will do exactly that here.

We will focus on the T cells as an example. Think of your own use cases
in your data set and analyses.

### Identifying T cells

We will use the AUC scores from earlier to pull out the T cell
population. [Otsu’s
method](https://en.wikipedia.org/wiki/Otsu%27s_method) gives us a
data-driven threshold for the bimodal AUC distribution.

``` r

otsu_t_cell <- find_threshold_otsu(auc_dt$`T cell`)

ggplot(data = auc_dt, mapping = aes(x = `T cell`)) +
  geom_histogram(bins = 13, fill = "darkgrey") +
  theme_minimal() +
  xlab("T cell signature [AUC]") +
  geom_vline(xintercept = otsu_t_cell)
```

![](bag_of_genes_single_cells_files/figure-html/define%20t-cell%20threshold-1.png)

With the threshold in hand we grab the T cell IDs and recompute HVGs
*within* this subset. This matters: HVGs computed across all PBMCs are
dominated by inter-cell-type variation (T vs B vs monocyte). HVGs within
T cells expose the genes that actually vary across T cell states, which
is what we want NMF to factorise.

[`get_hvg_data_sc()`](https://bixverse.github.io/bixverse/reference/get_hvg_data_sc.md)
is a non-mutating variant of
[`find_hvg_sc()`](https://bixverse.github.io/bixverse/reference/find_hvg_sc.md):
it returns a data.table with the HVG metrics and an `is_hvg` flag,
without overwriting the HVGs stored on the object. Convenient when you
want HVGs for a specific downstream analysis without disturbing the
global state.

``` r

t_cell_ids <- auc_dt[`T cell` >= otsu_t_cell, cell_id]

hvg_t_cell_data <- get_hvg_data_sc(object = sc_object, cell_ids = t_cell_ids)

t_cell_hvg <- hvg_t_cell_data[(is_hvg), gene_id]
```

### Running a single NMF run

[`nmf_sc()`](https://bixverse.github.io/bixverse/reference/nmf_sc.md)
runs one NMF on the chosen cells and genes. The default initialisation
is NNDSVD, which is deterministic and usually gives a sensible starting
point.

``` r

t_cell_nmf_results <- nmf_sc(
  object = sc_object,
  k = 10L,
  cell_ids = t_cell_ids,
  gene_ids = t_cell_hvg
)
```

The result is an `NmfResult` carrying the `W` gene-loading matrix (genes
x components) and the `H` cell-activation matrix (components x cells),
plus the parameters and convergence info.

``` r

get_w(t_cell_nmf_results)[1:5, 1:5]
#>                      comp_01      comp_02      comp_03      comp_04
#> ENSG00000188976 2.723125e+00 1.431400e-03 9.977637e-11 5.442859e-01
#> ENSG00000188290 9.982969e-11 1.000788e-10 9.977637e-11 1.019902e+00
#> ENSG00000187608 9.982969e-11 2.335531e+00 9.977637e-11 5.951318e+00
#> ENSG00000186827 9.982969e-11 1.000788e-10 7.881488e+00 1.000988e-10
#> ENSG00000242485 5.869750e+00 1.620779e+00 2.888898e+00 2.343249e+00
#>                      comp_05
#> ENSG00000188976 9.997927e-11
#> ENSG00000188290 9.997927e-11
#> ENSG00000187608 9.997927e-11
#> ENSG00000186827 9.997927e-11
#> ENSG00000242485 7.421711e-01
```

``` r

get_h(t_cell_nmf_results)[1:5, 1:5]
#>         AAACATACAACCAC-1 AAACATTGATCAGC-1 AAACGCACTGGTAC-1 AAACGCTGACCAGT-1
#> comp_01       0.02740667      0.028050266      0.026893642      0.024461554
#> comp_02       0.03655299      0.005144161      0.003558781      0.052295472
#> comp_03       0.01449552      0.041484676      0.034533985      0.019294579
#> comp_04       0.01523990      0.004712631      0.026970135      0.003671803
#> comp_05       0.03525550      0.016242014      0.026300585      0.040044803
#>         AAACGCTGGTTCTT-1
#> comp_01     2.420698e-02
#> comp_02     5.561920e-02
#> comp_03     8.185510e-03
#> comp_04     9.990128e-11
#> comp_05     4.513907e-02
```

### Running multiple NMF runs

For anything beyond exploratory work you want multiple restarts.
[`stabilised_nmf_sc()`](https://bixverse.github.io/bixverse/reference/stabilised_nmf_sc.md)
runs `n_runs` HALS NMFs with random initialisations (seeded by
`seed + i`) and column-binds the resulting `W` matrices. Looking at this
stabilised data allows you to identify components that constantly show
up between random initialisations.

``` r

t_cell_nmf_results_stabilised <- stabilised_nmf_sc(
  object = sc_object,
  k = 10L,
  cell_ids = t_cell_ids,
  gene_ids = t_cell_hvg,
  n_runs = 10L
)
```

The W matrix here is wide: `n_genes x (k * n_runs)`. Each block of `k`
columns corresponds to one run. You can then use it for downstream
consensus analyses.

``` r

get_w(t_cell_nmf_results_stabilised)[1:5, 1:5]
#>                 run_01.comp_01 run_01.comp_02 run_01.comp_03 run_01.comp_04
#> ENSG00000188976   4.357724e-01   8.766257e-02   1.219342e+00   5.561291e-01
#> ENSG00000188290   9.991810e-11   9.992409e-11   1.000092e-10   1.001095e-10
#> ENSG00000187608   9.991810e-11   1.480695e+01   1.000092e-10   1.001095e-10
#> ENSG00000186827   9.991810e-11   9.992409e-11   3.460840e+00   3.155458e-01
#> ENSG00000242485   1.895737e+00   3.730642e+00   4.022480e+00   2.696045e+00
#>                 run_01.comp_05
#> ENSG00000188976   9.994959e-11
#> ENSG00000188290   9.994959e-11
#> ENSG00000187608   3.495498e+00
#> ENSG00000186827   9.994959e-11
#> ENSG00000242485   1.590608e+00
```

The H matrices are kept per-run, since each random initialisation gives
a different cell-activation pattern (components are not aligned across
runs without further work).

``` r

str(get_h(t_cell_nmf_results_stabilised))
#> List of 10
#>  $ run_01: num [1:10, 1:1241] 3.87e-02 1.00e-10 2.70e-02 5.06e-02 2.89e-02 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : chr [1:10] "comp_01" "comp_02" "comp_03" "comp_04" ...
#>   .. ..$ : chr [1:1241] "AAACATACAACCAC-1" "AAACATTGATCAGC-1" "AAACGCACTGGTAC-1" "AAACGCTGACCAGT-1" ...
#>  $ run_02: num [1:10, 1:1241] 0.015165 0.052836 0.000686 0.029668 0.01906 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : chr [1:10] "comp_01" "comp_02" "comp_03" "comp_04" ...
#>   .. ..$ : chr [1:1241] "AAACATACAACCAC-1" "AAACATTGATCAGC-1" "AAACGCACTGGTAC-1" "AAACGCTGACCAGT-1" ...
#>  $ run_03: num [1:10, 1:1241] 3.48e-02 1.00e-10 4.98e-02 2.69e-02 1.00e-10 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : chr [1:10] "comp_01" "comp_02" "comp_03" "comp_04" ...
#>   .. ..$ : chr [1:1241] "AAACATACAACCAC-1" "AAACATTGATCAGC-1" "AAACGCACTGGTAC-1" "AAACGCTGACCAGT-1" ...
#>  $ run_04: num [1:10, 1:1241] 0.0208 0.0427 0.0118 0.0188 0.029 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : chr [1:10] "comp_01" "comp_02" "comp_03" "comp_04" ...
#>   .. ..$ : chr [1:1241] "AAACATACAACCAC-1" "AAACATTGATCAGC-1" "AAACGCACTGGTAC-1" "AAACGCTGACCAGT-1" ...
#>  $ run_05: num [1:10, 1:1241] 0.03392 0.00669 0.01576 0.00545 0.01549 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : chr [1:10] "comp_01" "comp_02" "comp_03" "comp_04" ...
#>   .. ..$ : chr [1:1241] "AAACATACAACCAC-1" "AAACATTGATCAGC-1" "AAACGCACTGGTAC-1" "AAACGCTGACCAGT-1" ...
#>  $ run_06: num [1:10, 1:1241] 5.96e-03 6.88e-02 1.00e-10 1.89e-02 3.68e-03 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : chr [1:10] "comp_01" "comp_02" "comp_03" "comp_04" ...
#>   .. ..$ : chr [1:1241] "AAACATACAACCAC-1" "AAACATTGATCAGC-1" "AAACGCACTGGTAC-1" "AAACGCTGACCAGT-1" ...
#>  $ run_07: num [1:10, 1:1241] 1.52e-02 4.98e-02 9.98e-11 1.66e-02 2.78e-02 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : chr [1:10] "comp_01" "comp_02" "comp_03" "comp_04" ...
#>   .. ..$ : chr [1:1241] "AAACATACAACCAC-1" "AAACATTGATCAGC-1" "AAACGCACTGGTAC-1" "AAACGCTGACCAGT-1" ...
#>  $ run_08: num [1:10, 1:1241] 0.01992 0.03612 0.01478 0.00802 0.00743 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : chr [1:10] "comp_01" "comp_02" "comp_03" "comp_04" ...
#>   .. ..$ : chr [1:1241] "AAACATACAACCAC-1" "AAACATTGATCAGC-1" "AAACGCACTGGTAC-1" "AAACGCTGACCAGT-1" ...
#>  $ run_09: num [1:10, 1:1241] 0.02699 0.02165 0.0478 0.00674 0.00031 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : chr [1:10] "comp_01" "comp_02" "comp_03" "comp_04" ...
#>   .. ..$ : chr [1:1241] "AAACATACAACCAC-1" "AAACATTGATCAGC-1" "AAACGCACTGGTAC-1" "AAACGCTGACCAGT-1" ...
#>  $ run_10: num [1:10, 1:1241] 0.0258 0.0215 0.0388 0.0112 0.0356 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : chr [1:10] "comp_01" "comp_02" "comp_03" "comp_04" ...
#>   .. ..$ : chr [1:1241] "AAACATACAACCAC-1" "AAACATTGATCAGC-1" "AAACGCACTGGTAC-1" "AAACGCTGACCAGT-1" ...
```

The run with the lowest final reconstruction loss is the most natural
starting point for a single-run analysis.
[`get_best_run()`](https://bixverse.github.io/bixverse/reference/get_best_run.md)
returns it as an `NmfResult`, identical in shape to the output of
[`nmf_sc()`](https://bixverse.github.io/bixverse/reference/nmf_sc.md).

``` r

best_run <- get_best_run(t_cell_nmf_results_stabilised)
```

### Consensus NMF

Picking the lowest-loss restart is a reasonable default, but it dodges
the question you actually care about: did the restarts agree? Consensus
NMF (cNMF, [Kotliar, et al.](https://elifesciences.org/articles/43803))
answers it directly. Pool the components of every restart, drop the ones
sitting on their own in the pool, k-means the survivors into `k` groups,
and take the median of each group. What comes out is the programme
structure the restarts agree on, and the mean silhouette of those
clusters says how strongly they agreed.

Before fitting, though, you need a `k`.
[`nmf_k_sweep_sc()`](https://bixverse.github.io/bixverse/reference/nmf_k_sweep_sc.md)
runs the consensus step across a range of ranks and reports stability
against reconstruction error, keeping no factors, so a wide sweep stays
affordable.

``` r

t_cell_k_sweep <- nmf_k_sweep_sc(
  object = sc_object,
  k_range = 2:12,
  cell_ids = t_cell_ids,
  gene_ids = t_cell_hvg,
  n_runs = 10L,
  nmf_consensus_params = params_nmf_consensus(density_threshold = 2)
)

t_cell_k_sweep
#> NmfKSweepResult (consensus NMF k sweep)
#>   Source class:     SingleCells
#>   k range:          2 to 12
#>   No runs per k:    10
#>   Most stable k:    2 (stability = 0.9842)
#> 
#>         k stability best_error median_error consensus_failed n_dropped
#>     <int>     <num>      <num>        <num>           <lgcl>     <int>
#>  1:     2 0.9841538  0.3508911    0.3509006            FALSE         0
#>  2:     3 0.8113620  0.3465369    0.3465714            FALSE         0
#>  3:     4 0.7367827  0.3438325    0.3440393            FALSE         0
#>  4:     5 0.6577850  0.3414940    0.3417103            FALSE         0
#>  5:     6 0.7755479  0.3392981    0.3393848            FALSE         0
#>  6:     7 0.7625743  0.3372703    0.3374062            FALSE         0
#>  7:     8 0.6184825  0.3360121    0.3361495            FALSE         0
#>  8:     9 0.6227815  0.3346631    0.3349209            FALSE         0
#>  9:    10 0.6503780  0.3332238    0.3335181            FALSE         0
#> 10:    11 0.6510699  0.3321434    0.3322881            FALSE         0
#> 11:    12 0.5682000  0.3309643    0.3311331            FALSE         0
#>     n_empty_clusters n_converged
#>                <int>       <int>
#>  1:                0          10
#>  2:                0          10
#>  3:                0          10
#>  4:                0          10
#>  5:                0          10
#>  6:                0          10
#>  7:                0          10
#>  8:                0          10
#>  9:                0          10
#> 10:                0          10
#> 11:                0          10
```

``` r

plot(t_cell_k_sweep)
```

![](bag_of_genes_single_cells_files/figure-html/nmf%20k%20sweep%20plot-1.png)

Consensus NMF k sweep on the T cells.

Error falls monotonically with `k`, so it would happily push you to the
largest rank you can afford. Stability is the counterweight: take the
last `k` before it falls away, while the error curve is still coming
down. Here that is `7L`, not the 10 we picked by eye for the runs above.
Worth knowing before writing up ten programmes when the data supports
seven. (Identifying two components is always trivial and unlikely to be
the true signal.)

> **Note**
>
> `density_threshold = 2` turns the outlier filter off, since cosine
> distance cannot exceed 2. Left on, components whose neighbours sit too
> far away get dropped, and if fewer than `k` survive the fit errors
> instead of returning something degenerate. Sensible on real data with
> enough restarts; with 8 it fires more often than it should.
> [`get_stability()`](https://bixverse.github.io/bixverse/reference/get_stability.md)
> gives you the `local_density` values to pick a real threshold from.

``` r

t_cell_nmf_consensus <- consensus_nmf_sc(
  object = sc_object,
  k = 7L,
  cell_ids = t_cell_ids,
  gene_ids = t_cell_hvg,
  n_runs = 10L,
  nmf_consensus_params = params_nmf_consensus(density_threshold = 2)
)

t_cell_nmf_consensus
#> ConsensusNmfResult (consensus HALS NMF)
#>   Source class:     SingleCells
#>   No genes:         3000
#>   No cells:         1241
#>   No components:    7
#>   No runs:          10
#>   Stability:        0.7339
#>   Relative error:   0.3381
#>   Dropped:          0 / 70 components
#>   Preprocessing:    none
```

`W` and `H` come back in exactly the shape
[`nmf_sc()`](https://bixverse.github.io/bixverse/reference/nmf_sc.md)
gives you, so everything downstream is unchanged. What is new is
[`get_stability()`](https://bixverse.github.io/bixverse/reference/get_stability.md).

``` r

consensus_diag <- get_stability(t_cell_nmf_consensus)
consensus_diag$stability
#> [1] 0.733887
consensus_diag$cluster_sizes
#>    cluster     n
#>      <int> <int>
#> 1:       1     7
#> 2:       2     9
#> 3:       3    10
#> 4:       4    10
#> 5:       5     5
#> 6:       6     9
#> 7:       7    20
```

The per-component table records where each restart’s components landed.
`component_id` uses the same `run_XX.comp_YY` naming as the `w_all`
columns of a stabilised fit, so at matching `k` and `n_runs` the two
line up directly and you can go back to the raw restarts behind any
cluster.

``` r

head(consensus_diag$clusters)
#>      component_id   run component pooled_idx cluster local_density silhouette
#>            <char> <int>     <int>      <int>   <int>         <num>      <num>
#> 1: run_01.comp_01     1         1          1       7   0.005035718  0.7756736
#> 2: run_01.comp_02     1         2          2       7   0.014491141 -0.1025280
#> 3: run_01.comp_03     1         3          3       6   0.017939189  0.8781739
#> 4: run_01.comp_04     1         4          4       5   0.037288625  0.8850932
#> 5: run_01.comp_05     1         5          5       2   0.035687685  0.7824666
#> 6: run_01.comp_06     1         6          6       3   0.003090421  0.9680925
#>      kept
#>    <lgcl>
#> 1:   TRUE
#> 2:   TRUE
#> 3:   TRUE
#> 4:   TRUE
#> 5:   TRUE
#> 6:   TRUE
```

With 10 restarts, a cluster holding 10 components is a programme every
run found. A thin one is a programme only some initialisations saw, and
that is worth knowing before you write it up.

> **Note**
>
> Memory, not runtime, is what bites here. The restarts are dense and
> all live at once, so budget roughly `n_cells * k * n_runs` floats on
> top of the counts. At a few hundred thousand cells with `n_runs = 50`
> that adds up fast, and the honest answer is to run consensus NMF on
> `MetaCells` instead. See the meta cell vignette.

### Downstream analysis

What you do next depends entirely on what you are after. Some natural
directions:

- **Inspect the components**: rank genes by loading in `W` to read off
  what each component represents. Components that recover known
  programmes (cytotoxicity, exhaustion, ribosomal, IFN response, etc.)
  are a good sign; components that load on uninteresting genes you can
  ignore or merge.
- **Score cells**: `H` gives you per-cell activations for each
  programme. Project them onto your UMAP, correlate against existing
  annotations, or use them as features for downstream clustering.
- **Add activations to the obs table**:
  [`get_data()`](https://bixverse.github.io/bixverse/reference/get_data.md)
  on an `NmfResult` or a `ConsensusNmfResult` returns a data.table of
  cell activations that slots into the SingleCells obs table via
  [`add_sc_new_obs()`](https://bixverse.github.io/bixverse/reference/add_sc_new_obs.md),
  the same way module scores did earlier.

We leave the choice of analysis here to you - the right downstream
depends on the biology and your questions to the data, not the API.

## Clean up

``` r

unlink(tempdir_pbmc, recursive = TRUE, force = TRUE)
```
