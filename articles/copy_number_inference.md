# Copy number inference from expression

## Intro

You have a tumour sample and want to know which cells are malignant.
Marker genes only get you so far, epithelial cells express epithelial
genes whether they are cancerous or not. Copy number changes are the
better handle: gain a chromosome arm and the genes on it go up together,
by a little, all along the arm.

[`infer_cnv_sc()`](https://bixverse.github.io/bixverse/reference/infer_cnv_sc.md)
is the expression path of
[numbat](https://doi.org/10.1038/s41587-022-01468-y) (Gao, et al.,
2023), in Rust and straight off the on-disk store:

1.  Compare every cell against normal reference cells and smooth the
    log-ratios along the genome.
2.  Cluster the cells on that signal and run an HMM on the pseudobulk of
    each branch.
3.  Merge the segments of all branches into one consensus and test them
    again.
4.  Get a posterior per cell and segment, a tumour probability and a
    clone.

> **No allele information**
>
> numbat’s selling point is that it combines expression with haplotypes.
> This is the expression half only. Copy-neutral loss of heterozygosity
> is invisible to it, and a broad expression programme on one chromosome
> arm can look like a gain.

``` r

library(bixverse)
library(ggplot2)
library(data.table)
```

## The data

We simulate, because then we know the answer. 22 autosomes with 120
genes each, two normal cell types, and an epithelial compartment made of
two tumour clones and a few normal cells:

- Both clones gain chromosome 7 and lose chromosome 10.
- Clone B gains chromosome 8 on top.

The normal cell types get lineage genes of their own, which is the thing
that trips up methods with a badly chosen reference.

``` r

set.seed(42L)

genes_per_chrom <- 120L
loci <- data.table(
  chrom = rep(sprintf("chr%i", 1:22), each = genes_per_chrom),
  position = rep(seq_len(genes_per_chrom), times = 22L)
)
loci[, `:=`(
  gene_id = sprintf("gene_%04i", .I),
  start = position * 50000L,
  end = position * 50000L + 20000L
)]

cells <- data.table(
  cell_type = rep(c("T cell", "myeloid", "epithelial"), c(300L, 300L, 600L)),
  truth = rep(
    c("normal", "clone A", "clone B"),
    c(300L + 300L + 100L, 250L, 250L)
  )
)
cells[, cell_id := sprintf("cell_%04i", .I)]

# expression profile per cell: shared baseline, lineage genes, copy number
baseline <- rgamma(nrow(loci), shape = 1.5, scale = 1)
mu <- matrix(baseline, nrow(cells), nrow(loci), byrow = TRUE)

for (ct in unique(cells$cell_type)) {
  lineage <- sample(nrow(loci), 100L)
  in_ct <- cells$cell_type == ct
  mu[in_ct, lineage] <- mu[in_ct, lineage] * 4
}

apply_cnv <- function(mu, clones, chromosome, fold) {
  rows <- cells$truth %in% clones
  cols <- loci$chrom == chromosome
  mu[rows, cols] <- mu[rows, cols] * fold
  mu
}
mu <- apply_cnv(mu, c("clone A", "clone B"), "chr7", 1.5)
mu <- apply_cnv(mu, c("clone A", "clone B"), "chr10", 0.5)
mu <- apply_cnv(mu, "clone B", "chr8", 1.5)

counts <- matrix(rnbinom(length(mu), mu = mu, size = 5), nrow(mu))
dimnames(counts) <- list(cells$cell_id, loci$gene_id)

table(cells$cell_type, cells$truth)
#>             
#>              clone A clone B normal
#>   epithelial     250     250    100
#>   myeloid          0       0    300
#>   T cell           0       0    300
```

``` r

dir_cnv <- file.path(tempdir(), "cnv")
dir.create(dir_cnv, showWarnings = FALSE, recursive = TRUE)

sc_object <- SingleCells(dir_data = dir_cnv)
sc_object <- load_r_data(
  object = sc_object,
  counts = as(as(counts, "dMatrix"), "RsparseMatrix"),
  obs = cells[, .(cell_id, cell_type, truth)],
  var = loci[, .(gene_id)],
  sc_qc_param = params_sc_min_quality(
    min_unique_genes = 100L,
    min_lib_size = 500L,
    min_cells = 5L
  ),
  .verbose = FALSE
)

sc_object
#> Single cell experiment (Single Cells).
#>   No cells (original): 1200
#>    To keep n: 1200
#>   No genes: 2640
#>   HVG calculated: FALSE
#>   PCA calculated: FALSE
#>   Other embeddings: none
#>   KNN generated: FALSE
#>   Graph generated: FALSE
#>   MAGIC imputed: none
#>   Residual model: none
#>   Stale artefacts: none
```

## Running it

You need raw counts, a set of cells you are sure are normal, and the
position of every gene. No HVGs, no PCA, no kNN.

On real data the positions come from a GTF: hand
`gtf = "gencode.gtf.gz"` to the function, with `match_on = "gene_name"`
if your genes are symbols. Our genes are made up, so we pass the table.

``` r

cnv_res <- infer_cnv_sc(
  sc_object,
  reference_col = "cell_type",
  reference_groups = c("T cell", "myeloid"),
  genes = loci[, .(gene_id, chrom, start, end)],
  cnv_params = params_sc_cnv(exclude = "none"),
  .verbose = FALSE
)

cnv_res
#> ScCnvRes: 1200 cells (1200 used), 2640 genes, 22 bins
#>   Segments: 22, 2 of them altered
#>   Tumour cells (p > 0.5): 500
```

`exclude` drops the MHC, immunoglobulin and T cell receptor loci of a
genome build, all of which move with the cell type rather than the copy
number. Leave it on `"hg38"` or `"hg19"` for real data. Made-up genes
have no use for it.

> **Pick more than one reference**
>
> Give several normal cell types and leave `pool_reference = FALSE`.
> Each cell is then compared against the profile it correlates best
> with. Pool them and the lineage genes of one type can read as events.

## What came out

The segments first. `state_post` is the call after the retest.

``` r

cnv_res$segments[state_post != "neu"]
#>    chrom   seg start     end n_genes  bulk  state state_post   phi_hat
#>    <int> <int> <int>   <int>   <int> <int> <char>     <char>     <num>
#> 1:     7     1 50000 6000000     120     3   amp1        amp 1.4997900
#> 2:    10     1 50000 6000000     120     3   del2        del 0.4944156
#>         s_phi       llr        p_neu p_amp        p_del        p_loh
#>         <num>     <num>        <num> <num>        <num>        <num>
#> 1: 0.05088955  20.46047 1.300565e-09     1 1.213312e-38 2.601130e-10
#> 2: 0.01698397 211.10991 2.070769e-92     0 1.000000e+00 4.141538e-93
#>    multi_state post_col      entropy confident
#>         <char>    <int>        <num>    <lgcl>
#> 1:        <NA>        1 0.0302785760      TRUE
#> 2:        <NA>        2 0.0007779471      TRUE
```

The smoothed signal is a cells x bins matrix, and this is the picture
everyone knows from inferCNV:

``` r

signal <- as.data.table(cnv_res$signal)
setnames(signal, as.character(seq_along(signal)))
signal[, `:=`(row = .I, truth = cells$truth)]

signal <- melt(
  signal,
  id.vars = c("row", "truth"),
  variable.name = "bin",
  value.name = "log_ratio"
)
signal[, bin := as.integer(as.character(bin))]

bins <- copy(cnv_res$bin_table)[, bin := .I]
chrom_mid <- bins[, .(mid = mean(bin), last = max(bin)), by = chrom]

ggplot(signal, aes(x = bin, y = row, fill = log_ratio)) +
  geom_raster() +
  geom_vline(xintercept = chrom_mid$last + 0.5, linewidth = 0.1) +
  facet_grid(rows = vars(truth), scales = "free_y", space = "free_y") +
  scale_fill_gradient2(
    low = "#2166ac",
    mid = "white",
    high = "#b2182b",
    limits = c(-0.5, 0.5),
    oob = scales::squish
  ) +
  scale_x_continuous(
    breaks = chrom_mid$mid,
    labels = sub("chr", "", chrom_mid$chrom),
    expand = c(0, 0)
  ) +
  theme_bw() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
  labs(x = "chromosome", y = NULL, fill = "log-ratio")
```

![](copy_number_inference_files/figure-html/signal-heatmap-1.png)

Smoothed log-ratios along the genome, one row per cell

Compare the two. The gain on chromosome 8 is plain to see in clone B and
missing from the table. The HMM runs on the pseudobulks of the cell
hierarchy, and the default `init_k = 3` cut it into two groups of normal
cells and one tumour branch with both clones in it. Averaged over that
branch the gain is too weak to call.

``` r

table(truth = cells$truth, leaf = cnv_res$cells$leaf)
#>          leaf
#> truth       0   1   2
#>   clone A   0   0 250
#>   clone B   0   0 250
#>   normal  418 282   0
```

So cut deeper. The normal cells take up leaves too, so leave some room.

``` r

cnv_res <- infer_cnv_sc(
  sc_object,
  reference_col = "cell_type",
  reference_groups = c("T cell", "myeloid"),
  genes = loci[, .(gene_id, chrom, start, end)],
  cnv_params = params_sc_cnv(exclude = "none", init_k = 6L),
  .verbose = FALSE
)

cnv_res$segments[state_post != "neu", .(chrom, state_post, phi_hat, llr)]
#>    chrom state_post   phi_hat       llr
#>    <int>     <char>     <num>     <num>
#> 1:     7        amp 1.5195002  23.13528
#> 2:     8        amp 1.5990221  29.94617
#> 3:    10        del 0.5009562 204.76911
```

There it is. `phi_hat` is the estimated fold change; we simulated 1.5
for the gains and 0.5 for the loss.

Per-cell calls go into the obs table with the usual pair of helpers.

``` r

sc_object <- add_sc_new_obs(sc_object, get_data(cnv_res))

obs <- sc_object[[]]
table(truth = obs$truth, tumour = obs$cnv_p_tumour > 0.5)
#>          tumour
#> truth     FALSE TRUE
#>   clone A     0  250
#>   clone B     0  250
#>   normal    700    0
```

And the clones, 0 being the normal genotype:

``` r

table(truth = obs$truth, clone = obs$cnv_clone)
#>          clone
#> truth       0   1   2
#>   clone A   0 241   9
#>   clone B   0   1 249
#>   normal  700   0   0
```

`p_cnv` has the posterior per cell and altered segment, so you can also
ask who carries one specific event.

``` r

altered <- cnv_res$segments[!is.na(post_col)]
event_means <- apply(cnv_res$p_cnv, 2, \(x) {
  tapply(x, obs$truth, mean, na.rm = TRUE)
})
colnames(event_means) <- altered[order(post_col), paste(chrom, state_post)]

round(event_means, 2)
#>         7 amp 8 amp 10 del
#> clone A  0.99  0.05      1
#> clone B  1.00  0.99      1
#> normal   0.01  0.01      0
```

## Things to watch

Simulated data are kind: every gene on an altered chromosome moves by
the same factor, and the depth is the same everywhere. In a real tumour
neither holds.

- The reference decides everything. A malignant cell in the reference
  hides its own events.
- `init_k` is worth a second run, as above. A pseudobulk needs more than
  `min_cells` cells, so subclones smaller than that stay invisible
  whatever you set.
- Always look at the heatmap. It is the quickest way to spot an event
  the segments missed.
- `min_llr` and `max_entropy` decide which segments count as confident.
  Raise the first if you see many short events.

No non-neutral segment at all? You get a warning and `NA` in the tumour
probability, which is the honest answer for a sample of normal cells.

## Clean up

``` r

unlink(dir_cnv, recursive = TRUE, force = TRUE)
```
