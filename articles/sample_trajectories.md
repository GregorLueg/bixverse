# Sample-level trajectories with scSLIDE

## Intro

Most single cell questions are about cells. Plenty of clinical ones are
about people: which patients look alike, is there a severity axis, does
time since onset show up anywhere. Pseudobulk and Milo answer “did this
condition change something”, but they need you to name the condition up
front and they test one gene or one neighbourhood at a time. They do not
give you a map of the donors.

[scSLIDE](https://doi.org/10.1016/j.cell.2026.10.018) (Jiang, et al.,
Cell, 2026, from the Satija lab, now part of Seurat v6) builds one.
Every donor becomes a vector of counts over a few thousand landmark
cells:

1.  A uniform sketch of each donor trains a PLS model against a
    sample-level phenotype (here: COVID-19 severity), and every cell is
    projected onto it.
2.  Landmarks are drawn from the sketch by leverage score, so rare
    states get a landmark too.
3.  Each cell is matched to its nearest landmarks with a fixed-weight
    WNN over the PCA (cell identity) and the PLS (disease-related
    variation).
4.  Counting those matches per donor gives a landmarks x donors table.
    Its chi-squared residuals go into a diffusion map over the donors.

> **The PLS has seen the labels**
>
> The phenotype goes into the PLS, and the PLS shapes the landmark
> neighbourhoods of the very donors it was fitted on. A component that
> separates the phenotype is therefore partly separating it by
> construction. `bixverse` can cross-fit the PLS by donor
> (`n_folds > 1`): every donor is embedded by a model that never saw it.
> More on that below.

``` r

library(bixverse)
library(ggplot2)
library(data.table)
```

## The data

The 104k cell subset of [Ahern, et
al.](https://pubmed.ncbi.nlm.nih.gov/35216673/) that the reference
vignette uses: PBMCs of 40 donors, ten healthy and ten each with mild,
severe and critical COVID-19. Raw counts plus donor-level metadata.

``` r

ahern_h5ad <- download_ahern_covid(quiet = TRUE)

dir_ahern <- file.path(tempdir(), "ahern")
dir.create(dir_ahern, showWarnings = FALSE, recursive = TRUE)

sc_object <- SingleCells(dir_data = dir_ahern)
sc_object <- load_h5ad(
  object = sc_object,
  h5_path = ahern_h5ad,
  sc_qc_param = params_sc_min_quality(
    min_unique_genes = 200L,
    min_lib_size = 500L,
    min_cells = 10L
  ),
  .verbose = FALSE
)

sc_object
#> Single cell experiment (Single Cells).
#>   No cells (original): 104319
#>    To keep n: 104319
#>   No genes: 15442
#>   HVG calculated: FALSE
#>   PCA calculated: FALSE
#>   Other embeddings: none
#>   KNN generated: FALSE
#>   Graph generated: FALSE
#>   MAGIC imputed: none
#>   Residual model: none
#>   Stale artefacts: none
```

``` r

obs <- sc_object[[]]

donors <- obs[,
  .(n_cells = .N),
  by = .(
    donor = as.character(donor),
    disease = as.character(disease),
    time_since_onset
  )
]

donors[, .(n_donors = .N, n_cells = sum(n_cells)), by = disease]
#>       disease n_donors n_cells
#>        <char>    <int>   <int>
#> 1: COVID_MILD       10   29961
#> 2:         HV       10   29978
#> 3: COVID_CRIT       10   29409
#> 4:  COVID_SEV       10   14971
```

## The usual preprocessing

scSLIDE needs HVGs and a PCA. The reference vignette uses Azimuth’s
reference-mapped embedding for the cell identity; a PCA over the HVGs
does the same job here. Leiden clusters stand in for the cell types:
they pick the phenotype-correlated genes per cell type and label the
landmarks.

``` r

sc_object <- find_hvg_sc(sc_object, hvg_no = 2000L, .verbose = FALSE)
sc_object <- calculate_pca_sc(sc_object, no_pcs = 50L, .verbose = FALSE)
sc_object <- find_neighbours_sc(sc_object, .verbose = FALSE)
sc_object <- find_clusters_sc(sc_object, res = 0.5, name = "leiden")
#> Running leiden clustering at resolution 0.5.
```

## Landmark densities

[`run_scslide_sc()`](https://bixverse.github.io/bixverse/reference/run_scslide_sc.md)
does steps 1 to 3 and the counting. The defaults follow Seurat: 1,000
cells per donor, 2,000 landmarks, PCA and PLS weighted 0.5 each, every
cell counted against its five nearest landmarks. First the reference’s
way: one PLS, fitted on every donor.

``` r

scslide_res <- run_scslide_sc(
  sc_object,
  sample_id_col = "donor",
  phenotype = "disease",
  cell_type_col = "leiden",
  scslide_params = params_scslide(n_folds = 1L),
  .verbose = FALSE
)

scslide_res
#> ScSlideRes: 2000 landmarks x 40 samples over 104319 cells
#>   Phenotype: disease | PLS folds: 1
```

Each landmark carries the cluster of the cell it was drawn from, so a
row of `counts` is “how many of each donor’s cells sit next to this
little piece of cluster 3”.

``` r

head(sort(table(scslide_res$landmark_labels), decreasing = TRUE), 10)
#> 
#>   1   0   3   2   4   5   6   9  10  12 
#> 340 225 193 189 165 129 111  88  86  81
```

## Donor coordinates

[`sample_diffusion_map()`](https://bixverse.github.io/bixverse/reference/sample_diffusion_map.md)
takes the chi-squared residuals of that table, scales each landmark
across donors and runs a diffusion map over the donors with cosine
distance. Seurat goes through destiny with `1 - Pearson` and a complete
graph, so don’t expect the same digits.

``` r

dm <- sample_diffusion_map(scslide_res)

dcs <- merge(
  dm$dcs,
  donors[, .(sample = donor, time_since_onset)],
  by = "sample"
)

head(dcs[, .(sample, disease, DC_1, DC_2, DC_3)])
#> Key: <sample>
#>                sample disease      DC_1       DC_2       DC_3
#>                <char>  <fctr>     <num>      <num>      <num>
#> 1: H00049-Ha001E-PBGa      HV 0.5988422 0.11180484 0.07058664
#> 2: H00052-Ha001E-PBGa      HV 0.5908459 0.10008990 0.07867975
#> 3: H00053-Ha001E-PBGa      HV 0.6142503 0.12310165 0.09598859
#> 4: H00054-Ha001E-PBGa      HV 0.6040867 0.11627024 0.07966000
#> 5: H00058-Ha001E-PBGa      HV 0.6072050 0.11829401 0.08378428
#> 6: H00064-Ha001E-PBGa      HV 0.5773923 0.09967934 0.04753321
```

``` r

severity_levels <- c("HV", "COVID_MILD", "COVID_SEV", "COVID_CRIT")
dcs[, disease := factor(disease, levels = severity_levels)]

dcs_long <- melt(
  dcs,
  id.vars = c("sample", "disease", "DC_1"),
  measure.vars = c("DC_2", "DC_3"),
  variable.name = "component"
)

ggplot(dcs_long, aes(x = DC_1, y = value, colour = disease)) +
  geom_point(size = 2.5) +
  scale_colour_manual(
    values = c("#4c72b0", "#dd8452", "#c44e52", "#8172b3")
  ) +
  facet_wrap(~component, scales = "free_y") +
  theme_bw() +
  labs(y = NULL, colour = NULL)
```

![](sample_trajectories_files/figure-html/donor-map-1.png)

One point per donor, coloured by severity

The PLS was told about the disease, so separating healthy from COVID is
the least interesting thing it can do. Within the COVID donors, look for
the component that orders mild, severe and critical, and for one that
tracks days since symptom onset. Severity is part of the disease label
and not independent of what the PLS saw. Time since onset was never
handed over.

``` r

covid <- dcs[disease != "HV"]
components <- c("DC_1", "DC_2", "DC_3")

data.table(
  component = components,
  severity = sapply(components, \(x) {
    cor(covid[[x]], as.integer(covid$disease), method = "spearman")
  }),
  time_since_onset = sapply(components, \(x) {
    cor(
      covid[[x]],
      as.numeric(covid$time_since_onset),
      method = "spearman",
      use = "complete.obs"
    )
  })
)
#>    component   severity time_since_onset
#>       <char>      <num>            <num>
#> 1:      DC_1 -0.2641333        0.1947364
#> 2:      DC_2 -0.1792333       -0.5021209
#> 3:      DC_3  0.7688166        0.3620356
```

## Cross-fitting the PLS

Back to the warning at the top. With `n_folds = 5L` the donors are split
into five folds, balanced over the phenotype classes. Each fold gets its
own PLS, phenotype-correlated genes included, fitted on the other four.

``` r

scslide_cf <- run_scslide_sc(
  sc_object,
  sample_id_col = "donor",
  phenotype = "disease",
  cell_type_col = "leiden",
  scslide_params = params_scslide(n_folds = 5L),
  .verbose = FALSE
)
dm_cf <- sample_diffusion_map(scslide_cf)

data.table(
  component = components,
  abs_cor = sapply(components, \(x) abs(cor(dm$dcs[[x]], dm_cf$dcs[[x]])))
)
#>    component   abs_cor
#>       <char>     <num>
#> 1:      DC_1 0.9914979
#> 2:      DC_2 0.9856975
#> 3:      DC_3 0.7670883
```

A low correlation in a later component does not have to mean trouble:
components can swap places between two runs.

How much of the in-sample separation is the PLS fitting the labels?
Shuffle the phenotype across donors, so it means nothing, and see how
well the components separate the shuffled groups. The yardstick is the
best between-group R² over the first three components. A model that only
reports biology should land at chance on a shuffled label; one that
overfits finds whatever label you hand it.

``` r

best_r2 <- function(dcs, labels) {
  max(sapply(components, \(x) {
    summary(lm(dcs[[x]] ~ labels[dcs$sample]))$r.squared
  }))
}

disease <- setNames(donors$disease, donors$donor)

set.seed(1L)
shuffles <- rbindlist(lapply(1:5, \(i) {
  shuffled <- setNames(sample(disease), names(disease))
  sc_object[["shuffled"]] <- unname(shuffled[as.character(obs$donor)])

  rbindlist(lapply(c(1L, 5L), \(n_folds) {
    res <- run_scslide_sc(
      sc_object,
      sample_id_col = "donor",
      phenotype = "shuffled",
      cell_type_col = "leiden",
      scslide_params = params_scslide(n_folds = n_folds),
      seed = 100L + i,
      .verbose = FALSE
    )
    dcs <- sample_diffusion_map(res)$dcs
    data.table(
      n_folds = n_folds,
      r2 = best_r2(dcs, shuffled),
      chance = best_r2(dcs, setNames(sample(disease), names(disease)))
    )
  }))
}))

shuffles[,
  .(mean_r2 = mean(r2), max_r2 = max(r2), chance = mean(chance)),
  by = n_folds
]
#>    n_folds   mean_r2    max_r2     chance
#>      <int>     <num>     <num>      <num>
#> 1:       1 0.2336097 0.2837529 0.09418484
#> 2:       5 0.1187837 0.1614010 0.09623205
```

`chance` scores the same coordinates against yet another shuffle, one
the model never saw. Five shuffles is a small sample, so take the size
of the gap with a pinch of salt. The real labels, for comparison:

``` r

data.table(
  labels = c("real, in-sample", "real, cross-fitted"),
  r2 = c(best_r2(dm$dcs, disease), best_r2(dm_cf$dcs, disease))
)
#>                labels        r2
#>                <char>     <num>
#> 1:    real, in-sample 0.9173307
#> 2: real, cross-fitted 0.8487129
```

## Trajectory DE

A donor coordinate is a covariate like any other. Pseudobulk one cell
type per donor and test a component with edgeR’s quasi-likelihood chain.
Here: the cluster with the highest CD14 expression, against the
cross-fitted first component.

``` r

obs <- sc_object[[]]
cd14 <- as.matrix(
  sc_object[, "CD14", assay = "norm", return_format = "gene"]
)[, 1]
mono <- names(which.max(tapply(cd14, obs$leiden, mean)))

mono_obs <- obs[leiden == mono]
cell_list <- split(mono_obs$cell_id, as.character(mono_obs$donor))

design <- model.matrix(
  ~DC_1,
  data = dm_cf$dcs[match(names(cell_list), sample)]
)

traj_de <- pseudobulk_dge_sc(
  sc_object,
  cell_list = cell_list,
  design = design,
  coef = "DC_1",
  .verbose = FALSE
)

head(traj_de[order(p_value)], 15)
#>     feature_id     log_fc   log_cpm   f_stat      p_value          fdr
#>         <char>      <num>     <num>    <num>        <num>        <num>
#>  1:      IFI27 -8.2270280 11.677734 77.16143 8.048305e-12 3.653931e-09
#>  2:        CLU -5.4332360  8.814682 60.31384 2.733734e-10 6.205576e-08
#>  3:     RNASE2 -4.1292550  8.883773 46.89473 7.010666e-09 1.060947e-06
#>  4:      PLAC8 -3.5493304  9.727063 45.50489 1.249050e-08 1.417671e-06
#>  5:      RPL34  0.9044666 11.982568 42.76467 5.325063e-08 4.835157e-06
#>  6:     IFITM1 -4.2614935 10.514701 35.82728 2.150594e-07 1.624795e-05
#>  7:     LGALS1 -1.6871453 11.526531 37.04364 2.505190e-07 1.624795e-05
#>  8:     IFITM3 -2.1066875 12.320704 35.31470 4.064344e-07 2.306515e-05
#>  9:      SERF2 -0.8681016 11.631863 33.21231 7.461644e-07 3.763985e-05
#> 10:       IFI6 -2.7956893 10.169835 30.34650 1.400290e-06 6.357316e-05
#> 11:      RPS24  0.7813098 12.048513 30.28364 1.781705e-06 7.353583e-05
#> 12:     S100A9 -1.9470149 14.119778 29.60970 2.189185e-06 8.282418e-05
#> 13:       RPL6  0.9211444 11.149383 29.35841 2.377245e-06 8.302071e-05
#> 14:      ITGB2 -1.3775703 10.156770 26.10299 6.453886e-06 2.092903e-04
#> 15:     S100A8 -1.9368961 15.375484 25.77566 7.394528e-06 2.238077e-04
```

The sign of a diffusion component is arbitrary, so check which end the
healthy donors sit at before you read anything into the direction of a
fold change. The same call works for the severity or the onset
component, with the healthy donors filtered out first.

## Where next

- Leiden clusters stood in for real annotations. Better cell type labels
  give better correlated genes and more readable landmarks.
- Not here yet: ComBat on the landmark table for multi-batch donors, and
  Seurat’s CPPLS variant of the PLS.
- With a phenotype in the model, the cross-fitted version is the one to
  report.

## Clean up

``` r

unlink(dir_ahern, recursive = TRUE, force = TRUE)
```
