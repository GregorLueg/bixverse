# Single cell: downstream analysis

Everything here assumes the core chain has run. Read `single-cell.md` first.
Most of these need a kNN, so `find_hvg_sc()` then `calculate_pca_sc()` then
`find_neighbours_sc()` is the entry price.

## Gene set scoring

| Method | Function | Params |
|---|---|---|
| module scores (Seurat-style) | `module_scores_sc()` | plain args |
| AUCell | `aucell_sc()` | `params_sc_aucell()` |
| UCell | `ucell_sc()` | `params_sc_ucell()` |
| VISION | `vision_sc()`, `vision_w_autocor_sc()` | `params_sc_vision()` |
| top expressed gene fraction | `top_genes_perc_sc()` | plain args |
| TF / pathway activity, ULM or MLM (decoupler-style) | `lm_activity_sc()` | `params_lm_activity()` |

`vision_w_autocor_sc()` adds spatial autocorrelation of the signature over the
kNN graph, which tells you whether a score is structured or noise.

`ucell_sc()` and `aucell_sc()` also take signed sets, `list(pos = ..., neg =
...)`, and return the delta score. `smooth_scores_sc(obj, scores)` averages any
score matrix over the cached kNN and appends `_knn` to the column names.

`lm_activity_sc(obj, net)` takes a weighted network in long format
(`source`/`target`/`weight`, the CollecTRI / DoRothEA layout) with gene IDs of
the object as targets, not a gene set list. It returns an `ScMatrixRes` of
cells x sources, or a list with `es`/`pvals`/`fdr` when `p_values = TRUE`.
Works on `MetaCells` too. The bulk counterpart is `calc_lm_activity()`, see
`enrichment.md`.

Scores land as a data.table; push them onto the object with
`add_sc_new_obs(obj, obs_data = ...)`.

## DIALOGUE

`dialogue_sc()` looks for multicellular programmes: cell-type-specific genes
whose activity covaries across the samples several cell types share. Where
co-expression modules ask what varies together *within* a cell type, this asks
what varies together *between* them, sample by sample. Runs on `SingleCells`,
`SingleCellsSubset` and `MetaCells`.

Three parameter blocks, one per stage: `params_dialogue_pmd()` (sparse
multi-CCA and the provisional signatures), `params_dialogue_hlm()` (the mixed
models) and `params_dialogue_refine()` (meta-analysis plus the non-negative
refit).

`features` is mandatory, a named list of matrices, one per cell type, row names
matching cells. DIALOGUE does not compute it and the method is only as good as
that choice. Do **not** pass a slice of a global PCA: those components carry
between-cell-type identity, which is near-constant inside one cell type and
gets dropped by the ANOVA filter. Run a PCA per cell type instead
(`SingleCellsSubset()` then `calculate_pca_sc()`).

The design constraints are hard errors, not bad answers: at least two cell
types, at least five samples present in *every* cell type, and enough cells per
sample per cell type to clear `abn_c`. On `MetaCells` the meta cells have to be
built **within** samples, otherwise the random intercept has no well-defined
level.

Returns a `DialogueResult` with `programmes` (empirical p and canonical
correlation per programme and cell type pair), per-cell-type `scores`,
`verdicts` and the permissive/strict `signatures`.

`generate_dialogue_test_data()` builds synthetic data with a planted programme,
the same generator the Rust integration tests use.

## Hotspot

Gene autocorrelation over the graph, then gene-gene local correlations, then
modules.

```r
obj <- hotspot_autocor_sc(obj, hotspot_params = params_sc_hotspot())
obj <- hotspot_gene_cor_sc(obj)
res <- generate_hotspot_membership(obj)
get_hotspot_membership(res)
```

Use `get_hotspot_membership()` rather than reaching into the result. The
autocorrelation column is `gearys_c`.

## SCENIC and GRN inference

The full chain, with the CisTarget prerequisites:

```r
tf_list <- identify_tf_to_genes(...)
obj     <- scenic_gene_filter_sc(obj, ...)
grn     <- scenic_grn_sc(obj, scenic_params = params_scenic())
grn     <- tf_to_genes_correlations(grn, ...)

rankings <- read_motif_ranking(path)          # download_cistarget_hg38()
grn      <- tf_to_genes_motif_enrichment(grn, rankings, annot_data = annot,
                                         cis_target_params = params_cistarget())

regulons <- build_regulons(grn)
auc      <- aucell_sc(obj, gs_list = regulons,
                      aucell_params = params_sc_aucell())
binary   <- binarise_regulon_activity(auc,
                                      binarise_params = params_scenic_binarise())
```

`scenic_grn_sc()` takes the candidate regulators as `tf_ids`, gene IDs of the
object. `load_scenic_tfs_hg38()` ships the Aerts lab hg38 TF list (symbols, map
them to your IDs first), so no download is needed for that part.

Regressor choice lives in `params_scenic()`, with
`params_scenic_random_forest_defaults()`,
`params_scenic_gradient_boosting_defaults()` and
`params_scenic_extra_trees_defaults()` as the nested bundles.

Motif rankings are a large download. `download_cistarget_hg38()` fetches them.

## Topic models (LDA)

The model behind cisTopic. Fits a documents x terms count matrix by variational
Bayes and gives you back cells x topics for clustering and topics x terms for
set discovery.

```r
res <- run_lda(x, k = 20L, lda_params = params_lda(), seed = 42L)

res$doc_topic      # cells x topics
res$term_topic     # terms x topics
get_top_terms(res, n = 20L)
```

**Binarise first.** LDA on raw single cell counts is dominated by library size,
which is the whole thing cisTopic sidesteps. Binarised cells x regions scATAC is
the intended input, and the binarised regulon activity out of
`binarise_regulon_activity()` works the same way.

Don't know `k`? `lda_k_sweep(x, k_range = 5:30)` returns a data.table with one
row per `k` scored on Arun, Cao-Juan and Mimno coherence. `plot()` it, then
`get_best_model(sweep)` for the fit at the selected `k`, or pass your own `k` if
you disagree with the pick. Cost is one full fit per `k`.

## Differential abundance (miloR)

```r
milo <- get_miloR_abundances_sc(obj, sample_id_col = "sample_id",
                                miloR_params = params_sc_miloR())
milo <- add_nhoods_info(milo, cell_info)
milo <- test_nhoods(milo, ...)

get_differential_abundance_res(milo)
get_index_cells(milo)
```

The parameter bundle is `params_sc_miloR()`, with the capital R.
`generate_sc_knn()` builds a standalone kNN if you need one outside the object's
cache.

After the test, `group_nhoods(milo)` clusters the significant neighbourhoods
into `NhoodGroup`. `find_nhood_group_markers_sc()` finds what sets a group apart,
`test_nhood_group_dge_sc()` tests the design within it. Both p-values are
exploratory, the groups come from the same data.

Expression within neighbourhoods (MiloDE) wants second order neighbourhoods:

```r
milo2 <- get_miloR_abundances_sc(obj, sample_id_col = "sample_id",
                                 order = "second")
res <- de_nhoods_sc(obj, milo2, design = ~ grp, design_df = design_df,
                    nhoods = filter_nhoods(milo2), gene_ids = hvg_ids)
res$results; res$nhoods   # filter on SpatialFDR; status says what was skipped
```

One edgeR fit per neighbourhood, so pass `gene_ids`. For the plain "did this
cell type change its proportion" question use `test_proportions_sc(obj,
sample_col, group_col, design, design_df)`.

## Pseudobulk

```r
groups <- split(obs$cell_id, obs$sample_id)   # a NAMED list of cell ids
mat <- get_pseudobulked_sc(obj, cell_list = groups,
                           return_format = "dense", assay = "raw")
```

`cell_list` is a named list of cell identifiers, not a column name, so you build
the grouping yourself. `assay = "raw"` sums counts, `assay = "norm"` means the
normalised values. Returns aggregated cells x genes, ready for the bulk workflow
in `bulk.md`. This is the bridge between the two halves of the package.

## Differential expression

Two options, and the choice is about how you want to handle the fact that cells
within a donor are not independent. A Wilcoxon over cells is not one of them.

**Pseudobulk, then edgeR.** Sum the raw counts per sample and treat the result
as a bulk experiment. Boring, and it holds its nominal FDR.

```r
groups <- split(obs$cell_id, obs$sample_id)
design <- model.matrix(~ condition, data = sample_meta)   # rows follow groups

res <- pseudobulk_dge_sc(
  obj,
  cell_list = groups,
  design = design,
  coef = "conditiontreated",
  edger_params = params_edger_ql()
)
```

That is a wrapper over `get_pseudobulked_sc()` plus `run_edger_ql()`, see
`bulk.md`. Call the two separately if you want the aggregate matrix back.
`params_edger_ql(lfc = 1)` tests against a fold change threshold (UPSHOT, or TREAT
with `upshot = FALSE`).
Raw counts only: a negative binomial cannot model the mean of normalised counts
over a group.

**NEBULA.** Keeps the cells and models the donor structure directly, splitting
the variance into a subject-level random effect and cell-level overdispersion.
Use it when the within-donor variation is the thing you care about, or when
pseudobulking throws away too many samples.

```r
res <- nebula_sc(
  obj,
  subject_col = "donor_id",           # the random effect, NOT sample or batch
  design = ~ condition + age,         # formula against the obs table
  coef = "conditiontreated",          # or `contrast`, not both
  genes_to_use = hvg_names,           # restrict this, see below
  nebula_params = params_nebula(nebula_method = "ln")
)

res                                   # print it, see the convergence warnings
res$results                           # data.table, one row per fitted gene
res$coefficients; res$se              # genes x coefficients
get_params(res)
```

A fit is milliseconds to seconds per gene, so running the full gene axis is
rarely what you want. Restrict `genes_to_use` to the HVGs or a candidate set.
`get_hvg()` hands back 0-based indices, so the names come from
`get_gene_names_from_idx(obj, get_hvg(obj), rust_based = TRUE)`.
Genes are streamed and fitted in batches, which is exact, NEBULA is
gene-independent.

Cells with a missing design or subject value are dropped with a warning. The
`ScNebula` print method reports how many genes failed to converge and how many
collapsed to a plain negative binomial, which is worth reading before you
believe the FDR column. `nebula_mc()` is the same method on `MetaCells`.

## Trajectory inference

MAGIC writes onto the object; PAGA and Palantir return results:

```r
obj          <- run_magic_sc(obj, features = genes,      # optional
                             magic_params = params_sc_magic())
paga_res     <- run_paga_sc(obj, cluster_col = "leiden_clusters")
palantir_res <- run_palantir_sc(obj, early_cell = "some_cell_id",
                                palantir_params = params_sc_palantir())
trends       <- run_gene_trends_sc(obj, palantir_res = palantir_res,
                                   features = genes,
                                   gene_trend_params = params_sc_gene_trends())
```

`run_gene_trends_sc()` fits the normalised counts by default; `use_magic = TRUE`
fits the MAGIC layer and needs `run_magic_sc()` first. Branch assignment is
tuned with `branch_params = params_sc_branch_selection()`.

`meld_sc()` (with `params_meld()`) scores per-cell condition density over the
graph, which is a different question from PAGA connectivity.

## Sample trajectories (scSLIDE)

A map of the samples rather than the cells. Needs HVGs and a PCA.

```r
res <- run_scslide_sc(obj, sample_id_col = "donor", phenotype = "disease",
                      cell_type_col = "leiden",
                      scslide_params = params_scslide(n_folds = 5L))
dm <- sample_diffusion_map(res)
dm$dcs   # one row per sample, DC_1 to DC_n
```

`n_folds = 1L` is Seurat's way and lets the PLS see the labels of the samples it
embeds. Cross-fit when you report how well a component separates the phenotype.

## Copy number inference

numbat's expression path. Needs raw counts, gene loci and normal reference
cells; no HVGs, PCA or kNN.

```r
res <- infer_cnv_sc(obj, reference_col = "cell_type",
                    reference_groups = c("T cell", "myeloid"),
                    gtf = "gencode.annotation.gtf.gz")
res$segments[state_post != "neu"]
obj <- add_sc_new_obs(obj, get_data(res))   # cnv_p_tumour, cnv_clone, ...
```

Give several normal cell types and leave `pool_reference = FALSE`. The default
`init_k = 3L` in `params_sc_cnv()` can leave two subclones in one branch, raise
it and compare. No altered segment gives a warning and `NA`.

## Bonsai trees

Bonsai builds a tree with every cell as a leaf, on Sanity's posterior log fold
changes and their error bars. No HVG selection or kNN needed; every gene is a
candidate and the signal-to-noise filter in `params_sc_bonsai()` picks them.

```r
tree <- bonsai_sc(obj, bonsai_params = params_sc_bonsai())   # BonsaiTree S3
tree <- relayout_bonsai(tree, layout = "equal_daylight")
obj  <- set_bonsai_embedding(obj, tree)                     # name = "bonsai"
```

`bonsai_sc()` does not touch the object; `set_bonsai_embedding()` stores the
leaf coordinates as an embedding. Runtime grows a bit faster than linear in the
cells, so for large data run it on `MetaCells`, where every metacell is a leaf.
`hvg` takes 1-indexed genes to restrict the candidates.

## NMF

```r
res <- nmf_sc(obj, k = 10L, nmf_hals_params = params_nmf_hals())
res <- stabilised_nmf_sc(obj, ...)     # multi-run, picks a stable solution
get_w(res); get_h(res); get_best_run(res)
```

`consensus_nmf_sc()` is the cNMF route: it clusters the factors across `n_runs`
and keeps the consensus rather than picking a winner, which is what you want
when the programmes matter more than the reconstruction error.

```r
res   <- consensus_nmf_sc(obj, k = 15L, n_runs = 30L,
                          cell_ids = NULL, gene_ids = NULL,
                          nmf_consensus_params = params_nmf_consensus())
sweep <- nmf_k_sweep_sc(obj, k_range = 5:25)   # diagnostic, leaves obj alone
plot(sweep)
```

The sweep reports consensus stability against reconstruction error and hands the
result back directly rather than storing it on the object. Both take
`cell_ids` / `gene_ids` to restrict the factorisation, and both work on
`MetaCells` too.

`get_hvg_data_sc()` gives you the HVG-restricted matrix if you want to factorise
that instead of the full thing.

## Reference mapping and annotation

**Symphony**, for projecting a query onto a built reference:

```r
ref   <- build_symphony_ref(reference_obj, ...)      # SymphonyReference
query <- map_symphony_query(ref, query_obj, params = params_symphony_map())
query <- transfer_labels_symphony(query, ref, ...)
query <- add_symphony_labels(query, ...)
```

**scType**, marker-based, no reference object needed:

```r
marker_list <- prepare_cell_markers(obj, cell_markers_dt)
scores      <- calc_sc_type_scores(obj, cell_marker_list = marker_list)
anno        <- score_clusters(scores, obj[[]][["leiden_clusters"]])
obj[["cell_type"]] <- anno$cell_type[match(clusters, anno$cluster_id)]
```

`cell_markers_dt` wants `cell_type` and `gene_id` columns, with `gene_id` in the
same identifier space as `var`. `assign_sc_type()` with `params_sctype_cells()`
does the per-cell variant.

## Ligand-receptor (NicheNet)

```r
influence <- generate_ligand_target_influence(
  ligand_seeds = ligand_seeds,              # list(c("TGFB1", "TGFB2"), ...)
  ppi_network  = rbind(lr_network, ppi_network),
  grn_network  = grn_network,               # from/to/weight data.tables
  params       = params_ligand_target()
)
lt_matrix <- get_influence(influence)
obj_info  <- compute_expression_info_sc(obj, celltype_colname = "cell_type",
                                        genes = gene_ids)
activity  <- ligand_activity_scores(lt_matrix, geneset_of_interest, background)
top       <- prioritise_interactions(activity, obj_info, ...)
```

Networks come from outside bixverse. `genewalkR` is one source.

## Batch metrics

Batch mixing: `calculate_kbet_sc()`, `calculate_batch_asw_sc()`,
`calculate_lisi_sc()` (iLISI), `calculate_pcr_sc()`. Bio conservation, with a
cell type column: `calculate_lisi_sc(type = "cell_type")` (cLISI),
`calculate_cell_type_asw_sc()`, `calculate_graph_connectivity_sc()`.
`calculate_integration_metrics_sc()` runs all of them and returns one
scIB-style row, higher is better throughout. Run them on the uncorrected
embedding first so you have a baseline, otherwise the numbers mean nothing.

## Plot data extractors

bixverse computes, `bixverse.plots` draws. If you want the numbers rather than a
ggplot, or you don't have the plotting package installed:

`extract_embedding_data()`, `extract_dot_plot_data()`,
`extract_feature_plot_data()`, `extract_gene_violin_data()`,
`extract_gene_expression()`, `extract_paga_plot_data()`, `extract_feature_pair()`.

## Meta cells

Users never call `MetaCells()` directly. Three generators need a kNN on the
parent:

```r
knn_object <- get_knn_obj(obj)              # needed for diffusion coordinates

mc <- generate_bt_meta_cells_sc(obj,        # hdWGCNA-style, bootstrapped
        sc_meta_cell_params = params_sc_bt_metacells(
          target_no_metacells = 250L, knn = list(k = 25L)),
        regenerate_knn = TRUE)

mc <- generate_seacells_sc(obj, params_sc_seacells())
mc <- generate_supercells_sc(obj, params_sc_supercell())
```

The fourth, MetaCells2, works on the raw counts and builds its own graph per
pile, so no embedding or kNN is needed:

```r
mc <- generate_metacells2_sc(obj,
        mc2_params = params_sc_metacells2(),
        dac_params = params_sc_metacells2_dac())
```

MC2 aims for a target metacell size and UMI count rather than a fixed number of
metacells, and it leaves unconvincing cells unassigned. Rare gene modules are
piled together first (`rare_gene_modules` in `params_sc_metacells2_dac()`).
`mc@other_data$cell_info` and `$rare_gene_modules` carry the assignments.

The important structural difference: unlike `SingleCells`, a `MetaCells` object
**holds its counts in memory**, with plain data.tables for obs and var and no
DuckDB. It shares `ScCache` and dispatches through the `ScOrMc` S7 union, so the
familiar generics work on it directly: `find_hvg_sc()`, `calculate_pca_sc()`,
`find_neighbours_sc()`, `find_clusters_sc()`, `umap_sc()`, `aucell_sc()`,
`ucell_sc()`, `smooth_scores_sc()`, `vision_sc()`, `vision_w_autocor_sc()`,
`dialogue_sc()`, `fit_residuals_sc()`,
`hotspot_gene_cor_sc()`, `run_gene_trends_sc()`, `get_cell_names()`,
`get_gene_names()`. `get_hvg()` is 0-based there too.
`find_hvg_sc()` ignores `streaming` there and `calculate_pca_sc()` ignores
`sparse_svd`, since neither applies to an in-memory object. For residuals on
metacells prefer `method = "analytic_pearson"`; the `params_sc_sctransform()`
subsample defaults are sized for raw cells.

Metacell-specific:

```r
mc  <- calc_diffusion_coordinates(mc, knn_data = knn_object)
mc  <- calc_meta_cell_purity(mc, original_cell_type = cell_labels)
get_meta_cell_purity(mc)
calc_manifold_metrics(mc)                   # compactness, separation
merged <- merge_meta_cells(list(mc1, mc2))
mc_get_clr_offsets(mc)
save_meta_cells(mc, "mc.qs2"); mc <- load_meta_cells("mc.qs2")

res <- nebula_mc(mc, subject_col = "donor_id", design = ~ condition)
```

Plain `saveRDS()` loses the neighbour graph, use the pair above.

`nebula_mc()` is `nebula_sc()` over the aggregated counts, same arguments, same
`ScNebula` result. The offset defaults to the aggregated library sizes.

Merged objects set `is_merged = TRUE`, after which anything resolving back to
source cell indices bails out early. Pick which metacell method to use by
running the purity and manifold metrics on each of them, that's what
`vignettes/meta_cells.qmd` does.

Metacells are also the natural input to the bulk co-expression module methods in
`bulk.md`, which is usually the point of making them.

## Multi-modal (CITE-seq)

`SingleCellsMultiModal` inherits from `SingleCells` and adds an ADT arm. The
order is forced:

```r
mm <- SingleCellsMultiModal(dir_data = dir)

mm <- load_tenx_h5(mm, ...)                    # RNA first
# ... QC, set_cells_to_keep() ...

adt <- read_tenx_h5_adt(path)                  # or read_multi_tenx_h5_adt()
adt <- detect_adt_isotypes(adt)
adt <- remove_adt_isotypes(adt)

mm <- add_adt_counts_sc(mm, adt, method = "clr")
# DSB instead, extra args pass through ... to new_adt_counts_dsb():
mm <- add_adt_counts_sc(mm, adt, method = "dsb",
                        dsb_params = params_sc_dsb(),
                        empty_drops = empty_drop_matrix,
                        isotype_names = isotypes)

# RNA arm
mm <- find_hvg_sc(mm); mm <- calculate_pca_sc(mm)
# ADT arm, note the separate generic
mm <- calculate_pca_adt_sc(mm, no_pcs = 10L)
mm <- find_neighbours_sc(mm, modality = "adt")

mm <- generate_wnn_graph_sc(mm, modality_1 = "rna", modality_2 = "adt",
                            wnn_params = params_sc_wnn())
mm <- find_clusters_sc(mm, modality = "wnn")
mm <- umap_sc(mm, modality = "wnn")
```

Constraints:

- ADT goes on **after** RNA ingest and after `cells_to_keep` is settled.
  `add_adt_counts_sc()` subsets to the kept cells and asserts they all exist in
  the ADT rownames.
- ADT normalisation (CLR or DSB) is baked into `add_adt_counts_sc()`, there is
  no separate step.
- Four caches, selected by the `modality` argument: `"rna"`, `"adt"`,
  `"atac"`, `"wnn"`.
  Passing `modality != "rna"` to a generic on a plain `SingleCells` errors.
- `generate_wnn_graph_sc()` needs a PCA on **both** modalities.
  `get_wnn_weights()` returns the modality weights per cell.

Getters: `get_adt_names()`, `get_adt_feature_info()`, `get_adt_sample_info()`.

## Single cell ATAC

Two hosts. `SingleCellsAtac` is ATAC on its own: a `SingleCells` whose store
holds peaks or tiles, so `modality = "atac"` and the default both name it.
`SingleCellsMultiModal` carries ATAC as a third arm next to RNA (and ADT);
pass `modality = "atac"` to the shared generics. Feature ids are
`chr:start-end`, 0-based half-open. Vignettes: `atac_only` and
`atac_multiome`.

```r
# ATAC only, cells called from fragment counts (or cellranger = "singlecell.csv")
atac <- load_atac_fragments(
  SingleCellsAtac(dir_data = dir),
  fragments = fragments, peaks = peaks_bed, min_fragments = 3000L
)

# multiome: RNA first, then the ATAC store over the same cells
mm <- SingleCellsMultiModal(dir_data = dir)
mm <- load_tenx_h5(mm, h5_path = h5)
mm <- add_atac_tenx_sc(mm, h5_path = h5)    # or add_atac_fragments_sc()

# QC: atac_n_fragments, atac_nucleosome_signal, atac_tss_enrichment, ...
atac <- fragment_qc_sc(atac, fragments = fragments, gtf = gtf)
atac <- amulet_sc(atac, fragments = fragments, restrict_beds = blacklist)
profiles <- fragment_profiles_sc(atac, fragments = fragments, gtf = gtf)

# better peaks: call per cluster, then recount
peaks <- call_peaks_sc(atac, fragments = fragments, group_by = "leiden_clustering")
peaks <- remove_blacklisted(peaks, blacklist)
atac  <- annotate_peaks_sc(atac, gtf = gtf)  # closest_gene, distance_to_tss

# embedding
atac <- run_tfidf_sc(atac)
atac <- find_top_features_sc(atac, min_cutoff = "q25")
atac <- calculate_lsi_sc(atac, lsi_params = params_atac_lsi())  # or run_rlsi_sc()
get_lsi_depth_cor(atac)                     # component 1 usually tracks depth
atac <- find_neighbours_sc(atac, embd_to_use = "lsi")
atac <- umap_sc(atac, embd_to_use = "lsi")
```

Downstream:

- Markers test peaks with `modality = "atac"` (multiome) or by default
  (`SingleCellsAtac`). `method = NULL` picks `"lr"` on ATAC: logistic
  regression with library size as covariate. Results keyed by `feature_id`.
- `harmony_sc(obj, embd_to_use = "lsi", modality = "atac")` for batches.
- WNN: `generate_wnn_graph_sc(mm, modality_2 = "atac", embd_to_use_2 = "lsi")`.
- `gene_activity_sc()` returns a separate `SingleCells` (gene body plus
  promoter counts, `gene_id` without version). Reopen with
  `get_gene_activity()`. RNA tools run on it; mRNA-model methods (residuals,
  doublets) refuse it, gene length biased ones warn.
- `transfer_labels_seurat_sc(reference = rna, query = ga, label_column = ...,
  weight_embedding = get_embedding(atac, "lsi"))` moves RNA labels onto ATAC
  cells.
- `peak_to_gene_sc(mm, gtf = gtf, group_by = "fine_clusters")` correlates
  peaks with nearby genes over groups of cells, multiome only.
- Gene-only methods refuse peak or tile stores outright.
