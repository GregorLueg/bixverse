# bixverse package <img src="man/figures/logo.png" align="right" height="138" alt="bixverse logo" />

[![r_package](https://img.shields.io/github/r-package/v/GregorLueg/bixverse?label=R_package&color=orange)](https://github.com/GregorLueg/bixverse/blob/main/DESCRIPTION)
[![bixverse status badge](https://gregorlueg.r-universe.dev/bixverse/badges/version)](https://gregorlueg.r-universe.dev/bixverse)
[![CI](https://github.com/GregorLueg/bixverse/actions/workflows/R-cmd-check.yml/badge.svg)](https://github.com/GregorLueg/bixverse/actions/workflows/R-cmd-check.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![pkgdown](https://img.shields.io/badge/pkgdown-website-1b5e9f?logo=github)](https://gregorlueg.github.io/bixverse/)
[![extendr](https://img.shields.io/badge/extendr-^0.9.0-276DC2)](https://extendr.github.io/extendr/extendr_api/)

## What this is

This is an *opinionated* package taking bioinformatics and computational
biology workflows from R and Python, reimplementing them in Rust and exposing
them through thin R wrappers. Gene set enrichment, co-expression modules,
biomedical ontologies, graph and diffusion methods, differential expression,
and a full single cell suite that goes from raw h5 to annotated clusters, plus
a huge number of analysis methods for single cell. Result? Blazingly fast 
performance with low memory usage, making large-scale analysis feasible without 
any cloud compute.

Every exported function validates its inputs on the R side. The heavy numerics
live in the standalone [bixverse-rs](https://crates.io/crates/bixverse-rs)
crate, so the R layer stays a wrapper and nothing more.

## Atlas scale on a laptop

<img src="man/figures/bixverse_single_cell.png" width="400" height="400" alt="atlas scale on small compute">

The 1 million cell PBMC data set from Parse Biosciences, end to end, on a
MacBook Air M3 with 24 GB. Parse's own guide for that same data set recommends
you move to the cloud and pick an instance with at least 8 threads and 160 GB
of RAM.

| Step | CPU | GPU |
|---|---|---|
| Stream and process to disk the 24 samples from mtx | ~90 s | |
| HVG selection (2k genes) | ~10 s | |
| PCA (32 components) | ~8 s | 5 s |
| kNN graph | ~15 s (NNDescent) | ~10 s (CAGRA) |
| Harmony v2 | ~4 s | ~4 s |

Nothing here loads the full matrix into memory at any point. Counts sit on disk 
in a Rust binary format, metadata sits in DuckDB, and the analysis streams data
in small chunks to not blow up your memory. You can even write pipelines like 
this here:

```r
pipeline <- sc_pipeline() %>>%
  step_hvg_sc(hvg_no = 2000L) %>>%
  step_pca_sc(no_pcs = 20L) %>>%
  step_harmony_sc(batch_column = "plate") %>>%
  step_neighbours_sc() %>>%
  step_clusters_sc(res = 0.5)

sc_object <- apply_pipeline(pipeline, sc_object)
```

Pipelines are inert. Nothing runs until you apply one, and the same chain works
on a `SingleCells`, on a `SingleCellsSubset`, or once per group via
`apply_pipeline_per_group()` (useful for sub cell type analysis).

Full walk-through: [scaling to millions of cells](https://gregorlueg.github.io/bixverse/articles/single_cell_big_data.html).
What changed in each release: [the changelog](https://gregorlueg.github.io/bixverse/news/index.html).
How it compares to other frameworks? 
[Check the benchmarks](https://github.com/bixverse/single-cell-benchmark/blob/main/docs/results.md)

## What's in it

| Domain | What's in there | Read more |
|---|---|---|
| Gene set enrichment | Hypergeometric tests, fgsea, GSVA, ssGSEA, singscore, mitch, plus GO-aware elim methods | [GSE methods](https://gregorlueg.github.io/bixverse/articles/gse_methods.html), [pathway activity](https://gregorlueg.github.io/bixverse/articles/pathway_activity.html) |
| (Single cell) Regulons | SCENIC, CisTarget motif enrichment, regulon binarisation | [bag of genes](https://gregorlueg.github.io/bixverse/articles/bag_of_genes_single_cells.html) |
| Bulk co-expression | CoReMo, stabilised ICA, contrastive PCA, NMF and consensus NMF, DGRDL | [co-expression modules](https://gregorlueg.github.io/bixverse/articles/bulk_coexpression_modules.html), [contrastive PCA](https://gregorlueg.github.io/bixverse/articles/cpca.html) |
| Bulk DGE | limma-voom via [edge-rs](https://crates.io/crates/edge-rs) (no limma or edgeR needed), Hedges' g effect sizes, batch correction, TPM and RPKM, structured handling of many contrasts | [bulk DGE](https://gregorlueg.github.io/bixverse/articles/bulk_dge.html) |
| Ontologies | Resnik, Lin and Wang semantic similarities over disease, phenotype and gene ontologies | [semantic similarities](https://gregorlueg.github.io/bixverse/articles/ontologies.html) |
| Graphs | Network diffusion, constrained page rank, reciprocal best hit graphs, similarity network fusion, community detection | [diffusions and communities](https://gregorlueg.github.io/bixverse/articles/genetic_diffusions.html) |
| Single cell | Streaming i/o, QC, doublet detection, HVG, PCA, Harmony v1 and v2, fastMNN, BBKNN, Seurat CCA and rPCA, LISI and ASW integration metrics, kNN and clustering, markers (Wilcoxon or Seurat's logistic regression), pseudobulk DGE, differential abundance with Milo and MiloDE, sample trajectories with scSLIDE, copy number inference, AUCell, UCell, hotspot, VISION, NMF, LDA | [start here](https://gregorlueg.github.io/bixverse/articles/thinking_single_cell.html), then the Single Cells menu |
| Single cell, counts | CellSweep ambient RNA removal, analytic Pearson residuals and scTransform v2 for HVG selection and PCA. Fit and HVG stream; residual PCA is dense, so it caps out before atlas scale | [CellSweep](https://gregorlueg.github.io/bixverse/articles/cell_sweep.html), [residuals](https://gregorlueg.github.io/bixverse/articles/single_cell_residuals.html) |
| Single cell, advanced | Clustering, cell type annotation, Symphony and Seurat reference mapping, CellPhoneDB and NicheNet ligand receptor, DIALOGUE multicellular programmes, Palantir and PAGA trajectories | [clustering and annotation](https://gregorlueg.github.io/bixverse/articles/cell_type_annotation.html), [ligand receptor](https://gregorlueg.github.io/bixverse/articles/ligand_receptor.html), [DIALOGUE](https://gregorlueg.github.io/bixverse/articles/dialogue.html), [trajectories](https://gregorlueg.github.io/bixverse/articles/trajectory_inference.html) |
| Meta cells | Generation, purity and entropy diagnostics, the full downstream analysis surface | [meta cells](https://gregorlueg.github.io/bixverse/articles/meta_cells.html) |
| Single cell ATAC | ATAC on its own or as multiome: fragments or Cell Ranger output in, fragment QC, AMULET multiplets, peak calling, TF-IDF and LSI, gene activity, differential accessibility, peak to gene links, label transfer from RNA | [ATAC only](https://gregorlueg.github.io/bixverse/articles/atac_only.html), [multiome](https://gregorlueg.github.io/bixverse/articles/atac_multiome.html) |
| Multi-modal | ADT counts, DSB normalisation, ATAC, WNN graphs | [multi-modal analysis](https://gregorlueg.github.io/bixverse/articles/multi_modal_single_cells.html) |

## The "bixverse ecosystem"

- [bixverse.plots](https://github.com/GregorLueg/bixverse.plots) for, you
  guessed it, plotting. Especially a large number of plotting helpers for
  single cell.
- [bixverse.gpu](https://github.com/GregorLueg/bixverse.gpu) for
  GPU-accelerated methods, built on
  [cubecl](https://github.com/tracel-ai/cubecl)/[Burn](https://burn.dev) with
  wgpu backends, so it works on (theoretically) any GPU. If you do single cell
  stuff, have a look. Some of the implementations in there make everything
  substantially faster.
- [manifoldsR](https://github.com/bixverse/manifoldsR) for manifold learning:
  UMAP, tSNE, diffusion maps, and a cool clustering method called
  [EVoC](https://github.com/TutteInstitute/evoc). Every 2D visualisation in the
  single cell suite goes through it.
- [genewalkR](https://github.com/bixverse/genewalkR) is the graph-heavy one.
  Ships a database of gene to gene interaction and regulatory networks. Useful
  across a lot of computational biology workflows.
- [bixverse for Python](https://bixverse.github.io/bixverse-rs/): the single
  cell suite now has a full Python wrapper over the same Rust core
  (`uv pip install bixverse`). Not a fan of R? You are covered.

## Installation

The easy route is r-universe. You get a pre-built binary, so no Rust toolchain
and no compile:

```r
install.packages(
  "bixverse",
  repos = c("https://gregorlueg.r-universe.dev", "https://cloud.r-project.org")
)
```

### From source

Building from source needs Rust on your system. Install guide
[here](https://www.rust-lang.org/tools/install), and the rextendr guys have
written a lot of further help on the Rust set up
[here](https://extendr.github.io/rextendr/index.html). (bixverse uses rextendr
to interface with Rust.)

1. In the terminal, install [Rust](https://www.rust-lang.org/tools/install)

```
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
```

2. In R, install [rextendr](https://extendr.github.io/rextendr/index.html):

```
install.packages("rextendr")
```

3. Install bixverse. Keep the r-universe repo in the list: `bixverse.plots`
lives there, not on CRAN.

```r
options(repos = c("https://gregorlueg.r-universe.dev", getOption("repos")))
devtools::install_github("https://github.com/GregorLueg/bixverse")
```

### Windows

Windows works. It used to not, and the reason turned out to be dull: nothing to
do with the Rust toolchain or the h5 cross-compile I blamed for a long time.
`R CMD INSTALL` builds in a deep temp directory, and the HDF5 C library that
gets compiled for h5ad support pushed the CMake object paths to 265 characters
against a 260 character `MAX_PATH`. The object file silently never lands, and
CMake then reports gcc as "not able to compile a simple test program". The build
now puts the cargo target directory in `~/.bixverse-cargo`, which is short
enough to stay clear of it.

## Where to start

The [package website](https://gregorlueg.github.io/bixverse/) is the main
entry point. Three routes depending on what you're after:

- [Why Rust is here](https://gregorlueg.github.io/bixverse/articles/rust_functions.html).
  A show case of how much faster Rust makes a lot of basic functions. If you
  want to integrate any of this into your own package, please feel free. MIT
  licence for the win.
- [Design choices for single cell](https://gregorlueg.github.io/bixverse/articles/design_single_cell.html).
  Read this before touching the single cell suite. It explains the on-disk
  layout, the trade-offs and why things are the way they are.
- [The PBMC3k walkthrough](https://gregorlueg.github.io/bixverse/articles/pbmc_single_cell.html)
  for a first end-to-end run on a small data set.

Working with an LLM coding agent? `install_agent_skill()` drops a bixverse
skill into your agent set up so it stops guessing at the API. From a shell:
`Rscript -e 'bixverse::skill_cli()' skill install`. `library(bixverse)` tells
you when the installed skill is older than the package.

## Roadmap

### Single and spatial transcriptomics

**To-do's:**

- [ ] [Slingshot](https://pubmed.ncbi.nlm.nih.gov/29914354/) for trajectory
  analysis, to sit alongside the Palantir and PAGA implementations that already
  ship.
- [ ] Full support of spatial transcriptomics via a dedicated `SpatialSpots`
  class, using the current Rust-based infrastructure for large scale analysis
  on local compute.

**Implemented**

- [x] Wire up [edge-rs](https://github.com/bixverse/edge-rs) to have 
  [NEBULA](https://www.nature.com/articles/s42003-021-02146-6) directly 
  integrated into the single cell framework. (Done in `"0.4.11"`).
- [x] Read and save h5ad and AnnData Zarr for easier interoperability with
  Python. (Solved thanks to [scx-core](https://crates.io/crates/scx-core))
- [x] Easy interoperability that chunks of data can be read in for neural
  network training in the corresponding deep learning frameworks, see 
  [Python bindings](https://bixverse.github.io/bixverse-rs/).

### Cross integration

Tighter integration with [bixverse.gpu](https://github.com/GregorLueg/bixverse.gpu)
and [bixverse.plots](https://github.com/GregorLueg/bixverse.plots), both in
active development.

### Documentation

There are already quite a few vignettes, but the amount of code in the package
is... quite substantial and there are methods hidden here and there that lack
any vignettes for now.

## For developers

Contributions are welcome! Point your agent at [AGENTS.md](/AGENTS.md), it has
the build commands, the architecture and the style guides. Still writing code by
hand? Respect. There is a [short version for humans](/info/code_style.md).

---

<p align="center">
  <a href="https://github.com/bixverse">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/bixverse/.github/main/profile/assets/bixverse-dark.png">
      <img alt="Part of bixverse" src="https://raw.githubusercontent.com/bixverse/.github/main/profile/assets/bixverse-light.png" width="240">
    </picture>
  </a>
</p>
