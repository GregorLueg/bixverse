# Installing bixverse and its ecosystem

## The package itself

The easy route is r-universe. Pre-built binary, no Rust toolchain, no compile:

```r
install.packages(
  "bixverse",
  repos = c("https://bixverse.r-universe.dev", "https://cloud.r-project.org")
)
```

### From source

bixverse compiles a Rust static library at install time, so a Rust toolchain has
to be on the system first. Three steps, in order.

1. Rust, in the terminal:

```sh
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
```

2. rextendr, in R:

```r
install.packages("rextendr")
```

3. bixverse, with the r-universe repo that has `bixverse.plots` in the list:

```r
options(repos = c("https://gregorlueg.r-universe.dev", getOption("repos")))
devtools::install_github("https://github.com/bixverse/bixverse")
```

The first source install compiles the whole Rust dependency tree and takes a
while. That's normal, not a hang.

`SystemRequirements` is `Cargo`, `rustc >= 1.91` and `xz`. R 4.2 or newer.

## Windows

Supported, and covered by CI. It used to not be, so older answers and issue
threads will tell you to use WSL. Ignore them.

The two things that had to be solved both live in `tools/config.R`, which
templates `src/Makevars.win` from `src/Makevars.win.in` at configure time:

- MAX_PATH during the HDF5 CMake build, worked around by moving the cargo
  target directory to `~/.bixverse-cargo`
- the cross-ABI case, where cargo runs from an msvc host against a
  `-pc-windows-gnu` target and `hdf5-metno-src` names its output the msvc way

You need Rtools with a working toolchain and a Rust install whose host triple
matches. With Rust 1.101 and Rtools45, use the default `-pc-windows-msvc`
toolchain: a `-pc-windows-gnu` host needs Rust 1.100 or a newer Rtools.

## Optional dependencies

Most of bixverse works out of the box. These `Suggests` are pulled in only by
specific methods, and a missing one gives an error naming the package:

| Package | Needed for |
|---|---|
| `bixverse.plots` | nearly all single cell plotting |
| `Seurat` | `load_seurat()` |
| `fgsea` | benchmarking against the reference fgsea implementation |
| `GSVA` | benchmarking against reference GSVA |
| `singscore`, `mitch` | reference implementations for the pathway activity methods |
| `biomaRt` | gene identifier conversion |
| `ontologyIndex`, `ontologySimilarity` | ontology cross-checks |
| `qs2` | `save_sc_exp_to_disk(type = "qs2")`, the faster serialisation path |
| `SingleCellExperiment`, `SummarizedExperiment` | `load_sce()` |
| `quarto` | building vignettes |

Note that Scrublet and scDblFinder are **reimplemented in Rust** inside
bixverse. `scrublet_sc()` and `scdblfinder_sc()` do not need the original
Python or Bioconductor packages.

## The sister packages

bixverse is deliberately narrow. Several things a user will ask for live next
door.

| Package | What it is | Reach for it when |
|---|---|---|
| [bixverse.plots](https://github.com/GregorLueg/bixverse.plots) | plotting, heavily single cell | any `*_plot_sc()` function: `embedding_plot_sc`, `feature_plot_sc`, `dot_plot_sc`, `stacked_violin_plot_sc`, `violin_plot_sc`, `joint_plot_sc` |
| [bixverse.gpu](https://github.com/GregorLueg/bixverse.gpu) | GPU methods via cubecl/Burn on wgpu, so any GPU | large data. GPU Harmony, PCA and kNN searches. Worth it above a few hundred thousand cells |
| [manifoldsR](https://github.com/bixverse/manifoldsR) | UMAP, densMAP, tSNE, PHATE, ForceAtlas2, diffusion maps, EVoC clustering | it's already an `Imports` (0.8.0 or later), and all 2D embeddings route through it. `umap_sc()` takes `manifoldsR::params_umap()` |
| [genewalkR](https://github.com/bixverse/genewalkR) | gene-gene interaction and regulatory network database | you need a network to diffuse over or to seed a GRN analysis |

`manifoldsR` (an `Imports`) is on CRAN. `bixverse.plots` (a `Suggests`) lives on
`https://gregorlueg.r-universe.dev` and there is no `Remotes` field, so keep that
repo in `options(repos)` if you want the plots.
`bixverse.gpu` and `genewalkR` are separate installs.

## Checking an install

Run the smoke test in `SKILL.md`. It uses synthetic data and needs no network.
If it completes and the printed object shows a populated cache, the Rust side
compiled and linked correctly.

## Keeping this skill current

The skill is versioned with the package and stamped with the version it came
from. `library(bixverse)` warns when an installed copy is older. After
upgrading bixverse:

```r
bixverse::install_agent_skill(overwrite = TRUE)
```

or from a shell, with the library the project uses:

```sh
Rscript -e 'bixverse::skill_cli()' skill install --force
Rscript -e 'bixverse::skill_cli()' skill status
```

`agent = "codex"` installs to `.agents/skills`, the open standard's location
that Codex and other agents scan. `scope = "project"` (`--project`) installs
under the working directory instead of the home directory, so each project sees
the API of its own bixverse version.
