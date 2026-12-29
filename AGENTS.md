# Agent instructions

Read by Claude Code (via `CLAUDE.md`), Codex and other agents that
honour `AGENTS.md`. Humans are welcome too. One maintainer, Gregor,
works on this repo, and he often runs several agent sessions on it in
parallel, so assume another session may be changing things.

## What this is

`bixverse` is an R package that wraps bioinformatics and computational
biology methods (gene set enrichment, graphs, co-expression modules,
ontologies, and a full single cell suite) around a Rust core exposed via
[rextendr](https://github.com/extendr/rextendr)/extendr. Windows is
supported; the blocker used to be MAX_PATH during the HDF5 CMake build,
see `tools/config.R`.

## Commands

Build and install (compiles the Rust static lib, then regenerates
`R/extendr-wrappers.R`):

``` sh
R CMD INSTALL --preclean .
# or in R
devtools::install()
```

Tests use [tinytest](https://github.com/markvanderloo/tinytest), tests
live in `inst/tinytest/` and need the package installed:

``` r

tinytest::test_package("bixverse")                        # everything
tinytest::run_test_file("inst/tinytest/test_gsea.R")      # single file
```

Docs, formatting, Rust:

``` sh
air format .                                              # R formatter, 80 cols
cargo clippy --manifest-path=src/rust/Cargo.toml
```

``` r

devtools::document()   # roxygen2 8.1.1 (needs rdtools) -> man/, NAMESPACE
```

Pre-commit is configured (`air` formatting, large-file and R-artefact
guards).

`NOT_CRAN=1` in the environment enables non-CRAN build flags;
`tools/config.R` templates `src/Makevars{,.win}` from the `.in` files at
configure time. Builds are always release profile.

### Local development

Set `DEV_BUILD=true` before any build or `devtools::document()`. It
keeps the cargo target directory around instead of wiping it, so you are
not recompiling the whole dependency tree on every iteration.

``` r

Sys.setenv(DEV_BUILD = "true")
devtools::document()
devtools::install()
```

The Rust dependency is `bixverse-r`, the R bindings crate from the
[bixverse-rs](https://github.com/bixverse/bixverse-rs) workspace. While
a feature is in flight it is developed against a `[patch.crates-io]`
block in `src/rust/Cargo.toml` rather than a released crates.io version.
Patching `bixverse-r` alone is enough: it pulls `bixverse-rs` and the
other workspace crates from the same source through its workspace path
dependencies.

``` toml
# a branch on the remote, once the work is pushed
[patch.crates-io]
bixverse-r = { git = "https://github.com/bixverse/bixverse-rs", branch = "some-branch" }

# or a sibling checkout, for work that is not pushed yet (path from src/rust in
# the main checkout; a worktree sits deeper)
[patch.crates-io]
bixverse-r = { path = "../../../bixverse-rs/crates/bixverse-r" }
```

Check which of the two is active before building: a `path` override
needs that checkout to actually exist at that path. With a `git` patch,
new commits on the branch do not arrive on their own, the lock file pins
a SHA:

``` sh
cargo update --manifest-path=src/rust/Cargo.toml -p bixverse-r
```

The patch goes back to the published version only once the crate is
released through CI/CD, at which point `src/rust/Cargo.toml` and the
`version` in `[dependencies]` get bumped together.

## Architecture

### Rust split

The heavy numerical code does **not** live in this repo. It sits in the
standalone [`bixverse-rs`](https://crates.io/crates/bixverse-rs) crate,
which reaches this repo through `bixverse-r` (extendr conversions,
re-exports `bixverse-rs`). `src/rust/Cargo.toml` declares it with
features `single-cell`, `multi-modal`, `atac`, `dge`, `bonsai`, `cnv`,
`accelerate`, `h5`, `parquet`, `zarr` and `export`, plus `hdf5-filters`,
`zarr-blosc` and `export-zarr` off Windows and `hdf5-static` by default.
See “Local development” above for the patch block. Everything under
`src/rust/src/` is a thin extendr binding layer, one module per domain
(`base`, `data`, `enrichment`, `graph`, `meta_cell`, `methods`,
`ontology`, `single_cell`), registered in `src/rust/src/lib.rs` via
`extendr_module!`.

Algorithmic work belongs in `bixverse-rs`; this repo gets the binding
plus the R wrapper.

`R/extendr-wrappers.R` is **generated** during compilation
(`cargo run --bin document`, see `src/rust/document.rs`). Never edit it
by hand. Exposed Rust functions are prefixed `rs_*`; each should have an
R wrapper that does the input validation.

Every exported `rs_*` goes into the “Rust wrappers” section of
`_pkgdown.yml` (sorted), except those that read or write the internal
single cell store (`f_path_cell(s)` / `f_path_gene(s)`, a `counts_*.bin`
path or a store path). External formats (h5ad, 10x h5, fragments, BED,
GTF) are fine.

### R layer conventions

Files are grouped by prefix:

- `classes_*.R` - class definitions (S7 mostly, R6 where encapsulation
  is needed)
- `methods_*.R` - S7 generics and their methods for those classes
- `functions_*.R` - plain procedural functions
- `params-generated.R` / `checkmate-params-generated.R` /
  `params-prelude-generated.R` - the `params_*()` constructors and their
  `check*Params()` / `assert*Params()` pairs, generated by devforge from
  the specs in `inst/params/*.R`. Never edit them by hand: change the
  spec, then run `devforge::forge_params(".")`.
  `devforge::params_up_to_date(".")` is the drift guard.
- `checkmate_extensions.R` - the hand-written checkers that validate
  something other than a params list (files, cell names, marker lists),
  plus the MiloR checker, which carries only a subset of the kNN block
- `param_constructors.R` -
  [`params_sc_miloR()`](https://bixverse.github.io/bixverse/reference/params_sc_miloR.md),
  the one constructor a spec does not express

Every exported function validates its inputs with checkmate. Parameter
bundles are passed as lists built by `params_*()` and validated by the
matching `assert*Params()`.

`BixverseBaseClass` (`R/base_class.R`) is the S7 root providing
[`get_params()`](https://bixverse.github.io/bixverse/reference/get_params.md)
/
[`get_results()`](https://bixverse.github.io/bixverse/reference/get_results.md);
most analysis classes inherit from it. `R/classes_union.R` defines S7
unions (e.g. `ScOrMc = SingleCells | MetaCells`) so methods can be
shared. Small result objects use plain S3; their `print` methods must be
registered manually in `R/zzz.R` (S7/S3 interaction quirk).

### Single cell design

`SingleCells` (`R/classes_single_cell_.R`) holds no counts in memory. It
is a handle over a directory containing:

- `counts_cells.bin` / `counts_genes.bin` - Rust binary count format,
  accessed through the `SingleCellCountData` extendr object (an
  env-based class, not R6)
- `sc_duckdb.db` - obs/var tables via the `SingleCellDuckDB` R6 class
  (`R/classes_single_cell_db.R`)
- `memory.qs2` - the saved `ScMap`/`ScCache` state (`R/methods_sc_io.R`)

Two lightweight S3 side-cars ride along in the S7 object: `ScMap`
(gene/cell name to index maps, cells-to-keep, HVG indices) and `ScCache`
(PCA factors, loadings and singular values, other embeddings, kNN,
connectivities graph, MAGIC, residual fit). `SingleCellsMultiModal`
(`R/classes_single_cell_multimodal.R`) extends this with ADT and ATAC
assay layers. `SingleCellsAtac` (`R/classes_single_cell_atac.R`) is a
`SingleCells` whose own store holds peaks or tiles; on it
`modality = "atac"` names its own cache. Gene activity is a separate
`SingleCells` under `gene_activity/` in the experiment directory.

The ATAC tests need the chr22 fixtures from the `bixverse-rs` checkout,
see `inst/tinytest/helper_atac.R`; set `BIXVERSE_ATAC_FIXTURES` if it is
not a sibling. Without them the ATAC test files are skipped.

Gotcha: `ScMap` stores **0-based** indices for Rust. Setters like
[`set_cells_to_keep()`](https://bixverse.github.io/bixverse/reference/set_cells_to_keep.md)
subtract 1 on the way in; anything reading those slots and handing them
back to R must add 1.

## Code style

These guides are authoritative; `info/code_style.md` is the short
version for humans. Read the matching guide before writing or reviewing
code:

- R:
  [.claude/skills/r-style/SKILL.md](https://bixverse.github.io/bixverse/.claude/skills/r-style/SKILL.md)
- Rust:
  [.claude/skills/rust-style/SKILL.md](https://bixverse.github.io/bixverse/.claude/skills/rust-style/SKILL.md)

The essentials:

- KISS. Avoid deep inheritance and speculative abstraction.
- Document everything with roxygen2; assert every input with checkmate.
- `data.table` over tibble/data.frame. `purrr::map*` over the apply
  family.
- Anything beyond simple reshaping/aggregation goes to Rust.
- Avoid new R dependencies; Rust dependencies are fine.
- 80 column limit, enforced by `air`.
- No emojis anywhere.

Vignettes are quarto (`.qmd` in `vignettes/`), site config in
`_pkgdown.yml`.

Version bumps in `DESCRIPTION` on `main` auto-tag and cut a GitHub
release; keep `src/rust/Cargo.toml` version in sync.

## How to write code here

Before writing anything, walk down this list and stop at the first yes:

1.  Does this need to exist? No: skip it (YAGNI).
2.  Does base R or the Rust stdlib do it? Use it.
3.  Does a native platform feature do it? Use it.
4.  Does an installed dependency (or `bixverse-rs` upstream) do it? Use
    it.
5.  Is it one line? Write one line.
6.  Only then: the minimum that works.

- Write only the code the task asks for. No speculative options or
  scaffolding.
- Comments are rare: gotchas, invariants, non-obvious decisions. Delete
  dead code outright, no tombstones.
- If a docstring and the function body disagree, the body wins: fix the
  docstring.
- Do not guess APIs or signatures. Read the source, including
  `bixverse-rs` in `~/.cargo/registry`, or ask.
- Ask before removing or renaming exported functions.
- Do not touch `README.md` or `NEWS.md` unless asked. Say which docs a
  change leaves out of date.
- Measure before claiming. Reference values from other packages come
  from running them, never from memory.
- British English everywhere. No em dashes as punctuation.

## Working together

- One branch (or worktree) per task. Never push to `main`, never merge,
  never publish or bump versions unless asked. Gregor reviews and
  merges.
- Commit once the change builds and its tests pass. One-line messages,
  no body: `feat: ...`, `fix: ...`, `refactor: ...`, `docs: ...`,
  `test: ...`.
- Before planning, before each commit and before handing back, check the
  parent branch for drift (`git log --oneline HEAD..<parent>`) and
  rebase if it moved. On conflicts, stop and ask.
- Benchmarks only count on a quiet machine. Announce a timing run to the
  other sessions on the machine, run nothing heavy during someone else’s
  run, and mark numbers from an overlapping run as suspect.
