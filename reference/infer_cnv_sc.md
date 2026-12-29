# Infer copy numbers from expression

The expression path of numbat: smoothed log-ratios against normal
reference cells, a cell hierarchy, Poisson-lognormal HMMs on
pseudobulks, consensus segments, posteriors per cell and segment, and a
tumour versus normal call. The counts are streamed from disk in blocks,
so the count matrix is never in memory as a whole.

## Usage

``` r
infer_cnv_sc(
  object,
  reference_col,
  reference_groups,
  genes = NULL,
  gtf = NULL,
  match_on = c("gene_id", "gene_name"),
  pool_reference = FALSE,
  cnv_params = params_sc_cnv(),
  .verbose = TRUE
)
```

## Arguments

- object:

  `SingleCells` or `SingleCellsSubset` class.

- reference_col:

  String. The obs column with the cell labels.

- reference_groups:

  Character vector. The labels in `reference_col` that are normal cells.

- genes:

  Optional data.table. The gene loci, with `gene_id` (matching the genes
  of the object), `chrom`, `start` and `end` in bp. Provide this or
  `gtf`.

- gtf:

  Optional string. Gene annotation (GENCODE or Ensembl) to take the loci
  from.

- match_on:

  String. One of `c("gene_id", "gene_name")`. Which GTF attribute
  matches the genes of the object. The version suffix of Ensembl
  identifiers is ignored.

- pool_reference:

  Boolean. Pool all reference cells into one profile.

- cnv_params:

  List. Output of
  [`params_sc_cnv()`](https://bixverse.github.io/bixverse/reference/params_sc_cnv.md).

- .verbose:

  Boolean or integer. Controls verbosity and returns run times. `FALSE`
  -\> quiet, `TRUE` or `1L` -\> normal verbosity, `2L` -\> detailed
  verbosity.

## Value

A `ScCnvRes` S3 object. Add `cnv_reference`, `cnv_leaf`, `cnv_p_tumour`
and `cnv_clone` to the obs table via
[`add_sc_new_obs()`](https://bixverse.github.io/bixverse/reference/add_sc_new_obs.md)
and
[`get_data()`](https://bixverse.github.io/bixverse/reference/get_data.md).
The elements are:

- cells - data.table with one row per cell: `cell_id`, `used` (cells
  without counts are dropped, everything else is `NA` for them),
  `reference` (the profile it was compared against), `leaf` (cluster of
  the cell hierarchy), `mu` and `sigma` (baseline of the
  Poisson-lognormal fit), `p_tumour` and `clone` (most probable
  genotype, 0 is the normal one).

- signal - Numeric matrix of cells x bins with the smoothed log-ratios.

- bin_table - data.table with `chrom`, `start`, `end` and `n_genes` per
  bin.

- segments - data.table with the consensus segments. `state` is the HMM
  call, `state_post` the call after the retest (`"neu"`, `"amp"`,
  `"del"`, `"loh"`), `p_*` its posteriors, `post_col` the column in
  `p_cnv` (`NA` for neutral segments) and `confident` whether it passed
  the entropy and log-likelihood ratio filters.

- p_cnv - Numeric matrix of cells x altered segments with the posterior
  probability of the event.

- log_odds - Named list of matrices shaped as `p_cnv` with the log-odds
  against neutral: `pooled`, `loh`, `del` and `amp`.

- clone_prob - Numeric matrix of cells x genotypes.

- genotypes - data.table with the events of each genotype: `clone`,
  `segment` (row of `segments`) and `state` (`NA` unless the segment is
  multi-state). The normal genotype has none.

- genes_used - Character vector. The genes with a locus on chromosomes 1
  to 22.

- params - List with the parameters of the run.

Without an altered segment, `p_cnv`, `log_odds` and `clone_prob` have no
columns, and `p_tumour` and `clone` are `NA`.

## Details

Every reference label becomes its own profile and each cell is compared
against the one it correlates best with. A lineage-specific gene in one
normal cell type does not read as a copy number change that way. If the
data has a normal cell type close to the lineage of the tumour, add it.

No allele information is used, so a copy neutral loss of heterozygosity
is invisible here.

## References

Gao, et al., Nat Biotechnol, 2023; Patel, et al., Science, 2014.

## Examples

``` r
if (FALSE) { # \dontrun{
cnv <- infer_cnv_sc(
  sc,
  reference_col = "cell_type",
  reference_groups = c("T cell", "myeloid", "fibroblast"),
  gtf = "gencode.v44.annotation.gtf.gz"
)
cnv$segments[state_post != "neu"]
sc <- add_sc_new_obs(sc, get_data(cnv))
} # }
```
