# copy number inference --------------------------------------------------------

source("helper_sc.R", local = TRUE)

test_temp_dir <- sc_test_dir("cnv")

## data ------------------------------------------------------------------------

# four autosomes of 100 genes, every style of chromosome label, then chrX.
# the tumour cells gain chr2 and lose the first half of chr3, the B cells have
# lineage genes on chr1

genes_per_chrom <- 100L
n_on <- 4L * genes_per_chrom
n_genes <- n_on + 20L
gene_no <- seq_len(n_genes) - 1L

loci <- data.table::data.table(
  gene_id = sprintf("ENSG%08d.3", gene_no),
  chrom = c(
    paste0(
      rep(c("", "chr", "Chr", "CHR"), each = genes_per_chrom),
      rep(1:4, each = genes_per_chrom)
    ),
    rep("chrX", 20L)
  ),
  start = (gene_no %% genes_per_chrom) * 20000L + 1L
)
loci[, end := start + 10000L]

qc_params <- params_sc_min_quality(
  min_unique_genes = 1L,
  min_lib_size = 1L,
  min_cells = 1L
)

make_object <- function(labels, tumour, dir, seed) {
  set.seed(seed)
  base <- rgamma(n_genes, shape = 2, scale = 1)
  mu <- matrix(base, length(labels), n_genes, byrow = TRUE)
  mu[labels == "B", 1:20] <- mu[labels == "B", 1:20] * 3
  mu[tumour, 101:200] <- mu[tumour, 101:200] * 1.5
  mu[tumour, 201:250] <- mu[tumour, 201:250] * 0.5
  counts <- matrix(rpois(length(mu), mu), nrow(mu))
  dimnames(counts) <- list(sprintf("c%i", seq_along(labels)), loci$gene_id)
  dir.create(dir, recursive = TRUE)
  load_r_data(
    object = SingleCells(dir_data = dir),
    counts = as(as(counts, "dMatrix"), "RsparseMatrix"),
    obs = data.table::data.table(
      cell_id = rownames(counts),
      cell_type = labels
    ),
    var = data.table::data.table(gene_id = loci$gene_id),
    sc_qc_param = qc_params,
    .verbose = FALSE
  )
}

labels <- rep(c("T", "B", "epi"), c(150L, 150L, 300L))
is_tumour <- labels == "epi"
sc_object <- make_object(
  labels,
  is_tumour,
  file.path(test_temp_dir, "sc"),
  seed = 7L
)

cnv_params <- params_sc_cnv(block_cells = 128L)

run_cnv <- function(object = sc_object, ...) {
  infer_cnv_sc(
    object = object,
    reference_col = "cell_type",
    ...,
    cnv_params = cnv_params,
    .verbose = FALSE
  )
}

## planted events --------------------------------------------------------------

res <- run_cnv(reference_groups = c("T", "B"), genes = loci)
calls <- res$segments[state_post != "neu"]

expect_equal(
  current = res$genes_used,
  target = loci$gene_id[seq_len(n_on)],
  info = "cnv - genes off the autosomes are dropped"
)

expect_equal(
  current = sort(unique(paste(calls$chrom, calls$state_post))),
  target = c("2 amp", "3 del"),
  info = "cnv - finds the planted gain and loss"
)

expect_true(
  current = mean(res$cells$p_tumour[is_tumour]) > 0.9 &&
    mean(res$cells$p_tumour[!is_tumour]) < 0.1,
  info = "cnv - tells tumour from normal cells"
)

expect_equal(
  current = dim(res$signal),
  target = c(length(labels), nrow(res$bin_table)),
  info = "cnv - signal is cells x bins"
)

gain <- calls[state_post == "amp"]$post_col[1]
expect_true(
  current = mean(res$p_cnv[is_tumour, gain]) > 0.9 &&
    mean(res$p_cnv[!is_tumour, gain]) < 0.1,
  info = "cnv - post_col points at the posterior of its segment"
)

expect_equal(
  current = names(res$log_odds),
  target = c("pooled", "loh", "del", "amp"),
  info = "cnv - log-odds per state"
)

expect_equal(
  current = unname(rowSums(res$clone_prob)),
  target = rep(1, length(labels)),
  tolerance = 1e-5,
  info = "cnv - genotype posterior sums to one"
)

expect_equal(
  current = unname(1 - res$clone_prob[, 1]),
  target = res$cells$p_tumour,
  tolerance = 1e-5,
  info = "cnv - the first genotype is the normal one"
)

expect_true(
  current = all(res$genotypes$clone > 0L) &&
    all(res$segments$state_post[res$genotypes$segment] != "neu"),
  info = "cnv - genotype events point at altered segments"
)

expect_stdout(
  current = print(res),
  pattern = "600 cells",
  info = "cnv - print method"
)

## obs -------------------------------------------------------------------------

sc_object <- add_sc_new_obs(sc_object, get_data(res))

expect_equal(
  current = unlist(sc_object[["cnv_p_tumour"]], use.names = FALSE),
  target = res$cells$p_tumour,
  info = "cnv - results land on the right cells in obs"
)

## loci from a gtf -------------------------------------------------------------

write_gtf <- function(path, gene_id, gene_name) {
  writeLines(
    sprintf(
      paste0(
        "%s\ttest\tgene\t%i\t%i\t.\t+\t.\tgene_id \"%s\"; ",
        "gene_name \"%s\"; gene_type \"protein_coding\";"
      ),
      loci$chrom,
      loci$start + 1L,
      loci$end,
      gene_id,
      gene_name
    ),
    path
  )
  path
}

# another version of the annotation than the one of the counts
via_id <- run_cnv(
  reference_groups = c("T", "B"),
  gtf = write_gtf(
    file.path(test_temp_dir, "ids.gtf"),
    sub("3$", "7", loci$gene_id),
    sprintf("G%i", gene_no)
  )
)

expect_equal(
  current = via_id[c("segments", "cells", "genes_used")],
  target = res[c("segments", "cells", "genes_used")],
  info = "cnv - a GTF gives the same result as the table"
)

via_name <- run_cnv(
  reference_groups = c("T", "B"),
  gtf = write_gtf(
    file.path(test_temp_dir, "names.gtf"),
    sprintf("X%i", gene_no),
    loci$gene_id
  ),
  match_on = "gene_name"
)

expect_equal(
  current = via_name$segments,
  target = res$segments,
  info = "cnv - genes can be matched by name"
)

## pooled reference ------------------------------------------------------------

pooled <- run_cnv(
  reference_groups = c("T", "B"),
  genes = loci,
  pool_reference = TRUE
)

expect_equal(
  current = unique(pooled$cells$reference),
  target = "reference",
  info = "cnv - one profile when pooled"
)

expect_true(
  current = 1L %in% pooled$segments[state_post != "neu"]$chrom,
  info = "cnv - pooled, the B cell genes read as a copy number change"
)

## no events -------------------------------------------------------------------

flat <- make_object(
  rep(c("T", "epi"), each = 200L),
  tumour = integer(),
  dir = file.path(test_temp_dir, "flat"),
  seed = 11L
)

expect_warning(
  current = run_cnv(flat, reference_groups = "T", genes = loci),
  pattern = "No altered",
  info = "cnv - warns without an event"
)

none <- suppressWarnings(
  run_cnv(flat, reference_groups = "T", genes = loci)
)

expect_true(
  current = all(none$segments$state_post == "neu") &&
    ncol(none$p_cnv) == 0L &&
    all(is.na(none$cells$p_tumour)) &&
    nrow(none$genotypes) == 0L,
  info = "cnv - no posteriors and no tumour call without an event"
)

## helpers ---------------------------------------------------------------------

expect_equal(
  current = bixverse:::.strip_ensembl_version(
    c("ENSG00000141510.18", "ENSMUSG00000059552.4", "AC012345.1", "TP53")
  ),
  target = c("ENSG00000141510", "ENSMUSG00000059552", "AC012345.1", "TP53"),
  info = "cnv - only Ensembl ids lose their version"
)

## guards ----------------------------------------------------------------------

expect_error(
  current = run_cnv(reference_groups = "T"),
  pattern = "exactly one",
  info = "cnv - needs loci"
)

expect_error(
  current = run_cnv(reference_groups = "NK", genes = loci),
  pattern = "No kept cell",
  info = "cnv - refuses a label without cells"
)

expect_error(
  current = run_cnv(
    reference_groups = "T",
    genes = data.table::copy(loci)[, chrom := "chrX"]
  ),
  pattern = "No gene has a locus",
  info = "cnv - refuses loci off the autosomes"
)

unlink(test_temp_dir, recursive = TRUE, force = TRUE)
