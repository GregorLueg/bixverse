# Copy number inference from expression

**\[experimental\]** numbat's expression path over the counts on disk,
streamed in blocks of cells.

## Usage

``` r
rs_cnv_sc(
  f_path,
  cells_to_keep,
  gene_indices,
  chrom,
  start,
  end,
  ref_cells,
  ref_groups,
  cnv_params,
  verbose
)
```

## Arguments

- f_path:

  String. Path to the `counts_cells.bin` file.

- cells_to_keep:

  Integer. The cells to use (0-indexed!).

- gene_indices:

  Integer. The genes with a locus (0-indexed!).

- chrom:

  Integer. Chromosome (1 to 22) per gene.

- start, end:

  Integer. Position per gene in bp.

- ref_cells:

  Integer. The normal reference cells as positions into `cells_to_keep`
  (0-indexed!).

- ref_groups:

  Optional integer. Reference profile per entry of `ref_cells`
  (0-indexed!). `NULL` pools them into one.

- cnv_params:

  List. See
  [`params_sc_cnv()`](https://bixverse.github.io/bixverse/reference/params_sc_cnv.md).

- verbose:

  Integer. `0L` - quiet; `1L` - normal verbosity; `2L` - detailed
  verbosity.

## Value

A list with

- used - Integer. Cells that went through (0-indexed).

- reference - Integer. Profile per cell (0-indexed), `NA` for dropped
  cells.

- leaf - Integer. Leaf cluster per cell, `NA` for none.

- bins - List. The smoothed signal and the bin positions.

- segments - List. The columns of the consensus segment table.

- posteriors - List or `NULL`. Per-cell posteriors of the used cells.

- clones - List or `NULL`. Genotype posterior of the used cells.

## References

Gao, et al., Nat Biotechnol, 2023
