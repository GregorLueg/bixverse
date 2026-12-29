# Single cell count data handler

**\[experimental\]** A class for handling single cell count data stored
on disk in two complementary binary representations: a CSR-like layout
(`f_path_cells`) for fast cell-wise access and a CSC-like layout
(`f_path_genes`) for fast gene-wise access. Both raw counts and
log-normalised counts are stored side by side. Provides methods for
ingesting data from R, `h5ad`, `mtx` and 10x CellRanger h5 sources
(including multi-file workflows), converting between layouts, retrieving
slices of the matrix, merging existing binary objects and writing
CellSweep-denoised counts.

## Arguments

- f_path_cells:

  (`character`)  
  Path to the `.bin` file for the cell-based (CSR-like) representation.

- f_path_genes:

  (`character`)  
  Path to the `.bin` file for the gene-based (CSC-like) representation.

- n_cells:

  (`integer`)  
  Number of cells represented in the data.

- n_genes:

  (`integer`)  
  Number of genes represented in the data.

## Value

A new instance of the `SingleCellCountData` class.

## Methods

### Method `new`

Create a new instance of the class

#### Arguments

- `f_path_cells`:

  (`character`)  
  Path to the `.bin` file for the cell-based representation.

- `f_path_genes`:

  (`character`)  
  Path to the `.bin` file for the gene-based representation.

#### returns

A new `SingleCellCountData` instance with `n_cells` and `n_genes`
initialised to zero.

### Method `get_shape`

Get the shape of the matrix

#### returns

An integer vector `c(n_cells, n_genes)`.

### Method `set_from_file`

Populate `n_cells` and `n_genes` from the cells binary file

#### description

Reads the header of the file at `f_path_cells` and updates the `n_cells`
and `n_genes` fields accordingly. Useful when reconnecting to an
existing object on disk.

#### returns

Invisible `NULL`.

### Method `r_data_to_file`

Write a CSR matrix from R to the cells binary file

#### Arguments

- `r_data`:

  (`list`)  
  A named list convertible into `CompressedSparseData2`. Must contain
  `"indptr"`, `"indices"` (0-indexed), `"data"`, `"nrow"`, `"ncol"` and
  `"cs_type"` (`"csr"` or `"csc"`).

- `qc_params`:

  (`list`)  
  Quality control parameters parseable into `MinCellQuality`.

- `verbose`:

  (`logical`)  
  Controls verbosity of the function.

#### description

Ingest a sparse matrix passed in from R, apply per-cell QC, and write
the result to `f_path_cells`.

#### returns

A list with `cell_indices` and `gene_indices` (0-indexed, surviving QC),
`lib_size` and `nnz`.

### Method `h5ad_to_file`

Write an h5ad file to the cells binary file

#### Arguments

- `cs_type`:

  (`character`)  
  Storage layout of the h5ad data. One of `"CSC"` or `"CSR"`.

- `h5_path`:

  (`character`)  
  Path to the h5ad file.

- `no_cells`:

  (`integer`)  
  Number of cells in the h5ad file.

- `no_genes`:

  (`integer`)  
  Number of genes in the h5ad file.

- `qc_params`:

  (`list`)  
  Quality control parameters parseable into `MinCellQuality`.

- `slot`:

  (`character`)  
  Where to find the raw counts. One of `"X"`, `"raw.X"` (or `"raw"`, for
  CellXGene data) or `"layers.counts"`. Unmatched values fall back to
  `"X"`.

- `verbose`:

  (`logical`)  
  Controls verbosity of the function.

#### returns

A list with `cell_indices` and `gene_indices` (0-indexed, surviving QC),
`lib_size` and `nnz`.

### Method `norm_h5ad_to_file`

Write an h5ad file with normalised counts to the cells binary file

#### Arguments

- `cs_type`:

  (`character`)  
  Storage layout of the h5 data. One of `"CSC"` or `"CSR"`.

- `h5_path`:

  (`character`)  
  Path to the h5 file.

- `no_cells`:

  (`integer`)  
  Number of cells in the h5 file.

- `no_genes`:

  (`integer`)  
  Number of genes in the h5 file.

- `obs_lib_size_col`:

  (`character`)  
  Name of the `obs` column containing total counts per cell (e.g.
  `"nCount_RNA"`).

- `target_size`:

  (`numeric`)  
  Target size used in the original normalisation (e.g. `1e4`).

- `qc_params`:

  (`list`)  
  Quality control parameters parseable into `MinCellQuality`.

- `verbose`:

  (`logical`)  
  Controls verbosity of the function.

#### description

For data sets where only normalised counts are available in `X`. Reads
library sizes from a specified `obs` column to reconstruct raw counts
before writing.

#### returns

A list with `cell_indices` and `gene_indices` (0-indexed, surviving QC),
`lib_size` and `nnz`.

### Method `h5ad_to_file_streaming`

Write an h5ad file to disk using streaming

#### Arguments

- `cs_type`:

  (`character`)  
  Storage layout of the h5 data. One of `"CSC"` or `"CSR"`.

- `h5_path`:

  (`character`)  
  Path to the h5 file.

- `no_cells`:

  (`integer`)  
  Number of cells in the h5 file.

- `no_genes`:

  (`integer`)  
  Number of genes in the h5 file.

- `qc_params`:

  (`list`)  
  Quality control parameters parseable into `MinCellQuality`.

- `slot`:

  (`character`)  
  Where to find the raw counts. One of `"X"`, `"raw.X"` (or `"raw"`, for
  CellXGene data) or `"layers.counts"`. Unmatched values fall back to
  `"X"`.

- `max_mem_gb`:

  (`numeric` or `NULL`)  
  Memory in GB for the cell-major transpose of a CSC file. `NULL` holds
  the whole matrix. Ignored for CSR.

- `verbose`:

  (`logical`)  
  Controls verbosity of the function.

#### description

Slower but lighter on memory than `h5ad_to_file`; streams the input
where possible.

#### returns

A list with `cell_indices` and `gene_indices` (0-indexed, surviving QC),
`lib_size` and `nnz`.

### Method `multi_h5ad_to_file`

Load multiple h5ad files into a single binary

#### Arguments

- `file_tasks`:

  (`list`)  
  A list of lists, each produced by the R prescan function. Each inner
  list must contain `exp_id`, `h5_path`, `cs_type`, `no_cells`,
  `no_genes` and `gene_local_to_universe` (0-indexed integer vector,
  `NA` for unmapped genes), plus an optional `raw_slot`.

- `universe_size`:

  (`integer`)  
  Total number of genes in the universe.

- `qc_params`:

  (`list`)  
  Quality control parameters (`min_unique_genes`, `min_lib_size`,
  `min_cells`, `target_size`).

- `verbose`:

  (`logical`)  
  Controls verbosity.

#### returns

A list with `global_gene_indices`, `total_cells`, `total_genes` and
`per_file` (a list of lists with `exp_id`, `cell_indices` (file-local,
0-indexed), `lib_size`, `nnz`).

### Method `mtx_to_file`

Write an mtx file to the cells binary file

#### Arguments

- `mtx_path`:

  (`character`)  
  Path to the mtx file, plain or gzipped (`.mtx.gz`, detected from the
  magic bytes).

- `qc_params`:

  (`list`)  
  Quality control parameters parseable into `MinCellQuality`.

- `cells_as_rows`:

  (`logical`)  
  `TRUE` if cells are rows in the mtx file, `FALSE` if cells are
  columns.

- `verbose`:

  (`logical`)  
  Controls verbosity of the function.

#### returns

A list with `cell_indices` and `gene_indices` (0-indexed, surviving QC),
`lib_size` and `nnz`.

### Method `mtx_to_file_streaming`

Write an mtx file to the cells binary file using streaming

#### Arguments

- `mtx_path`:

  (`character`)  
  Path to the mtx file, plain or gzipped (`.mtx.gz`, detected from the
  magic bytes).

- `qc_params`:

  (`list`)  
  Quality control parameters parseable into `MinCellQuality`.

- `cells_as_rows`:

  (`logical`)  
  `TRUE` if cells are rows in the mtx file, `FALSE` if cells are
  columns.

- `verbose`:

  (`logical`)  
  Controls verbosity of the function.

#### returns

A list with `cell_indices` and `gene_indices` (0-indexed, surviving QC),
`lib_size` and `nnz`.

### Method `multi_mtx_to_file`

Load multiple mtx files into a single binary

#### Arguments

- `file_tasks`:

  (`list`)  
  A list of lists, each containing `exp_id`, `mtx_path`, `cells_as_rows`
  and `gene_local_to_universe` (integer vector, `NA` for unmapped
  genes).

- `universe_size`:

  (`integer`)  
  Number of genes in the intersection universe.

- `qc_params`:

  (`list`)  
  Quality control parameters parseable into `MinCellQuality`.

- `verbose`:

  (`logical`)  
  Controls verbosity.

#### returns

A list with `global_gene_indices`, `total_cells`, `total_genes` and
`per_file` (a list of lists with `exp_id`, `cell_indices` (file-local,
0-indexed), `lib_size`, `nnz`).

### Method `tenx_h5_to_file_streaming`

Write a 10x CellRanger h5 file to the cells binary file using streaming

#### Arguments

- `h5_path`:

  (`character`)  
  Path to the 10x h5 file.

- `version`:

  (`character`)  
  One of `"auto"`, `"v2"` or `"v3"`. `"auto"`, and any unmatched value,
  detects the layout from the file.

- `no_cells`:

  (`integer`)  
  Number of cells (columns) in the file.

- `no_genes`:

  (`integer`)  
  Number of features (rows), including all modalities.

- `qc_params`:

  (`list`)  
  Quality control parameters parseable into `MinCellQuality`.

- `feature_type`:

  (`character` or `NULL`)  
  Target modality for v3. Defaults to `"Gene Expression"` when `NULL`.

- `verbose`:

  (`logical`)  
  Controls verbosity of the function.

#### description

Ingests the gene-expression modality from a CellRanger v2/v3 h5 file.
Other modalities (e.g. Antibody Capture) are filtered out via
`feature_type`.

#### returns

A list with `cell_indices` and `gene_indices` (0-indexed, surviving QC),
`lib_size` and `nnz`.

### Method `multi_tenx_h5_to_file`

Load multiple 10x CellRanger h5 files into a single binary

#### Arguments

- `file_tasks`:

  (`list`)  
  A list of lists, each produced by the R prescan function. Each inner
  list must contain `exp_id`, `h5_path`, `version` (`"v2"` or `"v3"`),
  `no_cells`, `no_genes`, `gene_local_to_universe` (integer vector, `NA`
  for unmapped / non-gene features) and `feature_type` (optional string,
  defaults to `"Gene Expression"`).

- `universe_size`:

  (`integer`)  
  Total number of genes in the universe.

- `qc_params`:

  (`list`)  
  Quality control parameters (`min_unique_genes`, `min_lib_size`,
  `min_cells`, `target_size`).

- `verbose`:

  (`logical`)  
  Controls verbosity.

#### returns

A list with `global_gene_indices`, `total_cells`, `total_genes` and
`per_file` (a list of lists with `exp_id`, `cell_indices` (file-local,
0-indexed), `lib_size`, `nnz`).

### Method `return_full_mat`

Return the full count matrix

#### Arguments

- `assay`:

  (`character`)  
  One of `"raw"` or `"norm"`. Selects whether raw counts or
  log-normalised counts are returned.

- `cell_based`:

  (`logical`)  
  If `TRUE`, the data is returned in CSR layout (cells as rows). If
  `FALSE`, the data is returned in CSC layout (genes as columns).

- `verbose`:

  (`logical`)  
  Controls verbosity of the function.

#### returns

A list with `indptr`, `indices` (0-indexed), `data`, `no_cells` and
`no_genes`, parseable into a sparse matrix in R. `data` is integer for
`"raw"` and double for `"norm"`.

### Method `get_cells_by_indices`

Return cells by index positions

#### Arguments

- `indices`:

  (`integer`)  
  The cell indices to return (1-indexed).

- `assay`:

  (`character`)  
  One of `"raw"` or `"norm"`.

#### description

Leverages the CSR-stored data for fast cell retrieval.

#### returns

A list with `indptr`, `indices` (0-indexed gene positions), `data`,
`no_cells` (number of returned cells) and `no_genes`, parseable into a
CSR matrix in R.

### Method `generate_gene_based_data`

Generate gene-based data from the cells binary file

#### Arguments

- `max_mem_gb`:

  (`numeric` or `NULL`)  
  Memory for the conversion buffers in GB, at 10 bytes per non-zero.
  `NULL` converts in a single phase.

- `verbose`:

  (`logical`)  
  Controls verbosity of the function.

#### description

Reads the `.bin` file at `f_path_cells` and writes a gene-friendly (CSC)
representation to `f_path_genes`. A parallel counting-sort transpose:
one pass counts the non-zeros per gene, then genes are converted in
phases that fit `max_mem_gb`. Each phase re-reads the cell file, so a
tighter budget trades time for memory.

#### returns

Invisible `NULL`.

### Method `archive`

Archive the cell-based binary for cold storage

#### Arguments

- `f_path_archive`:

  (`character`)  
  Path of the archive to write.

- `level`:

  (`integer`)  
  zstd compression level, 1 to 22.

- `verbose`:

  (`logical`)  
  Controls verbosity of the function.

#### description

Writes a zstd-compressed archive of `f_path_cells`. The gene-based file
is not archived; `restore_archive()` rebuilds it. Normalised values are
only stored for cells where they cannot be recomputed from the raw
counts.

#### returns

A list with `n_cells`, `nnz`, `n_norm_stored` and `archive_bytes`.

### Method `restore_archive`

Restore both binaries from an archive

#### Arguments

- `f_path_archive`:

  (`character`)  
  Path to the archive.

- `max_mem_gb`:

  (`numeric` or `NULL`)  
  Memory for the gene file conversion buffers in GB. `NULL` converts in
  a single phase.

- `verbose`:

  (`logical`)  
  Controls verbosity of the function.

#### description

Rebuilds `f_path_cells` from the archive, then generates `f_path_genes`
from it.

#### returns

Invisible `NULL`.

### Method `get_file_versions`

Read the file format versions of both binaries

#### description

Only reads the 64 byte header of each file, so it is cheap on large
stores.

#### returns

An integer vector `c(cells, genes)` with the file versions.

### Method `upgrade_to_v5`

Convert both binaries to the v5 file format in place

#### Arguments

- `codec`:

  (`character`)  
  One of `"lz4"`, `"zstd"` or `"none"`.

- `keep_backup`:

  (`logical`)  
  Keep the original files as `<path>.v<n>.bak`, `n` their version.

- `target_size`:

  (`numeric`)  
  Optional. The log-CPM target the store was normalised to, for a store
  whose header lacks it.

- `verbose`:

  (`logical`)  
  Controls verbosity of the function.

#### description

Converts into temporary files, checks the result opens and matches, then
swaps it in. A failure leaves the store untouched. Must not run while
anything else holds the files open.

#### returns

Invisible `NULL`.

### Method `get_genes_by_indices`

Return genes by index positions

#### Arguments

- `indices`:

  (`integer`)  
  The gene indices to return (1-indexed).

- `assay`:

  (`character`)  
  One of `"raw"` or `"norm"`.

#### description

Leverages the CSC-stored data for fast gene retrieval.

#### returns

A list with `indptr`, `indices` (0-indexed cell positions), `data`,
`no_cells` and `no_genes` (number of returned genes), parseable into a
CSC matrix in R.

### Method `get_nnz_genes`

Get the number of cells expressing each gene

#### Arguments

- `gene_indices`:

  (`integer` or `NULL`)  
  Optional 1-indexed gene indices. If `NULL`, results are returned for
  all genes.

#### returns

An integer vector of NNZ counts for the requested genes.

### Method `merge_sc_files`

Merge multiple existing bin files into the cells binary file

#### Arguments

- `merge_tasks`:

  (`list`)  
  A list of lists. Each inner list must contain `exp_id`,
  `bin_cells_path`, `cells_to_keep` (0-indexed integer vector) and
  `gene_local_to_universe` (0-indexed integer vector, `NA` for genes
  absent from the universe).

- `universe_size`:

  (`integer`)  
  Number of genes in the intersection universe.

- `renormalise`:

  (`logical`)  
  If `TRUE`, recompute `data_norm` against `target_size` using each
  cell's surviving raw counts. If `FALSE`, pass `data_norm` through
  untouched; the caller must guarantee all inputs were normalised
  against the same `target_size`.

- `target_size`:

  (`numeric`)  
  Target library size for renormalisation. Ignored when
  `renormalise = FALSE`.

- `verbose`:

  (`logical`)  
  Controls verbosity.

#### returns

A list with `total_cells`, `total_genes` and `per_file` (a list of lists
with `exp_id`, `lib_size`, `nnz`).

### Method `cellsweep`

Run CellSweep and write the denoised barcodes into the cells binary

One independent EM fit per sample, since the ambient profile is a
property of a single emulsion. Only the real barcodes are written: the
empty droplets exist to train the ambient profile, and barcodes that are
neither empty nor annotated are not part of the model.

Writes the cell-based file only; regenerate the gene-based companion
afterwards, as for a merge.

#### Arguments

- `f_path_source`:

  (`character`)  
  Path to the raw `counts_cells.bin`, which must still contain the empty
  droplets.

- `samples`:

  (`list`)  
  A list of lists. Each inner list must contain `sample_id`,
  `real_cells` and `empty_cells` (0-indexed integer vectors of store
  indices), `celltype_idx` (0-indexed integer vector, one entry per
  `real_cells` entry) and `n_celltypes`.

- `cellsweep_params`:

  (`list`)  
  The CellSweep model parameters. Missing entries fall back to the
  reference implementation's defaults.

- `target_size`:

  (`numeric`)  
  Library size the normalised layer is scaled to.

- `verbose`:

  (`integer`)  
  `0` silent, `1` per-sample progress, `2` per-EM-iteration.

#### returns

A list with `cell_order` (0-indexed source indices in output order),
`lib_size`, `nnz` and `fits` (one list per sample with `sample_id`,
`alpha`, `z_hat` (1-indexed), `beta`, `ambient`, `celltype_profiles`,
`n_celltypes`, `log_likelihood`, `n_iter` and `converged`).
