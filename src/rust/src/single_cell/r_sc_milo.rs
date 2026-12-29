//! Milo neighbourhoods (Dann, et al., Nat Biotechnol, 2022), the differential
//! expression on top of them, and MiloDE (Missarova, et al., Genome Biol,
//! 2024).

use bixverse_r::methods::dge_bulk::{EdgeRDgeRes, EdgeRQlParams};
use bixverse_r::prelude::*;
use bixverse_r::single_cell::sc_analysis::milo::*;
use edge_rs::glm::test::Tested;
use extendr_api::*;
use std::collections::HashMap;

use crate::single_cell::utils::knn_indices_processing;

////////////////////
// extendr Module //
////////////////////

extendr_module! {
    mod r_sc_milo;
    fn rs_make_milor_nhoods;
    fn rs_spatial_fdr;
    fn rs_milo_filter_nhoods;
    fn rs_milo_group_nhoods;
    fn rs_milo_group_dge;
    fn rs_milo_de;
}

/////////////
// Helpers //
/////////////

/// Milo membership as R hands it over
struct RMembership {
    /// Store cell per membership row
    cells: Vec<usize>,
    /// Membership row per non-zero
    rows: Vec<usize>,
    /// Neighbourhood per non-zero
    cols: Vec<usize>,
    /// Membership row of the index cell, per neighbourhood
    index_cell: Vec<usize>,
    /// 0-based sample per membership row
    sample_codes: Vec<usize>,
}

impl RMembership {
    /// Read the list from `.milo_membership()`.
    ///
    /// ### Params
    ///
    /// * `r_list` - The list
    ///
    /// ### Returns
    ///
    /// The membership, or an error on a missing element or a row past the
    /// kept cells.
    fn from_r_list(r_list: List) -> Result<Self> {
        let map: HashMap<&str, Robj> = r_list_to_map(r_list)?;
        let ints = |key: &str| -> Result<Vec<usize>> {
            map.get(key)
                .and_then(|v| v.as_integer_vector())
                .map(|v| v.r_int_convert())
                .ok_or_else(|| Error::Other(format!("The Milo membership has no integer `{key}`.")))
        };
        let res = Self {
            cells: ints("cells")?,
            rows: ints("rows")?,
            cols: ints("cols")?,
            index_cell: ints("index_cell")?,
            sample_codes: ints("sample_codes")?,
        };
        let n = res.cells.len();
        if res.rows.iter().chain(&res.index_cell).any(|&r| r >= n) || res.sample_codes.len() != n {
            return Err(Error::Other(format!(
                "The Milo membership does not match its {n} cells."
            )));
        }
        Ok(res)
    }

    /// Membership over its own rows, the kept cells.
    ///
    /// ### Returns
    ///
    /// The [MiloRNhoods] with only the membership and the index cells filled.
    fn on_kept_cells(&self) -> MiloRNhoods {
        nhoods_from_coo(
            self.rows.clone(),
            self.cols.clone(),
            self.index_cell.clone(),
            self.cells.len(),
        )
    }

    /// Membership and samples over the store's cell axis, which is what the
    /// readers index. Cells that are not kept belong to no neighbourhood, so
    /// the sample they carry never enters a count.
    ///
    /// ### Params
    ///
    /// * `n_store` - Cells in the store
    ///
    /// ### Returns
    ///
    /// The [MiloRNhoods] and one sample per store cell, or an error if a kept
    /// cell is past the store.
    fn on_store(&self, n_store: usize) -> Result<(MiloRNhoods, Vec<usize>)> {
        if self.cells.iter().any(|&c| c >= n_store) {
            return Err(Error::Other(
                "The Milo object holds cells the store does not have. Was it built on another \
                 experiment?"
                    .into(),
            ));
        }
        let to_store = |rows: &[usize]| rows.iter().map(|&r| self.cells[r]).collect();
        let mut samples = vec![0; n_store];
        for (&cell, &sample) in self.cells.iter().zip(&self.sample_codes) {
            samples[cell] = sample;
        }
        let nhoods = nhoods_from_coo(
            to_store(&self.rows),
            self.cols.clone(),
            to_store(&self.index_cell),
            n_store,
        );
        Ok((nhoods, samples))
    }
}

/// A [MiloRNhoods] without the differential abundance fields
///
/// ### Params
///
/// * `nhoods_i` - Cell per non-zero
/// * `nhoods_j` - Neighbourhood per non-zero
/// * `index_cells` - Index cell per neighbourhood
/// * `n_cells` - Number of cells
///
/// ### Returns
///
/// The [MiloRNhoods].
fn nhoods_from_coo(
    nhoods_i: Vec<usize>,
    nhoods_j: Vec<usize>,
    index_cells: Vec<usize>,
    n_cells: usize,
) -> MiloRNhoods {
    MiloRNhoods {
        index_cells,
        nhoods_x: vec![1.0; nhoods_i.len()],
        nhoods_i,
        nhoods_j,
        n_cells,
        kth_distances: Vec::new(),
        sample_counts: Vec::new(),
        nhood_overlap: Vec::new(),
    }
}

/// Group the neighbourhoods
///
/// ### Params
///
/// * `nhoods` - The membership
/// * `log_fc` - Log2 fold change per neighbourhood, NaN where untested
/// * `spatial_fdr` - Spatial FDR per neighbourhood, NaN where untested
/// * `group_params` - List with `da_fdr`, `min_overlap`, `max_lfc_delta` and
///   `seed`
///
/// ### Returns
///
/// The groups. Louvain is seeded, so the same input gives the same groups.
fn run_grouping(
    nhoods: &MiloRNhoods,
    log_fc: &[f64],
    spatial_fdr: &[f64],
    group_params: List,
) -> Result<MiloNhoodGroups> {
    let map: HashMap<&str, Robj> = r_list_to_map(group_params)?;
    let missing = |key: &str| Error::Other(format!("The grouping parameters have no `{key}`."));
    let da_fdr = map
        .get("da_fdr")
        .and_then(|v| v.as_real())
        .ok_or_else(|| missing("da_fdr"))?;
    let min_overlap = map
        .get("min_overlap")
        .and_then(|v| v.as_integer())
        .ok_or_else(|| missing("min_overlap"))?;
    let seed = map
        .get("seed")
        .and_then(|v| v.as_integer())
        .ok_or_else(|| missing("seed"))?;
    let max_lfc_delta = map.get("max_lfc_delta").and_then(|v| v.as_real());

    let graph = build_nhood_graph(nhoods).to_extendr()?;
    group_nhoods(
        &graph,
        log_fc,
        spatial_fdr,
        da_fdr,
        min_overlap as usize,
        max_lfc_delta,
        seed as usize,
    )
    .to_extendr()
}

////////////
// Nhoods //
////////////

/// Generate the neighbourhoods akin to the miloR approach
///
/// @description
/// `r lifecycle::badge("experimental")`
///
/// @param embd Numeric matrix. Represents the matrix used to generate the kNN
/// graph and will be used to refine the neighbourhoods.
/// @param knn_indices Integer matrix. Each row represents a given cell and
/// the columns the neighbours. (0-indexed!)
/// @param sample_ids Integer vector. 0-indexed(!) sample label per cell, in
/// `0..n_samples`. One entry per row of `embd`.
/// @param n_samples Integer. Number of distinct samples.
/// @param milor_params Named list. Contains the parameters for running the
/// miloR approach.
/// @param order String. One of `c("first", "second")`. `"second"` reaches
/// every cell within two edges of the index cell, as MiloDE does.
/// @param seed Integer. Seed for reproducibility.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with the following elements:
/// \itemize{
///  \item index_cell - Integer. 0-indexed positions of the cells defining the
///  neighbourhood.
///  \item nhoods_i - Integer. 0-indexed positions of the cells in the
///  neighbourhood, the index cell included.
///  \item nhoods_j - Integer. 0-indexed neighbourhood the cell belongs to.
///  \item nhoods_x - Numeric. The x-value of the COO type matrix, always
///  `1.0`.
///  \item nrows - Integer. Number of cells in the matrix
///  \item ncols - Integer. Number of refined neighbourhoods.
///  \item kth_distances - Numeric. Distance of each index cell to its last
///  kNN neighbour, for the spatial FDR.
///  \item sample_counts - Numeric matrix of neighbourhoods x samples. The
///  cells of each sample found in each neighbourhood.
///  \item nhood_overlap - Numeric. Cells each neighbourhood shares with all
///  the others, the `"graph-overlap"` weighting for the spatial FDR.
/// }
///
/// @export
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_make_milor_nhoods(
    embd: RMatrix<f64>,
    knn_indices: RMatrix<i32>,
    sample_ids: Vec<i32>,
    n_samples: usize,
    milor_params: List,
    order: &str,
    seed: usize,
    verbose: usize,
) -> Result<List> {
    let milor_params = MiloRParams::from_r_list(milor_params)?;
    let order = match order {
        "first" => NhoodOrder::First,
        "second" => NhoodOrder::Second,
        other => {
            return Err(Error::Other(format!(
                "`order` must be 'first' or 'second', got '{other}'."
            )))
        }
    };
    let embd = r_matrix_to_faer_fp32(&embd);
    let knn = knn_indices_processing(knn_indices);
    let sample_ids = sample_ids.r_int_convert();

    let mut res = make_milor_nhoods(
        embd.as_ref(),
        &knn,
        &sample_ids,
        n_samples,
        &milor_params,
        seed,
        verbose,
    )
    .to_extendr()?;

    if order == NhoodOrder::Second {
        // the k-distances belong to the index cells, so they stay
        let second = build_milo_nhoods(&knn, &res.index_cells, &sample_ids, n_samples, order)
            .to_extendr()?;
        res = MiloRNhoods {
            kth_distances: res.kth_distances,
            ..second
        };
    }

    let n_nhoods = res.index_cells.len();
    let sample_counts = RMatrix::new_matrix(n_nhoods, n_samples, |r, c| {
        res.sample_counts[r * n_samples + c]
    });

    Ok(list!(
        index_cell = res.index_cells.r_int_convert(),
        nhoods_i = res.nhoods_i.r_int_convert(),
        nhoods_j = res.nhoods_j.r_int_convert(),
        nhoods_x = res.nhoods_x,
        nrows = res.n_cells as i32,
        ncols = n_nhoods as i32,
        kth_distances = res.kth_distances,
        sample_counts = sample_counts,
        nhood_overlap = res.nhood_overlap
    ))
}

/// Weighted Benjamini-Hochberg over overlapping neighbourhoods
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Milo's spatial FDR. Neighbourhoods overlap, so the tests are not
/// independent and a plain BH is anti-conservative. Each p-value is weighted
/// by the reciprocal of its connectivity and the step-up runs on those
/// weights. Non-finite p-values are carried through untouched and take no part
/// in the adjustment.
///
/// @param p_values Numeric vector. One raw p-value per tested neighbourhood.
/// @param connectivity Numeric vector. The matching connectivity per
/// neighbourhood, either the k-th neighbour distances or the neighbourhood
/// overlaps. A zero connectivity gets a weight of one, as in the upstream.
///
/// @returns The adjusted p-values, in the input order.
///
/// @references Dann, et al., Nat Biotechnol, 2022
///
/// @export
#[extendr]
fn rs_spatial_fdr(p_values: &[f64], connectivity: &[f64]) -> Result<Vec<f64>> {
    spatial_fdr(p_values, connectivity).to_extendr()
}

/// Greedy set cover of the cells by the Milo neighbourhoods
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Each round keeps the neighbourhood covering the most still uncovered
/// cells, ties to the lowest index.
///
/// @param nhoods Named list with the membership, from
/// `bixverse:::.milo_membership()`.
///
/// @returns The 0-indexed(!) neighbourhoods to keep, ascending.
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_milo_filter_nhoods(nhoods: List) -> Result<Vec<i32>> {
    let nhoods = RMembership::from_r_list(nhoods)?.on_kept_cells();
    Ok(filter_redundant_nhoods(&nhoods)
        .to_extendr()?
        .r_int_convert())
}

/// Group differentially abundant Milo neighbourhoods
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Seeded Louvain over the overlap graph of the significant neighbourhoods
/// that change in the same direction.
///
/// @param nhoods Named list with the membership, from
/// `bixverse:::.milo_membership()`.
/// @param log_fc Numeric vector. Log2 fold change per neighbourhood, `NaN`
/// where untested.
/// @param spatial_fdr Numeric vector. Spatial FDR per neighbourhood, `NaN`
/// where untested.
/// @param group_params Named list with `da_fdr`, `min_overlap`,
/// `max_lfc_delta` (or `NULL`) and `seed`.
///
/// @returns Integer vector with the 0-indexed(!) group per neighbourhood, `-1`
/// where unassigned.
///
/// @references Dann, et al., Nat Biotechnol, 2022
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_milo_group_nhoods(
    nhoods: List,
    log_fc: &[f64],
    spatial_fdr: &[f64],
    group_params: List,
) -> Result<Vec<i32>> {
    let nhoods = RMembership::from_r_list(nhoods)?.on_kept_cells();
    let groups = run_grouping(&nhoods, log_fc, spatial_fdr, group_params)?;
    Ok(groups
        .assignments()
        .iter()
        .map(|g| g.map_or(-1, |g| g as i32))
        .collect())
}

/////////
// DGE //
/////////

/// edgeR on the pseudobulks of one Milo neighbourhood group
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Regroups the neighbourhoods with the same settings and seed, then tests one
/// group: against other groups within each sample if `design` is `NULL`,
/// between the samples otherwise.
///
/// @param f_path_gene String. Path to the `counts_genes.bin` file.
/// @param nhoods Named list with the membership, from
/// `bixverse:::.milo_membership()`.
/// @param log_fc Numeric vector. See [bixverse::rs_milo_group_nhoods()].
/// @param spatial_fdr Numeric vector. See [bixverse::rs_milo_group_nhoods()].
/// @param group_params Named list. See [bixverse::rs_milo_group_nhoods()].
/// @param gene_indices Integer. 0-indexed(!) genes to test.
/// @param group Integer. The 0-indexed(!) group to test.
/// @param baseline Integer or `NULL`. The 0-indexed(!) reference group. `NULL`
/// pools the other groups. Ignored with a `design`.
/// @param design Numeric matrix of samples x coefficients, or `NULL`.
/// @param edger_params Named list, see [bixverse::params_edger_ql()]. With a
/// `design` also `coef` (0-indexed) or `contrast` and `n_contrasts`.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list, see [bixverse::rs_edger_ql()]. `features_to_keep` spans
/// `gene_indices`.
///
/// @references Dann, et al., Nat Biotechnol, 2022
///
/// @export
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_milo_group_dge(
    f_path_gene: &str,
    nhoods: List,
    log_fc: &[f64],
    spatial_fdr: &[f64],
    group_params: List,
    gene_indices: Vec<i32>,
    group: usize,
    baseline: Nullable<i32>,
    design: Nullable<RMatrix<f64>>,
    edger_params: List,
    verbose: usize,
) -> Result<List> {
    let reader = ParallelSparseReader::new(f_path_gene).to_extendr()?;
    let (nhoods, samples) =
        RMembership::from_r_list(nhoods)?.on_store(reader.dims().total_cells)?;
    let groups = run_grouping(&nhoods, log_fc, spatial_fdr, group_params)?;
    let genes = gene_indices.r_int_convert();
    let params = EdgeRQlParams::from_r_list(edger_params.clone())?;

    let res = match design {
        Nullable::Null => nhood_group_markers(
            &reader,
            &genes,
            &groups,
            group,
            baseline.into_option().map(|b| b as usize),
            &samples,
            &params,
            verbose,
        ),
        Nullable::NotNull(design) => {
            let tested = Tested::from_r_map(&r_list_to_map(edger_params)?)?;
            nhood_group_dge(
                &reader,
                &genes,
                &groups,
                group,
                &samples,
                &mat_to_flat_row_major(r_matrix_to_faer(&design)),
                design.ncols(),
                &tested,
                &params,
                verbose,
            )
        }
    }
    .to_extendr()?;

    let EdgeRDgeRes {
        genes_to_keep,
        log_fc,
        log_cpm,
        f_stat,
        p_val,
        fdr,
        ..
    } = res.dge;

    Ok(list!(
        features_to_keep = genes_to_keep,
        log_fc = log_fc,
        log_cpm = log_cpm,
        f_stat = f_stat,
        p_values = p_val,
        fdr = fdr
    ))
}

/// MiloDE: edgeR within each neighbourhood
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Pseudobulks the cells of each neighbourhood per sample and tests the design
/// with edgeR's quasi-likelihood chain, after `estimateDisp`.
///
/// @param f_path_cell String. Path to the `counts_cells.bin` file.
/// @param nhoods Named list with the membership, from
/// `bixverse:::.milo_membership()`.
/// @param selected Integer or `NULL`. The 0-indexed(!) neighbourhoods to
/// test. `NULL` tests all.
/// @param gene_indices Integer. 0-indexed(!) genes, which are also the library
/// sizes.
/// @param design Numeric matrix of samples x coefficients.
/// @param milo_de_params Named list. The elements of
/// [bixverse::params_edger_ql()] plus `min_cells_per_sample`, `min_count` and
/// `coef` (0-indexed) or `contrast` and `n_contrasts`.
///
/// @returns A list with the following elements:
/// \itemize{
///   \item nhood - Integer. The 0-indexed requested neighbourhoods.
///   \item status - String. The outcome of each fit.
///   \item n_samples - Integer. Samples left in each fit.
///   \item gene_nhood - Integer. 0-indexed neighbourhood per tested gene.
///   \item gene - Integer. 0-indexed gene per tested gene.
///   \item log_fc - Log2 fold changes.
///   \item f_stat - Quasi-likelihood F statistics.
///   \item p_values - Raw p-values.
///   \item fdr - FDR over the genes of the neighbourhood.
///   \item spatial_fdr - FDR over the neighbourhoods that tested the gene.
/// }
///
/// @references Missarova, et al., Genome Biol, 2024
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_milo_de(
    f_path_cell: &str,
    nhoods: List,
    selected: Nullable<Vec<i32>>,
    gene_indices: Vec<i32>,
    design: RMatrix<f64>,
    milo_de_params: List,
) -> Result<List> {
    let reader = ParallelSparseReader::new(f_path_cell).to_extendr()?;
    let (nhoods, samples) =
        RMembership::from_r_list(nhoods)?.on_store(reader.dims().total_cells)?;
    let selected: Option<Vec<usize>> = selected.into_option().map(|s| s.r_int_convert());
    let params = MiloDeParams::from_r_list(milo_de_params.clone())?;
    let design = DeDesign {
        n_coef: design.ncols(),
        design: mat_to_flat_row_major(r_matrix_to_faer(&design)),
        tested: Tested::from_r_map(&r_list_to_map(milo_de_params)?)?,
    };

    let res = de_nhoods(
        &reader,
        &gene_indices.r_int_convert(),
        &nhoods,
        selected.as_deref(),
        &samples,
        &design,
        &params,
    )
    .to_extendr()?;

    let status: Vec<&str> = res
        .iter()
        .map(|h| match h.status {
            MiloDeStatus::Tested => "tested",
            MiloDeStatus::Empty => "empty",
            MiloDeStatus::InsufficientSamples => "insufficient_samples",
            MiloDeStatus::RankDeficient => "rank_deficient",
            MiloDeStatus::ZeroLibrary => "zero_library",
            MiloDeStatus::NoGenes => "no_genes",
        })
        .collect();
    let genes = || res.iter().flat_map(|h| &h.genes);
    let real = |f: fn(&MiloDeGene) -> f64| genes().map(f).collect::<Vec<f64>>();

    Ok(list!(
        nhood = res.iter().map(|h| h.nhood as i32).collect::<Vec<_>>(),
        status = status,
        n_samples = res
            .iter()
            .map(|h| h.samples.len() as i32)
            .collect::<Vec<_>>(),
        gene_nhood = res
            .iter()
            .flat_map(|h| std::iter::repeat_n(h.nhood as i32, h.genes.len()))
            .collect::<Vec<_>>(),
        gene = genes().map(|g| g.gene as i32).collect::<Vec<_>>(),
        log_fc = real(|g| g.log_fc),
        f_stat = real(|g| g.f_stat),
        p_values = real(|g| g.p_value),
        fdr = real(|g| g.fdr),
        spatial_fdr = real(|g| g.spatial_fdr)
    ))
}
