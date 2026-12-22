use bixverse_r::enrichment::lm_activity::LmActivityParams;
use bixverse_r::enrichment_r_wrapper::r_list_to_feature_set_weights;
use bixverse_r::methods::nmf_hals::consensus::ConsensusParams;
use bixverse_r::methods::nmf_hals::HalsOpts;
use bixverse_r::methods_r_wrapper::hals_opts_from_r_list;
use bixverse_r::prelude::*;
use bixverse_r::single_cell::sc_analysis::nichenet::prioritisation::ClusterExpressionStats;
use bixverse_r::single_cell::sc_analysis::{
    cellphonedb::*,
    dge_lr::{
        calculate_dge_grps_lr, calculate_dge_one_vs_many_lr, calculate_dge_one_vs_rest_lr, DgeLrRes,
    },
    dge_pathway_scores::*,
    dialogue::{dialogue_run, DialogueParams},
    hotspot::*,
    lm_activity::calculate_lm_activity,
    meld::*,
    module_scoring::*,
    nebula::{run_nebula, NebulaScParams},
    nichenet::activity_scoring::*,
    nichenet::ligand_regulatory_potential::*,
    nichenet::prioritisation::compute_cluster_expression_stats,
    nmf_sc::{nmf_consensus_run_sc, nmf_k_sweep_run_sc, nmf_multiple_run_sc, nmf_single_run_sc},
    regulon_binarise::{derive_regulon_thresholds, BinariseParams},
    scenic::*,
    ucell::{calculate_ucell, smooth_scores_knn, UcellParams},
    vision::*,
};
use extendr_api::*;
use faer::{Mat, MatRef};
use rayon::prelude::*;
use std::cmp::Ordering;

use crate::methods::nmf_utils::{consensus_res_to_r_list, k_sweep_to_r_list};
use crate::single_cell::utils::{
    dialogue_inputs_to_rust, dialogue_res_to_r_list, nebula_res_to_r_list, optional_knn,
    panel_size_from_mem, prep_nichenet_network, r_list_to_index_vecs, random_sig_genes,
    scores_to_r_matrix, ucell_signatures, vision_autocor_to_r_list,
};

////////////////////
// extendr Module //
////////////////////

extendr_module! {
    mod r_sc_analysis;
    // dge
    fn rs_calculate_dge_mann_whitney;
    fn rs_calculate_dge_one_vs_rest;
    fn rs_calculate_dge_one_vs_many;
    fn rs_calculate_dge_lr;
    fn rs_calculate_dge_one_vs_rest_lr;
    fn rs_calculate_dge_one_vs_many_lr;
    // aucell
    fn rs_aucell;
    fn rs_aucell_signed;
    // ucell
    fn rs_ucell;
    fn rs_smooth_scores_knn;
    // regulons
    fn rs_regulon_thresholds;
    // hotspot
    fn rs_hotspot_autocor;
    fn rs_hotspot_cluster_genes;
    fn rs_hotspot_gene_cor;
    // module scoring
    fn rs_module_scoring;
    // nebula
    fn rs_nebula_sc;
    // MELD
    fn rs_meld_sc;
    // vision
    fn rs_vision;
    fn rs_vision_with_autocorrelation;
    // lm activity
    fn rs_lm_activity_sc;
    // scenic
    fn rs_scenic_gene_filter;
    fn rs_scenic_grn;
    fn rs_scenic_grn_streaming;
    fn rs_top_k_targets;
    fn rs_importance_threshold;
    // nmf
    fn rs_nmf_single_sc;
    fn rs_nmf_multi_sc;
    fn rs_nmf_consensus_sc;
    fn rs_nmf_k_sweep_sc;
    // dialogue
    fn rs_dialogue_sc;
    // nichenet
    fn rs_generate_ligand_target_influence;
    fn rs_ligand_activity_scores;
    fn rs_compute_cluster_expr_stats;
    // cellphonedb
    fn rs_sc_cellphonedb;
}

//////////
// DGEs //
//////////

/// Calculate DGEs between cells based on Mann Whitney stats
///
/// @description
/// `r lifecycle::badge("experimental")`
/// The function will take two sets of cell indices and calculate the
/// differential gene expression based on the Mann Whitney test between the
/// two groups.
///
/// @param f_path String. Path to the `counts_cells.bin` file.
/// @param cell_indices_1 Integer. Index positions (0-indexed) of the cells
/// of group 1.
/// @param cell_indices_2 Integer. Index positions (0-indexed) of the cells
/// of group 2.
/// @param min_prop Numeric. Minimum proportion of expression in at least one
/// of the two groups to be tested.
/// @param alternative String. One of `c("twosided", "greater", "less")`. Null
/// hypothesis.
/// @param tie_correct Boolean. Correct the variance of the rank sum for ties.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with the following elements
/// \itemize{
///   \item lfc - Log fold changes between the two groups.
///   \item prop1 - Proportion of cells expressing the gene in group 1.
///   \item prop2 - Proportion of cells expressing the gene in group 2.
///   \item mean1 - Mean normalised value in group 1, zeros included.
///   \item mean2 - Mean normalised value in group 2, zeros included.
///   \item z_scores - Z-scores based on the Mann Whitney statistic.
///   \item p_values - P-values of the Mann Whitney statistic.
///   \item fdr - False discovery rate after BH adjustment
///   \item genes_to_keep - Boolean indicating which genes were tested.
/// }
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_calculate_dge_mann_whitney(
    f_path: String,
    cell_indices_1: &[i32],
    cell_indices_2: &[i32],
    min_prop: f64,
    alternative: String,
    tie_correct: bool,
    verbose: usize,
) -> extendr_api::Result<List> {
    let cell_indices_1 = cell_indices_1
        .iter()
        .map(|x| *x as usize)
        .collect::<Vec<usize>>();
    let cell_indices_2 = cell_indices_2
        .iter()
        .map(|x| *x as usize)
        .collect::<Vec<usize>>();

    let reader = ParallelSparseReader::new(&f_path).to_extendr()?;

    let dge_results: DgeMannWhitneyRes = calculate_dge_grps_mann_whitney(
        &reader,
        &cell_indices_1,
        &cell_indices_2,
        min_prop as f32,
        &alternative,
        tie_correct,
        verbose,
    )
    .to_extendr()?;

    Ok(list!(
        lfc = dge_results
            .lfc
            .iter()
            .map(|x| *x as f64)
            .collect::<Vec<f64>>(),
        prop1 = dge_results
            .prop1
            .iter()
            .map(|x| *x as f64)
            .collect::<Vec<f64>>(),
        prop2 = dge_results
            .prop2
            .iter()
            .map(|x| *x as f64)
            .collect::<Vec<f64>>(),
        mean1 = dge_results.mean1,
        mean2 = dge_results.mean2,
        z_scores = dge_results.z_scores,
        p_values = dge_results.p_vals,
        fdr = dge_results.fdr,
        genes_to_keep = dge_results.genes_to_keep
    ))
}

/// Convert an R list of integer vectors into cell groups
///
/// ### Params
///
/// * `cell_groups` - R list of 0-indexed integer cell index vectors.
///
/// ### Returns
///
/// One `Vec<usize>` per list element.
fn r_cell_groups_to_rust(cell_groups: &List) -> extendr_api::Result<Vec<Vec<usize>>> {
    (0..cell_groups.len())
        .map(|i| {
            Ok(cell_groups
                .elt(i)?
                .as_integer_vector()
                .ok_or_else(|| {
                    extendr_api::Error::Other(format!(
                        "Element {} of `cell_groups` is not an integer vector.",
                        i + 1
                    ))
                })?
                .r_int_convert())
        })
        .collect()
}

/// Calculate one-vs-rest Mann Whitney DGEs for every cell group
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Tests every cell group against all other grouped cells pooled, in a single
/// pass over the gene-based file. Cells in no group are ignored. Each group
/// filters genes on its own: a gene is tested for a group if it clears
/// `min_prop` in the group or in the rest, and the FDR is calculated over that
/// group's tested genes.
///
/// @param f_path String. Path to the `counts_genes.bin` file.
/// @param cell_groups List. List of integer vectors, each containing the index
/// positions (0-indexed) of the cells of one group.
/// @param min_prop Numeric. Minimum proportion of expression in the group or in
/// the rest to be tested.
/// @param alternative String. One of `c("twosided", "greater", "less")`. Null
/// hypothesis.
/// @param tie_correct Boolean. Correct the variance of the rank sum for ties.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with the elements below, one entry per tested gene and
/// group, flattened group-major.
/// \itemize{
///   \item group - Index (0-indexed) of the group in `cell_groups`.
///   \item gene_idx - Index (0-indexed) of the gene.
///   \item lfc - Log fold change of the group against the rest.
///   \item prop1 - Proportion of cells expressing the gene in the group.
///   \item prop2 - Proportion of cells expressing the gene in the rest.
///   \item mean1 - Mean normalised value in the group, zeros included.
///   \item mean2 - Mean normalised value in the rest, zeros included.
///   \item auroc - AUROC of the group against the rest.
///   \item z_scores - Z-scores based on the Mann Whitney statistic.
///   \item p_values - P-values of the Mann Whitney statistic.
///   \item fdr - False discovery rate after BH adjustment, per group.
/// }
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_calculate_dge_one_vs_rest(
    f_path: String,
    cell_groups: List,
    min_prop: f64,
    alternative: String,
    tie_correct: bool,
    verbose: usize,
) -> extendr_api::Result<List> {
    let groups = r_cell_groups_to_rust(&cell_groups)?;
    let reader = ParallelSparseReader::new(&f_path).to_extendr()?;

    let arms: Vec<DgeMannWhitneyRes> = calculate_dge_one_vs_rest_mann_whitney(
        &reader,
        &groups,
        min_prop as f32,
        &alternative,
        tie_correct,
        verbose,
    )
    .to_extendr()?;

    let mut group: Vec<i32> = Vec::new();
    let mut gene_idx: Vec<i32> = Vec::new();
    for (g, arm) in arms.iter().enumerate() {
        for (gene, _) in arm.genes_to_keep.iter().enumerate().filter(|(_, &k)| k) {
            group.push(g as i32);
            gene_idx.push(gene as i32);
        }
    }

    let concat_f32 = |f: fn(&DgeMannWhitneyRes) -> &Vec<f32>| -> Vec<f64> {
        arms.iter()
            .flat_map(|a| f(a).iter().map(|&x| x as f64))
            .collect()
    };
    let concat_f64 = |f: fn(&DgeMannWhitneyRes) -> &Vec<f64>| -> Vec<f64> {
        arms.iter().flat_map(|a| f(a).iter().copied()).collect()
    };

    Ok(list!(
        group = group,
        gene_idx = gene_idx,
        lfc = concat_f32(|a| &a.lfc),
        prop1 = concat_f32(|a| &a.prop1),
        prop2 = concat_f32(|a| &a.prop2),
        mean1 = concat_f64(|a| &a.mean1),
        mean2 = concat_f64(|a| &a.mean2),
        auroc = concat_f32(|a| &a.auroc),
        z_scores = concat_f64(|a| &a.z_scores),
        p_values = concat_f64(|a| &a.p_vals),
        fdr = concat_f64(|a| &a.fdr)
    ))
}

/// Calculate one-vs-many AUROC DGEs for specific markers
///
/// @description
/// `r lifecycle::badge("experimental")`
/// The function scores each reference group of cells against every other
/// group separately and summarises the results per gene across all of the
/// comparisons. This is the marker question: a gene that is specific to the
/// reference has to hold up against every rival, which a single pooled test
/// cannot answer because it is dominated by whichever rival contributes the
/// most cells. All reference groups come out of a single pass over the
/// gene-based file. Genes are filtered once, globally, so every comparison's
/// FDR is calculated over the same gene set.
///
/// @param f_path String. Path to the `counts_genes.bin` file.
/// @param cell_groups List. List of integer vectors, each containing the index
/// positions (0-indexed) of the cells of one group.
/// @param references Integer. Index positions (0-indexed) into `cell_groups` of
/// the reference groups to report. The rivals of each reference are all other
/// groups, in the order of `cell_groups`.
/// @param min_prop Numeric. Minimum proportion of expression in at least one
/// of the groups to be tested.
/// @param alternative String. One of `c("twosided", "greater", "less")`. Null
/// hypothesis.
/// @param tie_correct Boolean. Correct the variance of the rank sum for ties.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with the elements below. The per-comparison elements are
/// flattened reference-major, then rival-major, then gene. The summary elements
/// are flattened reference-major, then gene.
/// \itemize{
///   \item reference - Index (0-indexed) of the reference group, per
///   comparison row.
///   \item rival - Index (0-indexed) of the rival group, per comparison row.
///   \item auroc - AUROC of the reference against the rival.
///   \item lfc - Log fold change of the reference against the rival.
///   \item prop_other - Proportion of cells expressing the gene in the rival.
///   \item mean_other - Mean normalised value in the rival, zeros included.
///   \item z_scores - Z-scores based on the Mann Whitney statistic.
///   \item p_values - P-values of the Mann Whitney statistic.
///   \item fdr - False discovery rate after BH adjustment, per comparison.
///   \item summary_reference - Index (0-indexed) of the reference group, per
///   summary row.
///   \item prop_ref - Proportion of reference cells expressing the gene.
///   \item mean_ref - Mean normalised value in the reference, zeros included.
///   \item median_auroc - Median AUROC across the rivals.
///   \item min_auroc - Worst AUROC across the rivals.
///   \item mean_auroc - Mean AUROC across the rivals.
///   \item max_auroc - Best AUROC across the rivals.
///   \item worst_rival - Index (0-indexed) of the rival group achieving
///   `min_auroc`.
///   \item min_rank - Best rank the gene achieves against any single rival when
///   the genes are ordered by descending AUROC.
///   \item simes_p - Simes-combined p-value across the rivals.
///   \item simes_fdr - False discovery rate over `simes_p`.
///   \item max_p - Largest p-value across the rivals.
///   \item max_p_fdr - False discovery rate over `max_p`.
///   \item genes_to_keep - Boolean indicating which genes were tested.
/// }
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_calculate_dge_one_vs_many(
    f_path: String,
    cell_groups: List,
    references: &[i32],
    min_prop: f64,
    alternative: String,
    tie_correct: bool,
    verbose: usize,
) -> extendr_api::Result<List> {
    let groups = r_cell_groups_to_rust(&cell_groups)?;
    let references = references.r_int_convert();
    let reader = ParallelSparseReader::new(&f_path).to_extendr()?;

    let arms: Vec<DgeAurocMultiRes> = calculate_dge_one_vs_many_auroc(
        &reader,
        &groups,
        &references,
        min_prop as f32,
        &alternative,
        tie_correct,
        verbose,
    )
    .to_extendr()?;

    Ok(one_vs_many_to_r_list(groups.len(), &references, &arms))
}

/// Flatten one-vs-many marker results into an R list
///
/// ### Params
///
/// * `n_groups` - Number of cell groups
/// * `references` - 0-based positions of the reference groups
/// * `arms` - One result per reference, in reference order
///
/// ### Returns
///
/// The list described in [rs_calculate_dge_one_vs_many].
fn one_vs_many_to_r_list(n_groups: usize, references: &[usize], arms: &[DgeAurocMultiRes]) -> List {
    let genes_to_keep = arms
        .first()
        .map(|a| a.genes_to_keep.clone())
        .unwrap_or_default();
    let n_kept = arms.first().map_or(0, |a| a.prop_ref.len());

    let mut reference: Vec<i32> = Vec::new();
    let mut rival: Vec<i32> = Vec::new();
    let mut summary_reference: Vec<i32> = Vec::new();
    let mut worst_rival: Vec<i32> = Vec::new();
    for (&r, arm) in references.iter().zip(arms) {
        let rivals: Vec<usize> = (0..n_groups).filter(|&k| k != r).collect();
        for &k in &rivals {
            reference.extend(std::iter::repeat_n(r as i32, n_kept));
            rival.extend(std::iter::repeat_n(k as i32, n_kept));
        }
        summary_reference.extend(std::iter::repeat_n(r as i32, n_kept));
        worst_rival.extend(arm.worst_comparison.iter().map(|&c| rivals[c] as i32));
    }

    let per_comp_f32 = |f: fn(&DgeAurocMultiRes) -> &Vec<Vec<f32>>| -> Vec<f64> {
        arms.iter()
            .flat_map(|a| f(a).iter().flatten().map(|&x| x as f64))
            .collect()
    };
    let per_comp_f64 = |f: fn(&DgeAurocMultiRes) -> &Vec<Vec<f64>>| -> Vec<f64> {
        arms.iter()
            .flat_map(|a| f(a).iter().flatten().copied())
            .collect()
    };
    let summary_f32 = |f: fn(&DgeAurocMultiRes) -> &Vec<f32>| -> Vec<f64> {
        arms.iter()
            .flat_map(|a| f(a).iter().map(|&x| x as f64))
            .collect()
    };
    let summary_f64 = |f: fn(&DgeAurocMultiRes) -> &Vec<f64>| -> Vec<f64> {
        arms.iter().flat_map(|a| f(a).iter().copied()).collect()
    };
    let min_rank: Vec<i32> = arms
        .iter()
        .flat_map(|a| a.min_rank.iter().map(|&x| x as i32))
        .collect();

    list!(
        reference = reference,
        rival = rival,
        auroc = per_comp_f32(|a| &a.auroc),
        lfc = per_comp_f32(|a| &a.lfc),
        prop_other = per_comp_f32(|a| &a.prop_other),
        mean_other = per_comp_f64(|a| &a.mean_other),
        z_scores = per_comp_f64(|a| &a.z_scores),
        p_values = per_comp_f64(|a| &a.p_vals),
        fdr = per_comp_f64(|a| &a.fdr),
        summary_reference = summary_reference,
        prop_ref = summary_f32(|a| &a.prop_ref),
        mean_ref = summary_f64(|a| &a.mean_ref),
        median_auroc = summary_f32(|a| &a.median_auroc),
        min_auroc = summary_f32(|a| &a.min_auroc),
        mean_auroc = summary_f32(|a| &a.mean_auroc),
        max_auroc = summary_f32(|a| &a.max_auroc),
        worst_rival = worst_rival,
        min_rank = min_rank,
        simes_p = summary_f64(|a| &a.simes_p),
        simes_fdr = summary_f64(|a| &a.simes_fdr),
        max_p = summary_f64(|a| &a.max_p),
        max_p_fdr = summary_f64(|a| &a.max_p_fdr),
        genes_to_keep = genes_to_keep
    )
}

/// Flatten per-group logistic regression results into an R list
///
/// ### Params
///
/// * `arms` - One result per group, in group order
///
/// ### Returns
///
/// The list described in [rs_calculate_dge_one_vs_rest_lr].
fn lr_arms_to_r_list(arms: &[DgeLrRes]) -> List {
    let mut group: Vec<i32> = Vec::new();
    let mut gene_idx: Vec<i32> = Vec::new();
    for (g, arm) in arms.iter().enumerate() {
        for (gene, _) in arm.genes_to_keep.iter().enumerate().filter(|(_, &k)| k) {
            group.push(g as i32);
            gene_idx.push(gene as i32);
        }
    }
    let concat_f32 = |f: fn(&DgeLrRes) -> &Vec<f32>| -> Vec<f64> {
        arms.iter()
            .flat_map(|a| f(a).iter().map(|&x| x as f64))
            .collect()
    };
    let concat_f64 = |f: fn(&DgeLrRes) -> &Vec<f64>| -> Vec<f64> {
        arms.iter().flat_map(|a| f(a).iter().copied()).collect()
    };
    list!(
        group = group,
        gene_idx = gene_idx,
        lfc = concat_f32(|a| &a.lfc),
        prop1 = concat_f32(|a| &a.prop1),
        prop2 = concat_f32(|a| &a.prop2),
        mean1 = concat_f64(|a| &a.mean1),
        mean2 = concat_f64(|a| &a.mean2),
        z_scores = concat_f64(|a| &a.z_scores),
        p_values = concat_f64(|a| &a.p_vals),
        fdr = concat_f64(|a| &a.fdr)
    )
}

/// Every cell's library size, the latent covariate of the logistic
/// regression tests
///
/// ### Params
///
/// * `f_path_cell` - The cell-based binary
///
/// ### Returns
///
/// The library sizes as `f64`.
fn store_library_sizes(f_path_cell: &str) -> extendr_api::Result<Vec<f64>> {
    let reader = ParallelSparseReader::new(f_path_cell).to_extendr()?;
    let cells: Vec<usize> = (0..reader.dims().total_cells).collect();
    let lib = reader.read_cell_library_sizes(&cells).to_extendr()?;
    Ok(lib.into_iter().map(|l| l as f64).collect())
}

/// Calculate DGEs between cells with a logistic regression test
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Seurat's `LRDETest()` with the library size as the latent variable: a
/// logistic regression of group membership on the gene and the library size,
/// against one on the library size alone, compared by a likelihood ratio
/// test. The default marker test for ATAC data.
///
/// @param f_path_cell String. Path to the `counts_cells.bin` file, for the
/// library sizes.
/// @param f_path_gene String. Path to the `counts_genes.bin` file.
/// @param cell_indices_1 Integer. Index positions (0-indexed) of the cells
/// of group 1.
/// @param cell_indices_2 Integer. Index positions (0-indexed) of the cells
/// of group 2.
/// @param min_prop Numeric. Minimum proportion of expression in at least one
/// of the two groups to be tested.
/// @param alternative String. One of `c("twosided", "greater", "less")`. Null
/// hypothesis.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with the following elements
/// \itemize{
///   \item lfc - Log fold changes between the two groups.
///   \item prop1 - Proportion of cells expressing the gene in group 1.
///   \item prop2 - Proportion of cells expressing the gene in group 2.
///   \item mean1 - Mean normalised value in group 1, zeros included.
///   \item mean2 - Mean normalised value in group 2, zeros included.
///   \item z_scores - Signed root of the likelihood ratio statistic.
///   \item p_values - P-values of the likelihood ratio test.
///   \item fdr - False discovery rate after BH adjustment
///   \item genes_to_keep - Boolean indicating which genes were tested.
/// }
///
/// @export
///
/// @references Ntranos, et al., Nat Methods, 2019
///
/// @keywords internal
#[extendr]
fn rs_calculate_dge_lr(
    f_path_cell: String,
    f_path_gene: String,
    cell_indices_1: &[i32],
    cell_indices_2: &[i32],
    min_prop: f64,
    alternative: String,
    verbose: usize,
) -> extendr_api::Result<List> {
    let c1 = cell_indices_1.r_int_convert();
    let c2 = cell_indices_2.r_int_convert();
    let latent = store_library_sizes(&f_path_cell)?;
    let reader = ParallelSparseReader::new(&f_path_gene).to_extendr()?;
    let res = calculate_dge_grps_lr(
        &reader,
        &c1,
        &c2,
        &latent,
        min_prop as f32,
        &alternative,
        verbose,
    )
    .to_extendr()?;
    Ok(list!(
        lfc = res.lfc.iter().map(|&x| x as f64).collect::<Vec<f64>>(),
        prop1 = res.prop1.iter().map(|&x| x as f64).collect::<Vec<f64>>(),
        prop2 = res.prop2.iter().map(|&x| x as f64).collect::<Vec<f64>>(),
        mean1 = res.mean1,
        mean2 = res.mean2,
        z_scores = res.z_scores,
        p_values = res.p_vals,
        fdr = res.fdr,
        genes_to_keep = res.genes_to_keep
    ))
}

/// Calculate one-vs-rest logistic regression DGEs for every cell group
///
/// @description
/// `r lifecycle::badge("experimental")`
/// The logistic regression twin of [rs_calculate_dge_one_vs_rest()].
///
/// @param f_path_cell String. Path to the `counts_cells.bin` file, for the
/// library sizes.
/// @param f_path_gene String. Path to the `counts_genes.bin` file.
/// @param cell_groups List. List of integer vectors, each containing the index
/// positions (0-indexed) of the cells of one group.
/// @param min_prop Numeric. Minimum proportion of expression in the group or in
/// the rest to be tested.
/// @param alternative String. One of `c("twosided", "greater", "less")`. Null
/// hypothesis.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with `group`, `gene_idx` (both 0-indexed), `lfc`,
/// `prop1`, `prop2`, `mean1`, `mean2`, `z_scores`, `p_values` and `fdr`, one
/// entry per tested gene and group, flattened group-major.
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_calculate_dge_one_vs_rest_lr(
    f_path_cell: String,
    f_path_gene: String,
    cell_groups: List,
    min_prop: f64,
    alternative: String,
    verbose: usize,
) -> extendr_api::Result<List> {
    let groups = r_cell_groups_to_rust(&cell_groups)?;
    let latent = store_library_sizes(&f_path_cell)?;
    let reader = ParallelSparseReader::new(&f_path_gene).to_extendr()?;
    let arms = calculate_dge_one_vs_rest_lr(
        &reader,
        &groups,
        &latent,
        min_prop as f32,
        &alternative,
        verbose,
    )
    .to_extendr()?;
    Ok(lr_arms_to_r_list(&arms))
}

/// Calculate one-vs-many specific markers with logistic regression p-values
///
/// @description
/// `r lifecycle::badge("experimental")`
/// The logistic regression twin of [rs_calculate_dge_one_vs_many()]: AUROC
/// summaries as there, p-values from the likelihood ratio test.
///
/// @param f_path_cell String. Path to the `counts_cells.bin` file, for the
/// library sizes.
/// @param f_path_gene String. Path to the `counts_genes.bin` file.
/// @param cell_groups List. List of integer vectors, each containing the index
/// positions (0-indexed) of the cells of one group.
/// @param references Integer. Index positions (0-indexed) into `cell_groups` of
/// the reference groups to report.
/// @param min_prop Numeric. Minimum proportion of expression in at least one
/// of the groups to be tested.
/// @param alternative String. One of `c("twosided", "greater", "less")`. Null
/// hypothesis.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns The list described in [rs_calculate_dge_one_vs_many()].
///
/// @export
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_calculate_dge_one_vs_many_lr(
    f_path_cell: String,
    f_path_gene: String,
    cell_groups: List,
    references: &[i32],
    min_prop: f64,
    alternative: String,
    verbose: usize,
) -> extendr_api::Result<List> {
    let groups = r_cell_groups_to_rust(&cell_groups)?;
    let references = references.r_int_convert();
    let latent = store_library_sizes(&f_path_cell)?;
    let reader = ParallelSparseReader::new(&f_path_gene).to_extendr()?;
    let arms = calculate_dge_one_vs_many_lr(
        &reader,
        &groups,
        &references,
        &latent,
        min_prop as f32,
        &alternative,
        verbose,
    )
    .to_extendr()?;
    Ok(one_vs_many_to_r_list(groups.len(), &references, &arms))
}

////////////////////////
// Pathway activities //
////////////////////////

/// Calculate module activity scores in Rust
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Calculates module activity scores following Seurat's `AddModuleScore`.
/// For each module (gene set), computes the average expression of genes in the
/// set minus the average expression of randomly selected control genes from the
/// same expression bins. Genes are binned based on their average expression
/// across cells to ensure controls are expression-matched.
///
/// @param f_path_cells String. Path to the cell-based binary file.
/// @param f_path_genes String. Path to the gene-based binary file.
/// @param gs_list List. List of integer vectors, where each vector contains
/// gene indices (0-based) for a module/gene set.
/// @param cells_to_keep Integer. Vector of indices (0-indexed) of the cells to
/// keep.
/// @param nbin Integer. Number of bins for gene stratification.
/// @param ctrl Integer. Number of control genes to sample per gene in each
/// module.
/// @param seed Integer. Random seed for reproducible control gene sampling.
/// @param streaming Logical. If `TRUE`, cells and genes are read in chunks to
/// reduce memory usage.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns Matrix of module scores (cells x modules). Each row corresponds to
/// a cell from `cells_to_keep`, each column to a module from `gs_list`.
///
/// @references
/// Tirosh et al, Science (2016)
///
/// @export
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_module_scoring(
    f_path_cells: String,
    f_path_genes: String,
    gs_list: List,
    cells_to_keep: Vec<i32>,
    nbin: usize,
    ctrl: usize,
    seed: usize,
    streaming: bool,
    verbose: usize,
) -> Result<RMatrix<f64>> {
    let cells_to_keep = cells_to_keep.r_int_convert();

    let mut gs_indices: Vec<Vec<usize>> = Vec::with_capacity(gs_list.len());
    for i in 0..gs_list.len() {
        let r_obj = gs_list.elt(i).unwrap();
        let int = r_obj
            .as_integer_vector()
            .unwrap()
            .iter()
            .map(|x| *x as usize)
            .collect::<Vec<usize>>();
        gs_indices.push(int);
    }

    let gene_reader = ParallelSparseReader::new(&f_path_genes).to_extendr()?;
    let cell_reader = ParallelSparseReader::new(&f_path_cells).to_extendr()?;

    let module_scores = calculate_module_scores_main(
        &gene_reader,
        &cell_reader,
        &gs_indices,
        &cells_to_keep,
        nbin,
        ctrl,
        streaming,
        seed,
        verbose,
    )
    .to_extendr()?;

    let nrows = module_scores[0].len(); // cells
    let ncols = module_scores.len(); // gene sets

    Ok(RMatrix::new_matrix(nrows, ncols, |r, c| {
        module_scores[c][r] as f64
    }))
}

/// Calculate AUCell in Rust
///
/// @description
/// `r lifecycle::badge("experimental")`
/// The function will take in a list of gene set indices (0-indexed!) and
/// calculate an AUCell type statistic. Three options here: the recovery-curve
/// AUC of Aibar, et al. (the actual AUCell statistic), an AUC derived from the
/// Mann-Whitney statistic, or average precision. Data can be streamed in
/// chunks of 50k cells or loaded in one go.
///
/// @param f_path String. Path to the `counts_cells.bin` file.
/// @param gs_list List. List with the gene set indices (0-indexed!) of the
/// genes of interest.
/// @param cells_to_keep Integer. Vector of indices (0-indexed) of the cells to
/// keep.
/// @param aucell_params List. The AUCell parameters, see
/// [bixverse::params_sc_aucell()].
/// @param streaming Boolean. Shall the data be streamed.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A matrix of cells x gene sets with the values representing the
/// AUC.
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_aucell(
    f_path: String,
    gs_list: List,
    cells_to_keep: Vec<i32>,
    aucell_params: List,
    streaming: bool,
    verbose: usize,
) -> Result<RArray<f64, 2>> {
    let cells_to_keep = cells_to_keep.r_int_convert();
    let aucell_params = AucellParams::from_r_list(aucell_params)?;

    let mut gs_indices: Vec<Vec<usize>> = Vec::with_capacity(gs_list.len());
    for i in 0..gs_list.len() {
        let r_obj = gs_list.elt(i).unwrap();
        let int = r_obj
            .as_integer_vector()
            .unwrap()
            .iter()
            .map(|x| *x as usize)
            .collect::<Vec<usize>>();
        gs_indices.push(int);
    }

    let reader = ParallelSparseReader::new(&f_path).to_extendr()?;

    let res = if streaming {
        calculate_aucell_streaming(
            &reader,
            &gs_indices,
            &cells_to_keep,
            Some(aucell_params),
            verbose,
        )
        .to_extendr()?
    } else {
        calculate_aucell(
            &reader,
            &gs_indices,
            &cells_to_keep,
            Some(aucell_params),
            verbose,
        )
        .to_extendr()?
    };

    let auc_mat = Mat::from_fn(res[0].len(), res.len(), |i, j| res[j][i] as f64);
    Ok(faer_to_r_matrix(auc_mat.as_ref()))
}

/// Calculate AUCell delta scores of signed signatures in Rust
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Scores both halves of a signature as in [bixverse::rs_aucell()] and
/// combines them as `max(0, pos - w_neg * neg)`.
///
/// @param f_path String. Path to the `counts_cells.bin` file.
/// @param gs_list List of lists with `pos` and `neg`, the gene indices
/// (0-indexed!) of the two halves.
/// @param cells_to_keep Integer. Vector of indices (0-indexed) of the cells to
/// keep.
/// @param aucell_params List. The AUCell parameters, see
/// [bixverse::params_sc_aucell()].
/// @param streaming Boolean. Shall the data be streamed.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A matrix of cells x signatures.
///
/// @references Aibar, et al., Nat Methods, 2017
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_aucell_signed(
    f_path: &str,
    gs_list: List,
    cells_to_keep: Vec<i32>,
    aucell_params: List,
    streaming: bool,
    verbose: usize,
) -> Result<RMatrix<f64>> {
    let params = AucellParams::from_r_list(aucell_params)?;
    let reader = ParallelSparseReader::new(f_path).to_extendr()?;
    let res = calculate_aucell_signed(
        &reader,
        &r_list_to_sig_genes(gs_list)?,
        &cells_to_keep.r_int_convert(),
        Some(params),
        streaming,
        verbose,
    )
    .to_extendr()?;
    Ok(scores_to_r_matrix(&res))
}

///////////
// UCell //
///////////

/// Calculate UCell scores in Rust
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Mann-Whitney U over the within-cell ranks of the raw counts, capped at
/// `max_rank` and normalised to `[0, 1]`.
///
/// @param f_path String. Path to the `counts_cells.bin` file.
/// @param gs_list List of lists with `pos` and `neg` (gene indices,
/// 0-indexed!), `n_missing_pos` and `n_missing_neg` (integer, genes of the
/// signature that are not in the data).
/// @param cells_to_keep Integer. Vector of indices (0-indexed) of the cells to
/// keep.
/// @param ucell_params List. The UCell parameters, see
/// [bixverse::params_sc_ucell()].
/// @param streaming Boolean. Shall the data be streamed.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A matrix of cells x signatures.
///
/// @references Andreatta and Carmona, Comput Struct Biotechnol J, 2021
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_ucell(
    f_path: &str,
    gs_list: List,
    cells_to_keep: Vec<i32>,
    ucell_params: List,
    streaming: bool,
    verbose: usize,
) -> Result<RMatrix<f64>> {
    let params = UcellParams::from_r_list(ucell_params)?;
    let reader = ParallelSparseReader::new(f_path).to_extendr()?;
    let res = calculate_ucell(
        &reader,
        &ucell_signatures(gs_list)?,
        &cells_to_keep.r_int_convert(),
        Some(params),
        streaming,
        verbose,
    )
    .to_extendr()?;
    Ok(scores_to_r_matrix(&res))
}

/// Smooth per-cell scores over a kNN graph
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Weighted mean of each cell and its first `k` neighbours, the r-th neighbour
/// weighted `(1 - decay)^r` and the cell itself `1`.
///
/// @param scores Numeric matrix of cells x scores.
/// @param knn_mat Integer matrix of cells x neighbours (0-indexed!), nearest
/// first, without the cell itself.
/// @param k Integer. Neighbours to use, at most `ncol(knn_mat)`.
/// @param decay Numeric. Weight decay per neighbour rank, in `[0, 1]`.
/// @param up_only Boolean. Keep the larger of the original and the smoothed
/// score.
///
/// @returns A matrix with the shape of `scores`.
///
/// @references Andreatta and Carmona, Bioinformatics, 2026
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_smooth_scores_knn(
    scores: RMatrix<f64>,
    knn_mat: RMatrix<i32>,
    k: usize,
    decay: f64,
    up_only: bool,
) -> Result<RMatrix<f64>> {
    let (n_cells, n_cols) = (scores.nrows(), scores.ncols());
    let (n_knn, k_knn) = (knn_mat.nrows(), knn_mat.ncols());
    let knn_data = knn_mat.data();
    let knn: Vec<u32> = (0..n_knn)
        .flat_map(|i| (0..k_knn).map(move |j| knn_data[j * n_knn + i] as u32))
        .collect();
    let res = smooth_scores_knn(
        &mat_to_flat_row_major(r_matrix_to_faer(&scores)),
        n_cols,
        &knn,
        k_knn,
        k,
        decay,
        up_only,
    )
    .to_extendr()?;
    Ok(RMatrix::new_matrix(n_cells, n_cols, |r, c| {
        res[r * n_cols + c]
    }))
}

/// Derive the on/off threshold per regulon in Rust
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Fits a two-component Gaussian mixture per regulon and compares it against a
/// single Gaussian by BIC. If the mixture wins, the threshold is the kernel
/// density minimum between the two component means, otherwise it falls back to
/// `mean + 2 * sd`. This follows pySCENIC rather than AUCell.
///
/// @param auc_matrix Numeric matrix of cells x regulons, as returned by
/// [bixverse::rs_aucell()].
/// @param binarise_params List. The binarisation parameters, see
/// [bixverse::params_scenic_binarise()].
///
/// @returns A list with `thresholds` (one per regulon) and `bimodal` (whether
/// the mixture won the BIC comparison).
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_regulon_thresholds(auc_matrix: RMatrix<f64>, binarise_params: List) -> Result<List> {
    let params = BinariseParams::from_r_list(binarise_params)?;

    let n_cells = auc_matrix.nrows();
    let n_regulons = auc_matrix.ncols();
    let data = auc_matrix.data();

    // R hands over a column-major cells x regulons matrix, the crate wants one
    // row of cell scores per regulon
    let rows: Vec<Vec<f32>> = (0..n_regulons)
        .map(|j| {
            data[j * n_cells..(j + 1) * n_cells]
                .iter()
                .map(|&v| v as f32)
                .collect()
        })
        .collect();

    let res = derive_regulon_thresholds(&rows, Some(params)).to_extendr()?;

    Ok(list!(thresholds = res.thresholds, bimodal = res.bimodal))
}

/// Calculate VISION pathway scores in Rust
///
/// @description
/// `r lifecycle::badge("experimental")`
/// The function will take in a list of gene sets that contains lists of `"pos"`
/// and `"neg"` gene indices (0-indexed). You don't have to provide the `"neg"`,
/// but it can be useful to classify the delta of two stats (EMT, Th1; Th2) etc.
///
/// @param f_path String. Path to the `counts_cells.bin` file.
/// @param gs_list Nested list. Each sublist contains the (0-indexed!) `pos`
/// and `neg` gene indices of that specific gene set.
/// @param cells_to_keep Integer. Vector of indices (0-indexed) of the cells to
/// keep.
/// @param streaming Boolean. Shall the data be streamed.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A matrix of cells x vision scores per gene set.
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_vision(
    f_path: String,
    gs_list: List,
    cells_to_keep: Vec<i32>,
    streaming: bool,
    verbose: usize,
) -> Result<RArray<f64, 2>> {
    let cells_to_keep = cells_to_keep.r_int_convert();
    let gene_signatures = r_list_to_sig_genes(gs_list)?;

    let reader = ParallelSparseReader::new(&f_path).to_extendr()?;

    let res = if streaming {
        calculate_vision_streaming(&reader, &gene_signatures, &cells_to_keep, verbose)
            .to_extendr()?
    } else {
        calculate_vision(&reader, &gene_signatures, &cells_to_keep, verbose).to_extendr()?
    };

    let vision_mat = Mat::from_fn(res.len(), res[0].len(), |i, j| res[i][j] as f64);

    Ok(faer_to_r_matrix(vision_mat.as_ref()))
}

/// ULM / MLM activity scores per cell (decoupler-style)
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Fits a univariate (ULM) or multivariate (MLM) linear model per cell of the
/// feature weights of each set against the normalised counts over all genes of
/// the store. Cells are read and scored in chunks, so there is no streaming
/// switch.
///
/// @param f_path String. Path to the `counts_cells.bin` file.
/// @param gs_list List. One element per set, each a list with `idx` (integer,
/// 0-indexed gene positions) and optionally `weight` (numeric, aligned with
/// `idx`; absent means weight 1).
/// @param cells_to_keep Integer. Vector of indices (0-indexed) of the cells to
/// score.
/// @param lm_params List. With `method` (`"ulm"` or `"mlm"`), `stat` (`"t"` or
/// `"coef"`) and `p_values` (boolean).
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with the following elements
/// \itemize{
///   \item es - Numerical matrix of cells x sets with the scores.
///   \item p_values - Numerical matrix of cells x sets with the two-sided
///   p-values, or `NULL` if not requested.
/// }
///
/// @export
///
/// @keywords internal
///
/// @references Badia-i-Mompel, et al., Bioinform. Adv., 2022.
#[extendr]
fn rs_lm_activity_sc(
    f_path: String,
    gs_list: List,
    cells_to_keep: Vec<i32>,
    lm_params: List,
    verbose: usize,
) -> Result<List> {
    let cells_to_keep = cells_to_keep.r_int_convert();
    let reader = ParallelSparseReader::new(&f_path).to_extendr()?;
    let net = r_list_to_feature_set_weights(gs_list, reader.dims().total_genes)?;
    let params = LmActivityParams::from_r_list(lm_params)?;

    let res =
        calculate_lm_activity(&reader, &net, &cells_to_keep, Some(params), verbose).to_extendr()?;

    let to_r = |m: &Mat<f32>| {
        let m = Mat::from_fn(m.nrows(), m.ncols(), |i, j| m[(i, j)] as f64);
        faer_to_r_matrix(m.as_ref())
    };
    let p_values = match res.p_values {
        Some(p) => to_r(&p).into_robj(),
        None => NULL.into_robj(),
    };

    Ok(list!(es = to_r(&res.es), p_values = p_values))
}

/// Calculate VISION pathway scores in Rust with auto-correlation
///
/// @description
/// `r lifecycle::badge("experimental")`
/// The function will take in a list of gene sets that contains lists of `"pos"`
/// and `"neg"` gene indices (0-indexed). You don't have to provide the `"neg"`,
/// but it can be useful to classify the delta of two stats (EMT, Th1; Th2) etc.
/// Additionally, it will take a random gene list and calculate an
/// auto-correlation score based on Geary's C to identify pathways that show
/// significant patterns on the kNN graph generated on the provided embedding.
///
/// @param f_path String. Path to the `counts_cells.bin` file.
/// @param embd Numerical matrix. The embedding matrix to use to generate the
/// kNN graph. Rows must align with `cells_to_keep`.
/// @param knn_data Optional list. This contains pre-computed kNN data
/// (`indices` (0-indexed), `dist`, `dist_metric` and `k`). The user has to
/// ensure consistency! If provided, this will be used rather than a graph
/// built from the parameter list.
/// @param gs_list Nested list. Each sublist contains the (0-indexed!) `pos`
/// and `neg` gene indices of that specific gene set.
/// @param random_gs_list Double-nested list. The outer list represents the
/// gene set clusters and the inner list the permuted gene sets (same structure
/// as `gs_list`) of that cluster.
/// @param vision_params List. Contains various parameters to use in terms
/// of the kNN generation.
/// @param cells_to_keep Integer. Vector of indices (0-indexed) of the cells to
/// keep.
/// @param cluster_membership Integer. Vector that indicates to which of the
/// permuted gene set clusters (1-indexed) the given gene set belongs.
/// @param streaming Boolean. Shall the data be streamed.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
/// @param seed Integer. Random seed for reproducibility.
///
/// @returns A list with the following items:
/// \itemize{
///   \item autocor_res - List with `auto_cor` (1 - Geary's C), `p_val`
///   (empirical, against the permuted gene sets of the same cluster) and
///   `fdr`.
///   \item vision_mat - A matrix of cells x vision scores per gene set.
/// }
///
/// @export
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_vision_with_autocorrelation(
    f_path: String,
    embd: RMatrix<f64>,
    knn_data: Nullable<List>,
    gs_list: List,
    random_gs_list: List,
    vision_params: List,
    cells_to_keep: Vec<i32>,
    cluster_membership: Vec<i32>,
    streaming: bool,
    verbose: usize,
    seed: usize,
) -> extendr_api::Result<List> {
    if embd.nrows() != cells_to_keep.len() {
        return Err(Error::Other(format!(
            "The embedding has {} rows but {} cells were selected",
            embd.nrows(),
            cells_to_keep.len()
        )));
    }

    let verbosity = parse_verbosity_level(verbose);
    let cells_to_keep = cells_to_keep.r_int_convert();
    let signatures = r_list_to_sig_genes(gs_list)?;
    let random_by_cluster = random_sig_genes(random_gs_list)?;
    let knn_params = KnnParams::from_r_list(vision_params)?;
    let embd = r_matrix_to_faer_fp32(&embd);

    let knn = knn_or_generate(
        optional_knn(knn_data)?,
        embd.as_ref(),
        &knn_params,
        seed,
        verbosity.normal_verbosity(),
    )
    .to_extendr()?;

    let reader = ParallelSparseReader::new(&f_path).to_extendr()?;
    let score = |sigs: &[SignatureGenes]| {
        if streaming {
            calculate_vision_streaming(&reader, sigs, &cells_to_keep, verbose)
        } else {
            calculate_vision(&reader, sigs, &cells_to_keep, verbose)
        }
    };

    let res = vision_with_autocorrelation(
        score,
        &signatures,
        &random_by_cluster,
        &cluster_membership.r_int_convert_shift(),
        knn,
        verbose,
    )
    .to_extendr()?;

    Ok(vision_autocor_to_r_list(res))
}

///////////////////////
// Gene module stuff //
///////////////////////

/// Calculate gene spatial auto-correlations
///
/// @description
/// `r lifecycle::badge("experimental")`
/// This function implements the HotSpot auto-correlation functionality and
/// will return to what extent a given gene shows auto-correlation in the
/// generated kNN-graph from the embeddings. For details see DeTomaso, et al.
///
/// @param f_path_genes Path to the `counts_genes.bin` file.
/// @param f_path_cells Path to the `counts_cells.bin` file.
/// @param embd Numerical matrix. The embedding matrix from which to generate
/// the kNN graph.
/// @param knn_data Optional list. This contains pre-computed kNN data
/// (`indices` (0-indexed), `dist`, `dist_metric` and `k`). The user has to
/// ensure consistency! If provided, this will be used rather than a graph
/// built from the parameter list.
/// @param hotspot_params List. The HotSpot parameter list.
/// @param cells_to_keep Integer vector. 0-index vector indicating which cells
/// to include in the analysis. Ensure that this is of same order/length
/// as the embedding matrix.
/// @param genes_to_use Integer vector. 0-index vector indicating which genes
/// to include.
/// @param streaming Boolean. Shall the data be streamed in chunks. Useful
/// for large data sets.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
/// @param seed Integer. Random seed for reproducibility.
///
/// @returns A list with the following elements.
/// \itemize{
///   \item gene_idx - 0-based integer indicating the gene index.
///   \item gearys_c - Geary's C statistic of the gene.
///   \item z_score - Z-score of the auto-correlation.
///   \item pval - P-value derived from the Z-score.
///   \item fdr - False discovery rate based on the p-value.
/// }
///
/// @export
///
/// @references DeTomaso, et al., Cell Systems, 2021
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_hotspot_autocor(
    f_path_genes: String,
    f_path_cells: String,
    embd: RMatrix<f64>,
    knn_data: Nullable<List>,
    hotspot_params: List,
    cells_to_keep: Vec<i32>,
    genes_to_use: Vec<i32>,
    streaming: bool,
    verbose: usize,
    seed: usize,
) -> extendr_api::Result<List> {
    if embd.nrows() != cells_to_keep.len() {
        return Err(Error::Other(format!(
            "The embedding has {} rows but {} cells were selected",
            embd.nrows(),
            cells_to_keep.len()
        )));
    }

    let verbosity = parse_verbosity_level(verbose);

    let hotspot_params = HotSpotParams::from_r_list(hotspot_params)?;

    let embd = r_matrix_to_faer_fp32(&embd);
    let cells_to_keep = cells_to_keep.r_int_convert();
    let genes_to_use = genes_to_use.r_int_convert();

    let (knn_indices, knn_dist) = knn_or_generate(
        optional_knn(knn_data)?,
        embd.as_ref(),
        &hotspot_params.knn_params,
        seed,
        verbosity.normal_verbosity(),
    )
    .to_extendr()?;

    let gene_reader = ParallelSparseReader::new(&f_path_genes).to_extendr()?;
    let cell_reader = ParallelSparseReader::new(&f_path_cells).to_extendr()?;

    let mut hotspot = Hotspot::new(
        &gene_reader,
        &cell_reader,
        &cells_to_keep,
        &knn_indices,
        &knn_dist,
        Some(hotspot_params.graph_params),
    )
    .to_extendr()?;

    let res: HotSpotGeneRes = if streaming {
        hotspot
            .compute_all_genes_streaming(
                &genes_to_use,
                &hotspot_params.model,
                hotspot_params.normalise,
                verbose,
            )
            .to_extendr()?
    } else {
        hotspot
            .compute_all_genes(
                &genes_to_use,
                &hotspot_params.model,
                hotspot_params.normalise,
                verbose,
            )
            .to_extendr()?
    };

    Ok(list!(
        gene_idx = res.gene_idx,
        gearys_c = res.c,
        z_score = res.z,
        pval = res.pval,
        fdr = res.fdr
    ))
}

/// Calculate gene to gene spatial correlations
///
/// @description
/// `r lifecycle::badge("experimental")`
/// This function implements the HotSpot gene <> gene local correlation
/// functionality from HotSpot, see DeTomaso, et al.
///
/// @param f_path_genes Path to the `counts_genes.bin` file.
/// @param f_path_cells Path to the `counts_cells.bin` file.
/// @param embd Numerical matrix. The embedding matrix from which to generate
/// the kNN graph.
/// @param knn_data Optional list. This contains pre-computed kNN data
/// (`indices` (0-indexed), `dist`, `dist_metric` and `k`). The user has to
/// ensure consistency! If provided, this will be used rather than a graph
/// built from the parameter list.
/// @param hotspot_params List. The HotSpot parameter list.
/// @param cells_to_keep Integer vector. 0-index vector indicating which cells
/// to include in the analysis. Ensure that this is of same order/length
/// as the embedding matrix.
/// @param genes_to_use Integer vector. 0-index vector indicating which genes
/// to include.
/// @param working_mem_gb Numeric. Approximate working memory (GB) the streaming
/// pair path may use for resident gene panels. Ignored when `streaming` is
/// `FALSE`. Larger values mean fewer disk re-reads. Note this excludes the two
/// dense N_genes x N_genes output matrices, which scale with `genes_to_use`.
/// @param streaming Boolean. Shall the data be streamed in chunks. Useful
/// for large data sets.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
/// @param seed Integer. Random seed for reproducibility.
///
/// @returns A list with the following elements.
/// \itemize{
///   \item cor - Symmetric `genes_to_use x genes_to_use` matrix with the local
///   correlation coefficients.
///   \item z - Symmetric `genes_to_use x genes_to_use` matrix with the Z-scores
///   of the local correlations between two genes.
/// }
///
/// @export
///
/// @references DeTomaso, et al., Cell Systems, 2021
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_hotspot_gene_cor(
    f_path_genes: String,
    f_path_cells: String,
    embd: RMatrix<f64>,
    knn_data: Nullable<List>,
    hotspot_params: List,
    cells_to_keep: Vec<i32>,
    genes_to_use: Vec<i32>,
    working_mem_gb: f64,
    streaming: bool,
    verbose: usize,
    seed: usize,
) -> extendr_api::Result<List> {
    let embd = r_matrix_to_faer_fp32(&embd);
    let cells_to_keep = cells_to_keep.r_int_convert();
    let genes_to_use = genes_to_use.r_int_convert();

    let hotspot_params = HotSpotParams::from_r_list(hotspot_params)?;

    let verbosity = parse_verbosity_level(verbose);

    let (knn_indices, knn_dist) = knn_or_generate(
        optional_knn(knn_data)?,
        embd.as_ref(),
        &hotspot_params.knn_params,
        seed,
        verbosity.normal_verbosity(),
    )
    .to_extendr()?;

    let gene_reader = ParallelSparseReader::new(&f_path_genes).to_extendr()?;
    let cell_reader = ParallelSparseReader::new(&f_path_cells).to_extendr()?;

    let mut hotspot = Hotspot::new(
        &gene_reader,
        &cell_reader,
        &cells_to_keep,
        &knn_indices,
        &knn_dist,
        Some(hotspot_params.graph_params),
    )
    .to_extendr()?;

    let res: HotSpotPairRes = if streaming {
        const STREAM_BATCH_SIZE: usize = 1000;
        let n_cells = knn_indices.len();
        let panel_size = panel_size_from_mem(working_mem_gb, n_cells, genes_to_use.len());
        hotspot
            .compute_gene_cor_streaming(
                &genes_to_use,
                &hotspot_params.model,
                STREAM_BATCH_SIZE,
                panel_size,
                verbose,
            )
            .to_extendr()?
    } else {
        hotspot
            .compute_gene_cor(&genes_to_use, &hotspot_params.model, verbose)
            .to_extendr()?
    };

    Ok(list!(
        cor = faer_to_r_matrix(res.cor.as_ref()),
        z = faer_to_r_matrix(res.z_scores.as_ref())
    ))
}

/// Cluster the genes by Z-score together
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Builds an average-linkage dendrogram over the pair Z-scores and assigns
/// modules as HotSpot's `compute_modules` does.
///
/// @param z_matrix Numerical matrix. Symmetric gene x gene Z-scores with a
/// zero diagonal, as returned by [bixverse::rs_hotspot_gene_cor()]. Must be
/// finite.
/// @param fdr_threshold Float. BH level at which a pair Z-score counts as
/// significant.
/// @param min_size Integer. Minimum number of genes per module.
///
/// @returns Numeric vector with one module label per gene, 0-indexed and
/// numbered densely. `NaN` indicates that the gene did not pass the
/// thresholds and has not been assigned.
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_hotspot_cluster_genes(
    z_matrix: RMatrix<f64>,
    fdr_threshold: f64,
    min_size: usize,
) -> Vec<f64> {
    let z_matrix = r_matrix_to_faer(&z_matrix);

    hotspot_gene_clusters(z_matrix, fdr_threshold, min_size)
}

////////////
// NEBULA //
////////////

/// Fit the NEBULA negative binomial gamma mixed model over single cells
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Fits NEBULA to every requested gene, streaming the counts out of the
/// gene-major store in batches. NEBULA is gene-independent, so the batching
/// changes nothing about the answer. Cells do not have to arrive grouped by
/// subject: the Rust side sorts them and permutes the design and offsets to
/// match.
///
/// @param f_path_genes String. Path to the `counts_genes.bin` file.
/// @param f_path_cells String. Path to the `counts_cells.bin` file. Only read
/// when `offset` is `NULL`, to take the library sizes.
/// @param cells_to_keep Integer vector. 0-indexed(!) global positions of the
/// cells to analyse, in any order. Must not hold duplicates.
/// @param gene_indices Integer vector. 0-indexed(!) positions of the genes to
/// fit.
/// @param subject_ids Integer vector. 0-indexed(!) subject label per global
/// cell. One entry per cell in the store, not per cell in `cells_to_keep`.
/// @param design Numeric matrix. Predictors of cells x coefficients, rows
/// aligned to `cells_to_keep` and including an intercept.
/// @param offset Optional numeric vector. Strictly positive scaling factor per
/// selected cell, aligned to `cells_to_keep`. `NULL` uses the library sizes.
/// @param nebula_params Named list. The NEBULA parameters, see
/// [bixverse::params_nebula()], plus either `coef` (a 0-indexed(!) coefficient)
/// or `contrast` (one weight per coefficient).
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with the following elements
/// \itemize{
///   \item gene_idx - Integer. 0-indexed positions of the genes that survived
///   NEBULA's own expression filter.
///   \item coefficients - Numeric matrix of genes x coefficients. The fixed
///   effects on the design scale.
///   \item se - Numeric matrix of genes x coefficients. The standard errors.
///   \item subject_overdispersion - Numeric. NEBULA's `sigma^2`.
///   \item cell_overdispersion - Numeric. NEBULA's `phi^-1`.
///   \item cell_overdispersion_shrunk - Numeric or `NULL`. The cell-level
///   overdispersion after empirical Bayes shrinkage, when it was requested.
///   \item convergence - Integer. NEBULA's convergence code. At or below `-20`
///   is a likely failure.
///   \item sigma_at_bound - Boolean. Whether the subject-level variance
///   finished pinned on its lower bound, i.e. the mixed model collapsed to a
///   plain negative binomial.
///   \item log_fc - Numeric. Effect of the tested coefficient or contrast, on
///   the natural log scale.
///   \item effect_se - Numeric. Standard error of that effect.
///   \item z - Numeric. The Wald statistic.
///   \item p_values - Numeric. Two-sided p-values.
///   \item fdr - Numeric. Benjamini-Hochberg adjusted p-values.
/// }
///
/// @references He, et al., Commun Biol, 2021
///
/// @export
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_nebula_sc(
    f_path_genes: String,
    f_path_cells: String,
    cells_to_keep: Vec<i32>,
    gene_indices: Vec<i32>,
    subject_ids: Vec<i32>,
    design: RMatrix<f64>,
    offset: Nullable<Vec<f64>>,
    nebula_params: List,
    verbose: usize,
) -> Result<List> {
    let cells_to_keep: Vec<usize> = cells_to_keep.r_int_convert();
    let gene_indices: Vec<usize> = gene_indices.r_int_convert();
    let subject_ids: Vec<usize> = subject_ids.r_int_convert();

    let n_coef = design.ncols();
    // Column-major out of R, row-major into `run_nebula`.
    let design = mat_to_flat_row_major(r_matrix_to_faer(&design));

    let params = NebulaScParams::from_r_list(nebula_params)?;

    let gene_reader = ParallelSparseReader::new(&f_path_genes).to_extendr()?;
    let cell_reader = ParallelSparseReader::new(&f_path_cells).to_extendr()?;

    let offset = match offset {
        Nullable::NotNull(o) => Some(o),
        Nullable::Null => None,
    };

    let res = run_nebula(
        &gene_reader,
        &cell_reader,
        &cells_to_keep,
        &gene_indices,
        &subject_ids,
        &design,
        n_coef,
        offset.as_deref(),
        &params,
        verbose,
    )
    .to_extendr()?;

    Ok(nebula_res_to_r_list(res))
}

//////////
// GRNs //
//////////

/// Identifies genes to include into a SCENIC analysis
///
/// @description
/// `r lifecycle::badge("experimental")`
///
/// @param f_path_genes Path to the `counts_genes.bin` file.
/// @param cell_indices Integer vector. 0-indexed(!) positions of cells to
/// include in the analysis
/// @param scenic_params Named list. Contains all of the parameters needed for
/// SCENIC.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns The 0-indexed positions of the genes to include in the scenic
/// analysis.
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_scenic_gene_filter(
    f_path_genes: String,
    cell_indices: Vec<i32>,
    scenic_params: List,
    verbose: usize,
) -> Result<Vec<i32>> {
    let cell_indices = cell_indices.r_int_convert();

    let scenic_params = ScenicParams::from_r_list(scenic_params)?;

    let reader = ParallelSparseReader::new(&f_path_genes).to_extendr()?;

    let genes_to_use =
        scenic_gene_filter(&reader, &cell_indices, &scenic_params, verbose).to_extendr()?;

    Ok(genes_to_use.r_int_convert())
}

/// SCENIC: Generating gene-regulatory networks
///
/// @description
/// `r lifecycle::badge("experimental")`
///
/// @param f_path_genes Path to the `counts_genes.bin` file.
/// @param cell_indices Integer vector. 0-indexed(!) positions of cells to
/// include in the analysis
/// @param gene_indices Integer vector. 0-indexed(!) positions of the genes
/// to include.
/// @param tf_indices Integer vector. 0-indexed(!) positions of the TF
/// predictor variables to use in the generation of the regression learners.
/// @param scenic_params Named list. Contains all of the parameters needed for
/// SCENIC.
/// @param seed Integer. Controls reproducibility of the function.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A gene x TF importance matrix
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_scenic_grn(
    f_path_genes: String,
    cell_indices: Vec<i32>,
    gene_indices: Vec<i32>,
    tf_indices: Vec<i32>,
    scenic_params: List,
    seed: usize,
    verbose: usize,
) -> Result<RArray<f64, 2>> {
    let cell_indices = cell_indices.r_int_convert();
    let gene_indices = gene_indices.r_int_convert();
    let tf_indices = tf_indices.r_int_convert();

    let scenic_params = ScenicParams::from_r_list(scenic_params)?;

    let reader = ParallelSparseReader::new(&f_path_genes).to_extendr()?;

    let grn_matrix = run_scenic_grn(
        &reader,
        &cell_indices,
        &gene_indices,
        &tf_indices,
        &scenic_params,
        seed,
        verbose,
    )
    .to_extendr()?;

    Ok(faer_to_r_matrix(grn_matrix.as_ref()))
}

/// SCENIC: Generating gene-regulatory networks (streaming version)
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Loads the genes in as chunks to avoid high memory pressure.
///
/// @param f_path_genes Path to the `counts_genes.bin` file.
/// @param cell_indices Integer vector. 0-indexed(!) positions of cells to
/// include in the analysis
/// @param gene_indices Integer vector. 0-indexed(!) positions of the genes
/// to include.
/// @param tf_indices Integer vector. 0-indexed(!) positions of the TF
/// predictor variables to use in the generation of the regression learners.
/// @param scenic_params Named list. Contains all of the parameters needed for
/// SCENIC.
/// @param seed Integer. Controls reproducibility of the function.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A gene x TF importance matrix
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_scenic_grn_streaming(
    f_path_genes: String,
    cell_indices: Vec<i32>,
    gene_indices: Vec<i32>,
    tf_indices: Vec<i32>,
    scenic_params: List,
    seed: usize,
    verbose: usize,
) -> Result<RArray<f64, 2>> {
    let cell_indices = cell_indices.r_int_convert();
    let gene_indices = gene_indices.r_int_convert();
    let tf_indices = tf_indices.r_int_convert();

    let scenic_params = ScenicParams::from_r_list(scenic_params)?;

    let reader = ParallelSparseReader::new(&f_path_genes).to_extendr()?;

    let grn_matrix = run_scenic_grn_streaming(
        &reader,
        &cell_indices,
        &gene_indices,
        &tf_indices,
        &scenic_params,
        seed,
        verbose,
    )
    .to_extendr()?;

    Ok(faer_to_r_matrix(grn_matrix.as_ref()))
}

/// SCENIC: Select the Top TF <> Gene pairs
///
/// @description
/// `r lifecycle::badge("experimental")`
///
/// @param matrix Numeric matrix with genes (rows) x TFs (columns) importance
/// values. Must carry row and column names.
/// @param k Integer. Number of top genes / TFs to extract.
/// @param margin Integer. If set to 1, the top k TFs per gene are used. If set
/// to 2, the top k genes per TF are used. Both versions were used in the
/// original paper. Any other value errors.
/// @param min_value Optional float. Pairs with an importance below this are
/// never selected.
///
/// @returns A list with three vectors: `tf`, `gene`, `importance`.
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_top_k_targets(matrix: RMatrix<f64>, k: i32, margin: i32, min_value: Option<f64>) -> List {
    let nrow = matrix.nrows();
    let ncol = matrix.ncols();
    let data = matrix.data();

    let dimnames = matrix.get_attrib("dimnames").unwrap();
    let dimnames_list: List = dimnames.try_into().unwrap();
    let rownames: Strings = dimnames_list.elt(0).unwrap().try_into().unwrap();
    let colnames: Strings = dimnames_list.elt(1).unwrap().try_into().unwrap();

    let (outer_len, inner_len) = match margin {
        1 => (nrow, ncol),
        2 => (ncol, nrow),
        _ => panic!("margin must be 1 (rows) or 2 (cols)"),
    };
    let k = (k as usize).min(inner_len);

    let mut tfs: Vec<String> = Vec::new();
    let mut genes: Vec<String> = Vec::new();
    let mut importances: Vec<f64> = Vec::new();

    for i in 0..outer_len {
        let mut idx: Vec<usize> = (0..inner_len)
            .filter(|&j| {
                let v = match margin {
                    1 => data[j * nrow + i],
                    _ => data[i * nrow + j],
                };
                min_value.is_none_or(|min| v >= min)
            })
            .collect();

        let take = k.min(idx.len());
        if take == 0 {
            continue;
        }

        idx.select_nth_unstable_by(take - 1, |&a, &b| {
            let va = match margin {
                1 => data[a * nrow + i],
                _ => data[i * nrow + a],
            };
            let vb = match margin {
                1 => data[b * nrow + i],
                _ => data[i * nrow + b],
            };
            vb.partial_cmp(&va).unwrap_or(Ordering::Equal)
        });

        for &j in &idx[..take] {
            let (tf_name, gene_name, val) = match margin {
                1 => (
                    colnames[j].as_ref(),
                    rownames[i].as_ref(),
                    data[j * nrow + i],
                ),
                _ => (
                    colnames[i].as_ref(),
                    rownames[j].as_ref(),
                    data[i * nrow + j],
                ),
            };
            tfs.push(tf_name.to_string());
            genes.push(gene_name.to_string());
            importances.push(val);
        }
    }

    list!(tf = tfs, gene = genes, importance = importances)
}

/// SCENIC: Select TF-gene pairs by per-gene importance threshold
///
/// @description
/// `r lifecycle::badge("experimental")`
/// For each gene (row), computes `mean + n_sd * SD` (population SD) of the
/// importance scores across all TFs and retains only pairs at or above that
/// threshold.
///
/// @param matrix Numeric matrix with genes (rows) x TFs (columns) importance
/// values. Must carry row and column names.
/// @param n_sd Float. Number of standard deviations above the mean to use as
/// the per-gene threshold.
/// @param min_value Optional float. Absolute minimum importance score. Pairs
/// below this are excluded even if they pass the per-gene threshold.
///
/// @returns A list with three vectors: `tf`, `gene`, `importance`.
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_importance_threshold(matrix: RMatrix<f64>, n_sd: f64, min_value: Option<f64>) -> List {
    let nrow = matrix.nrows();
    let ncol = matrix.ncols();
    let data = matrix.data();

    let dimnames = matrix.get_attrib("dimnames").unwrap();
    let dimnames_list: List = dimnames.try_into().unwrap();
    let rownames: Strings = dimnames_list.elt(0).unwrap().try_into().unwrap();
    let colnames: Strings = dimnames_list.elt(1).unwrap().try_into().unwrap();

    let mut tfs: Vec<String> = Vec::new();
    let mut genes: Vec<String> = Vec::new();
    let mut importances: Vec<f64> = Vec::new();

    for i in 0..nrow {
        let mut sum = 0.0;
        let mut sum_sq = 0.0;
        for j in 0..ncol {
            let v = data[j * nrow + i];
            sum += v;
            sum_sq += v * v;
        }
        let mean = sum / ncol as f64;
        let var = sum_sq / ncol as f64 - mean * mean;
        let sd = var.max(0.0).sqrt();
        let threshold = mean + n_sd * sd;

        for j in 0..ncol {
            let v = data[j * nrow + i];
            if v >= threshold && min_value.is_none_or(|min| v >= min) {
                tfs.push(colnames[j].as_ref().to_string());
                genes.push(rownames[i].as_ref().to_string());
                importances.push(v);
            }
        }
    }

    list!(tf = tfs, gene = genes, importance = importances)
}

//////////
// MELD //
//////////

/// Run MELD
///
/// @description
/// `r lifecycle::badge("experimental")`
/// This implements a Rust-based version of the MELD algorithm, see Burkhardt,
/// et al. Nat. Biotechnol., 2021.
///
/// @param embd Numeric matrix. The original embedding that was used to generate
/// the kNN graph.
/// @param knn_data Optional named list. This contains pre-computed kNN data
/// (`indices` (0-indexed), `dist`, `dist_metric` and `k`). The user has to
/// ensure consistency! If provided, this will be used.
/// @param meld_params Named list. Contains the parameters to use for MELD.
/// @param labels Integer. The group label per cell (1-indexed!), in
/// `1..n_labels`.
/// @param n_labels Integer. Number of labels represented in the data.
/// @param seed Integer. For reproducibility.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with the following items
/// \itemize{
///   \item raw_scores - Matrix of cells x labels with the raw MELD scores.
///   \item norm_scores - Same shape. Negative values were clamped to 0 and the
///   rows L1 normalised. This yields probability-like values.
/// }
///
/// @export
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_meld_sc(
    embd: RMatrix<f64>,
    knn_data: Nullable<List>,
    meld_params: List,
    labels: &[i32],
    n_labels: usize,
    seed: usize,
    verbose: usize,
) -> Result<List> {
    let embd = r_matrix_to_faer_fp32(&embd);
    let meld_params = MeldParams::from_r_list(meld_params)?;
    let labels = labels.r_int_convert_shift();
    let verbosity = parse_verbosity_level(verbose);

    let (knn_indices, knn_dist) = knn_or_generate(
        optional_knn(knn_data)?,
        embd.as_ref(),
        &meld_params.knn_params,
        seed,
        verbosity.normal_verbosity(),
    )
    .to_extendr()?;

    let (meld_raw, meld_norm) = meld(
        &knn_indices,
        &knn_dist,
        &labels,
        n_labels,
        &meld_params,
        seed as u64,
        verbose,
    )
    .to_extendr()?;

    Ok(list!(
        raw_scores = faer_to_r_matrix(meld_raw.as_ref()),
        norm_scores = faer_to_r_matrix(meld_norm.as_ref())
    ))
}

/////////
// NMF //
/////////

/// Run NMF (HALS) over a set of single cells and genes
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Runs a single NMF (HALS) run with the specified initialisation.
///
/// @param f_path_gene Path to the `counts_genes.bin` file.
/// @param gene_indices Integer vector. 0-indexed(!) positions of the genes
/// to include.
/// @param cell_indices Integer vector. 0-indexed(!) positions of cells to
/// include in the analysis.
/// @param k Integer. Number of latent factors to return.
/// @param preprocessing String. One of `c("none", "sd", "sqrt_sd")`. Takes the
/// data as is, or scales by standard deviation or squared standard deviation
/// per feature.
/// @param use_second_layer Boolean. If `TRUE`, runs NMF on the normalised
/// counts; if `FALSE`, on the raw counts.
/// @param nmf_hals_params Named list. Contains the NMF parameters.
/// @param seed Integer. Random seed for initialisation.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with the following items
/// \itemize{
///   \item w - The left factor matrix (n_cells x k)
///   \item h - The right factor matrix (k x n_genes)
///   \item final_loss - Loss at the final iteration
///   \item n_iter - Number of iterations the algorithm run for
///   \item converged - Did the NMF algorithm converge
/// }
///
/// @export
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_nmf_single_sc(
    f_path_gene: &str,
    gene_indices: &[i32],
    cell_indices: &[i32],
    k: usize,
    preprocessing: &str,
    use_second_layer: bool,
    nmf_hals_params: List,
    seed: usize,
    verbose: usize,
) -> Result<List> {
    let cell_indices = cell_indices.r_int_convert();
    let gene_indices = gene_indices.r_int_convert();
    let nmf_hals_opt: HalsOpts<f32> = hals_opts_from_r_list(nmf_hals_params, seed)?;
    let reader = ParallelSparseReader::new(f_path_gene).to_extendr()?;
    let nmf_res = nmf_single_run_sc(
        &reader,
        &gene_indices,
        &cell_indices,
        k,
        preprocessing,
        use_second_layer,
        Some(nmf_hals_opt),
        verbose,
    )
    .to_extendr()?;
    Ok(list!(
        w = faer_to_r_matrix(nmf_res.w.as_ref()),
        h = faer_to_r_matrix(nmf_res.h.as_ref()),
        final_loss = nmf_res.final_loss as f64,
        n_iter = nmf_res.n_iter,
        converged = nmf_res.converged
    ))
}

/// Run multiple NMF (HALS) restarts over a set of single cells and genes
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Runs `n_runs` HALS NMF with random initialisations seeded by `seed + i`.
/// The `nmf_init` field in `nmf_hals_params` is ignored; random init is always
/// used. The returned `w_all` is the column-binding of all run W matrices.
///
/// @param f_path_gene Path to the `counts_genes.bin` file.
/// @param gene_indices Integer vector. 0-indexed(!) positions of the genes
/// to include.
/// @param cell_indices Integer vector. 0-indexed(!) positions of cells to
/// include in the analysis.
/// @param k Integer. Number of latent factors per run.
/// @param preprocessing String. One of `c("none", "sd", "sqrt_sd")`.
/// @param use_second_layer Boolean. If `TRUE`, runs NMF on the normalised
/// counts; if `FALSE`, on the raw counts.
/// @param nmf_hals_params Named list. Contains the NMF parameters.
/// @param n_runs Integer. Number of random restarts.
/// @param seed Integer. Base random seed. Run `i` uses `seed + i`.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with the following items
/// \itemize{
///   \item w_all - Column-bound W matrices across all runs,
///   shape `n_cells x (k * n_runs)`. Columns `i*k+1..(i+1)*k` are run `i`'s
///   components (1-indexed).
///   \item h_per_run - List of H matrices, each `k x n_genes`.
///   \item losses - Numeric vector. Final reconstruction loss per run.
///   \item converged - Logical vector. Convergence flag per run.
///   \item best_idx - Integer. 1-indexed position of the run with the lowest
///   final loss.
/// }
///
/// @export
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_nmf_multi_sc(
    f_path_gene: &str,
    gene_indices: &[i32],
    cell_indices: &[i32],
    k: usize,
    preprocessing: &str,
    use_second_layer: bool,
    nmf_hals_params: List,
    n_runs: usize,
    seed: usize,
    verbose: usize,
) -> Result<List> {
    let gene_indices = gene_indices.r_int_convert();
    let cell_indices = cell_indices.r_int_convert();
    let nmf_hals_opt: HalsOpts<f32> = hals_opts_from_r_list(nmf_hals_params, seed)?;
    let reader = ParallelSparseReader::new(f_path_gene).to_extendr()?;
    let nmf_res = nmf_multiple_run_sc(
        &reader,
        &gene_indices,
        &cell_indices,
        k,
        preprocessing,
        use_second_layer,
        Some(nmf_hals_opt),
        n_runs,
        seed,
        verbose,
    )
    .to_extendr()?;
    let h_per_run: List = nmf_res
        .h_per_run
        .iter()
        .map(|h| faer_to_r_matrix(h.as_ref()))
        .collect();
    Ok(list!(
        w_all = faer_to_r_matrix(nmf_res.w_all.as_ref()),
        h_per_run = h_per_run,
        losses = nmf_res.losses.r_float_convert(),
        converged = nmf_res.converged,
        best_idx = (nmf_res.best_idx + 1) as i32
    ))
}

/// Run consensus NMF over a set of single cells and genes
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Runs `n_runs` HALS NMF restarts, pools their components, drops unstable
/// ones by local density, k-means clusters the survivors and refits the
/// partner factor against the per-cluster median. The counts are streamed from
/// the binary file, but the restart factors are dense and all held at once, so
/// `n_runs` times `k` times the cell count is the memory you should budget for.
///
/// @param f_path_gene Path to the `counts_genes.bin` file.
/// @param gene_indices Integer vector. 0-indexed(!) positions of the genes
/// to include.
/// @param cell_indices Integer vector. 0-indexed(!) positions of cells to
/// include in the analysis.
/// @param k Integer. Number of latent factors. Must be at least 2.
/// @param preprocessing String. One of `c("none", "sd", "sqrt_sd")`.
/// @param use_second_layer Boolean. If `TRUE`, runs NMF on the normalised
/// counts; if `FALSE`, on the raw counts.
/// @param nmf_hals_params Named list. Contains the NMF parameters. The
/// `nmf_init` field is ignored, restarts always use random initialisation.
/// @param nmf_consensus_params Named list. Contains the consensus parameters.
/// @param n_runs Integer. Number of restarts. Must be at least 2.
/// @param seed Integer. Base random seed. Restart `i` uses `seed + i`.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with the following items
/// \itemize{
///   \item w - The left factor matrix (n_cells x k)
///   \item h - The right factor matrix (k x n_genes)
///   \item rel_error - Reconstruction error relative to the squared Frobenius
///   norm of the input. Not comparable with the absolute `final_loss` the
///   single-run version returns.
///   \item rel_run_errors - The same, per restart.
///   \item labels - Integer vector of length `k * n_runs`. Cluster each pooled
///   component landed in, `NA` if it was dropped.
///   \item local_density - Mean cosine distance to the nearest neighbours per
///   pooled component.
///   \item kept - 1-indexed positions of the surviving pooled components.
///   \item silhouette - Silhouette per survivor, aligned with `kept`.
///   \item stability - Mean silhouette over the survivors.
///   \item cluster_sizes - Number of survivors per cluster.
///   \item n_dropped - Number of pooled components removed.
///   \item n_empty_clusters - Number of clusters left with no members.
/// }
///
/// @references Kotliar et al., eLife, 2019
///
/// @export
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_nmf_consensus_sc(
    f_path_gene: &str,
    gene_indices: &[i32],
    cell_indices: &[i32],
    k: usize,
    preprocessing: &str,
    use_second_layer: bool,
    nmf_hals_params: List,
    nmf_consensus_params: List,
    n_runs: usize,
    seed: usize,
    verbose: usize,
) -> Result<List> {
    let cell_indices = cell_indices.r_int_convert();
    let gene_indices = gene_indices.r_int_convert();
    let nmf_hals_opt: HalsOpts<f32> = hals_opts_from_r_list(nmf_hals_params, seed)?;
    let consensus_opt: ConsensusParams<f32> = ConsensusParams::from_r_list(nmf_consensus_params)?;
    let reader = ParallelSparseReader::new(f_path_gene).to_extendr()?;
    let nmf_res = nmf_consensus_run_sc(
        &reader,
        &gene_indices,
        &cell_indices,
        k,
        preprocessing,
        use_second_layer,
        Some(nmf_hals_opt),
        Some(consensus_opt),
        n_runs,
        seed,
        verbose,
    )
    .to_extendr()?;

    Ok(consensus_res_to_r_list(&nmf_res))
}

/// Sweep k and report consensus stability against reconstruction error
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Returns diagnostics only, no factors, so a wide `k_range` stays cheap in
/// memory. The counts are loaded once and reused across every k. Pick the k
/// where stability is high and the error curve has not yet flattened, then call
/// [rs_nmf_consensus_sc()] there.
///
/// @param f_path_gene Path to the `counts_genes.bin` file.
/// @param gene_indices Integer vector. 0-indexed(!) positions of the genes
/// to include.
/// @param cell_indices Integer vector. 0-indexed(!) positions of cells to
/// include in the analysis.
/// @param k_range Integer vector. Ranks to evaluate, every entry at least 2.
/// @param preprocessing String. One of `c("none", "sd", "sqrt_sd")`.
/// @param use_second_layer Boolean. If `TRUE`, runs NMF on the normalised
/// counts; if `FALSE`, on the raw counts.
/// @param nmf_hals_params Named list. Contains the NMF parameters.
/// @param nmf_consensus_params Named list. Contains the consensus parameters.
/// @param n_runs Integer. Number of restarts per k. Must be at least 2.
/// @param seed Integer. Base random seed.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list of equal-length vectors, one element per swept k
/// \itemize{
///   \item k - The rank.
///   \item stability - Mean silhouette of the consensus clusters. `NaN` where
///   the consensus step failed.
///   \item best_error - Lowest restart error, relative to the squared
///   Frobenius norm of the input.
///   \item median_error - Median restart error, same scale.
///   \item consensus_failed - Did the density filter leave fewer than `k`
///   components.
///   \item n_dropped - Number of pooled components removed.
///   \item n_empty_clusters - Number of clusters left with no members.
///   \item n_converged - Restarts that met the HALS tolerance.
/// }
///
/// @references Kotliar et al., eLife, 2019
///
/// @export
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_nmf_k_sweep_sc(
    f_path_gene: &str,
    gene_indices: &[i32],
    cell_indices: &[i32],
    k_range: &[i32],
    preprocessing: &str,
    use_second_layer: bool,
    nmf_hals_params: List,
    nmf_consensus_params: List,
    n_runs: usize,
    seed: usize,
    verbose: usize,
) -> Result<List> {
    let cell_indices = cell_indices.r_int_convert();
    let gene_indices = gene_indices.r_int_convert();
    let k_range = k_range.r_int_convert();
    let nmf_hals_opt: HalsOpts<f32> = hals_opts_from_r_list(nmf_hals_params, seed)?;
    let consensus_opt: ConsensusParams<f32> = ConsensusParams::from_r_list(nmf_consensus_params)?;
    let reader = ParallelSparseReader::new(f_path_gene).to_extendr()?;
    let sweep_res = nmf_k_sweep_run_sc(
        &reader,
        &gene_indices,
        &cell_indices,
        &k_range,
        preprocessing,
        use_second_layer,
        Some(nmf_hals_opt),
        Some(consensus_opt),
        n_runs,
        seed,
        verbose,
    )
    .to_extendr()?;

    Ok(k_sweep_to_r_list(&sweep_res))
}

//////////////
// NicheNet //
//////////////

/////////////
// Helpers //
/////////////

/// [LigandActivityScores] to R list Helper
///
/// ### Params
///
/// * `scores` - The [LigandActivityScores] structure to transform
///
/// ### Returns
///
/// The list with the results
fn activity_to_list(scores: &LigandActivityScores<f64>) -> List {
    list!(
        auroc = scores.auroc.clone(),
        aupr = scores.aupr.clone(),
        aupr_corrected = scores.aupr_corrected.clone(),
        pearson = scores.pearson.clone(),
        spearman = scores.spearman.clone()
    )
}

//////////
// Main //
//////////

/// Generate the ligand to target influence matrices
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Helper function to generate the ligand to target influence matrix for the
/// NicheNet like approach.
///
/// @param ligand_seeds List of integer vectors. The 0-indexed seed node(s) per
/// ligand or ligand combination.
/// @param ppi_network Named list. Contains the PPI network with the ligand
/// to receptor to signalling to TFs. Must contain `from` and `to` (0-indexed
/// node indices) and `weight`.
/// @param grn_network Named list. Contains the gene regulatory network with the
/// TF to target gene network. Must contain `from` and `to` (0-indexed node
/// indices) and `weight`.
/// @param n_nodes Integer. Number of total nodes.
/// @param params Named list. The ligand-target diffusion parameters.
///
/// @returns A dense matrix of ligands x `n_nodes`, rows in `ligand_seeds`
/// order, with the ligand to target influence scores.
///
/// @export
#[extendr]
fn rs_generate_ligand_target_influence(
    ligand_seeds: List,
    ppi_network: List,
    grn_network: List,
    n_nodes: usize,
    params: List,
) -> Result<RMatrix<f64>> {
    let (sig_from, sig_to, sig_weight) = prep_nichenet_network(ppi_network)?;
    let (grn_from, grn_to, grn_weight) = prep_nichenet_network(grn_network)?;
    let mut seed_vec = Vec::with_capacity(ligand_seeds.len());

    for i in 0..ligand_seeds.len() {
        let elem_i = ligand_seeds.elt(i)?;
        let vec_i = elem_i
            .as_integer_vector()
            .ok_or_else(|| {
                Error::Other("One of the ligand seeds could not be transformed to integers.".into())
            })?
            .iter()
            .map(|x| *x as u32)
            .collect();
        seed_vec.push(vec_i);
    }

    let params: LigandTargetParams<f64> = LigandTargetParams::from_r_list(params)?;

    let ligand_influence_matrix = construct_ligand_target_mat(
        n_nodes,
        &sig_from,
        &sig_to,
        &sig_weight,
        &grn_from,
        &grn_to,
        &grn_weight,
        &seed_vec,
        &params,
    )
    .to_extendr()?;

    Ok(faer_to_r_matrix(ligand_influence_matrix.as_ref()))
}

/// Calculate the NicheNet ligand activity scores
///
/// @description
/// `r lifecycle::badge("experimental")`
///
/// @param ligand_influence A ligand x background genes matrix that measures the
/// ligand to target gene influence.
/// @param in_gene_sets List of logical vectors, one per gene set, each of
/// length `ncol(ligand_influence)`. Genes of interest are `TRUE`, the
/// background genes `FALSE`.
///
/// @returns A list with one element per gene set, each a list of per-ligand
/// vectors (`NaN` where the metric is undefined):
/// \itemize{
///   \item `auroc` - The Area Under the Receiver Operating Characteristic.
///   \item `aupr` - The Area Under the Precision-Recall curve.
///   \item `aupr_corrected` - The corrected AUPR.
///   \item `pearson` - The Pearson correlations.
///   \item `spearman` - The Spearman correlations.
/// }
///
/// @export
#[extendr]
fn rs_ligand_activity_scores(ligand_influence: RMatrix<f64>, in_gene_sets: List) -> Result<List> {
    let ligand_influence = r_matrix_to_faer(&ligand_influence);

    let mut in_gene_sets_vec = Vec::with_capacity(in_gene_sets.len());

    for i in 0..in_gene_sets.len() {
        let elem_i = in_gene_sets.elt(i)?;
        let vec_i: Vec<bool> = elem_i
            .as_logical_vector()
            .ok_or_else(|| {
                Error::Other(
                    "One of the gene set memberships could not be transformed to logicals.".into(),
                )
            })?
            .iter()
            .map(|x| x.to_bool())
            .collect();
        in_gene_sets_vec.push(vec_i);
    }

    let scores: Vec<LigandActivityScores<f64>> = in_gene_sets_vec
        .par_iter()
        .map(|x| ligand_activity_scores(&ligand_influence.as_ref(), x))
        .collect();

    let mut res = List::new(scores.len());

    for i in 0..res.len() {
        let res_i = activity_to_list(&scores[i]);
        res.set_elt(i, res_i.into())?;
    }

    Ok(res)
}

/// Compute cluster statistics for NicheNet prioritisation
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Helper function to pull out average expression and fraction of cells for
/// genes of interest.
///
/// @param f_path_gene Path to the `counts_genes.bin` file.
/// @param gene_indices Integer vector. 0-indexed(!) positions of the genes
/// to include.
/// @param clusters List. A list that contains within the cell indices of the
/// clusters of interest (0-indexed).
///
/// @returns A list with two matrices
/// \itemize{
///   \item mean - The average expression. Shape genes x clusters.
///   \item frac - The fraction of cells expressing. Shape genes x clusters.
/// }
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_compute_cluster_expr_stats(
    f_path_gene: &str,
    gene_indices: &[i32],
    clusters: List,
) -> Result<List> {
    let gene_indices = gene_indices.r_int_convert();
    let mut cluster_vec = Vec::with_capacity(clusters.len());

    for i in 0..clusters.len() {
        let elem_i = clusters.elt(i)?;
        let vec_i = elem_i
            .as_integer_vector()
            .ok_or_else(|| {
                Error::Other(
                    "One of the cluster cell indices could not be transformed to integers.".into(),
                )
            })?
            .r_int_convert();

        cluster_vec.push(vec_i);
    }

    let reader = ParallelSparseReader::new(f_path_gene).to_extendr()?;

    let cluster_res: ClusterExpressionStats<f64> =
        compute_cluster_expression_stats(&reader, &gene_indices, &cluster_vec).to_extendr()?;

    Ok(list!(
        mean = faer_to_r_matrix(cluster_res.mean.as_ref()),
        frac = faer_to_r_matrix(cluster_res.frac.as_ref())
    ))
}

/////////////////
// CellPhoneDB //
/////////////////

/// CellPhoneDB ligand/receptor analysis
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Mirrors the CellPhoneDB v5 numerics. A complex takes the minimum over its
/// subunits for both the mean and the fraction expressing. With
/// `statistical = TRUE`, cluster labels are permuted globally across the
/// included cells and `p = #(perm > real) / n_perm`. With `deg_genes`, the
/// expression gate is additionally restricted to interactions where partner a
/// is differentially expressed in the sender or partner b in the receiver.
/// Reads the normalised layer of the L/R genes only, once.
///
/// @param f_path_gene String. Path to the `counts_genes.bin` file.
/// @param partner_a List of integer vectors (0-indexed!). Subunit gene
/// indices of partner a per interaction; a single gene is a length one vector.
/// @param partner_b List of integer vectors (0-indexed!). Same for partner b.
/// @param clusters List of integer vectors (0-indexed!). Disjoint cell indices
/// per cluster. Cells in no cluster are ignored.
/// @param pair_a,pair_b Optional integer vectors (0-indexed!) of equal length
/// giving the ordered cluster pairs `(pair_a[i], pair_b[i])` to test. `NULL`
/// tests all ordered pairs.
/// @param deg_genes Optional list of integer vectors (0-indexed!), one per
/// cluster in the order of `clusters`, with the differentially expressed
/// genes. Replaces the expression gate with the DEG gate.
/// @param statistical Boolean. Shall the permutation p-values be computed.
/// @param params List. See [bixverse::params_sc_cellphonedb()].
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with:
/// \itemize{
///   \item means - Numeric matrix (interactions x pairs) of interaction means.
///   \item pvals - Numeric matrix (interactions x pairs) of permutation
///   p-values, 1 where the mean is zero or the gate fails. `NULL` unless
///   `statistical = TRUE`.
///   \item gate - Logical matrix (interactions x pairs). The expression gate,
///   or the DEG gate if `deg_genes` was supplied.
///   \item pair_a, pair_b - The tested cluster pairs (0-indexed), the columns
///   of the matrices above.
///   \item genes - Unique L/R gene indices (0-indexed), the rows of
///   `gene_mean` and `gene_pct`.
///   \item gene_mean, gene_pct - Numeric matrices (genes x clusters) with the
///   mean normalised expression and the fraction of expressing cells.
/// }
///
/// @export
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_sc_cellphonedb(
    f_path_gene: &str,
    partner_a: List,
    partner_b: List,
    clusters: List,
    pair_a: Nullable<Vec<i32>>,
    pair_b: Nullable<Vec<i32>>,
    deg_genes: Nullable<List>,
    statistical: bool,
    params: List,
    verbose: usize,
) -> Result<List> {
    let partner_a = r_list_to_index_vecs(partner_a, "partner_a")?;
    let partner_b = r_list_to_index_vecs(partner_b, "partner_b")?;
    if partner_a.len() != partner_b.len() {
        return Err(Error::Other(
            "`partner_a` and `partner_b` need the same length.".into(),
        ));
    }
    let interactions: Vec<LrInteraction> = partner_a
        .into_iter()
        .zip(partner_b)
        .map(|(partner_a, partner_b)| LrInteraction {
            partner_a,
            partner_b,
        })
        .collect();
    let clusters = r_list_to_index_vecs(clusters, "clusters")?;

    let pairs: Option<Vec<(usize, usize)>> = match (pair_a, pair_b) {
        (Nullable::NotNull(a), Nullable::NotNull(b)) => {
            if a.len() != b.len() {
                return Err(Error::Other(
                    "`pair_a` and `pair_b` need the same length.".into(),
                ));
            }
            Some(
                a.r_int_convert()
                    .into_iter()
                    .zip(b.r_int_convert())
                    .collect(),
            )
        }
        (Nullable::Null, Nullable::Null) => None,
        _ => {
            return Err(Error::Other(
                "Supply both `pair_a` and `pair_b`, or neither.".into(),
            ))
        }
    };

    let deg_genes = match deg_genes {
        Nullable::NotNull(deg) => Some(r_list_to_index_vecs(deg, "deg_genes")?),
        Nullable::Null => None,
    };
    let params = CellPhoneDbParams::<f64>::from_r_list(params)?;
    let reader = ParallelSparseReader::new(f_path_gene).to_extendr()?;

    let CellPhoneDbRun { obs, pvals } = cellphonedb_run(
        &reader,
        &interactions,
        &clusters,
        pairs.as_deref(),
        deg_genes.as_deref(),
        statistical,
        params,
        verbose,
    )
    .to_extendr()?;

    // the gate comes back row-major (interactions, pairs)
    let n_pairs = obs.pairs.len();
    let gate = RMatrix::new_matrix(interactions.len(), n_pairs, |i, p| {
        extendr_api::scalar::Rbool::from(obs.gate[i * n_pairs + p])
    });
    let (pair_a, pair_b): (Vec<i32>, Vec<i32>) =
        obs.pairs.iter().map(|&(a, b)| (a as i32, b as i32)).unzip();

    Ok(list!(
        means = faer_to_r_matrix(obs.means.as_ref()),
        pvals = pvals.map(|p| faer_to_r_matrix(p.as_ref())),
        gate = gate,
        pair_a = pair_a,
        pair_b = pair_b,
        genes = obs.genes.iter().map(|&g| g as i32).collect::<Vec<i32>>(),
        gene_mean = faer_to_r_matrix(obs.gene_mean.as_ref()),
        gene_pct = faer_to_r_matrix(obs.gene_pct.as_ref())
    ))
}

//////////////
// DIALOGUE //
//////////////

/// Run DIALOGUE over a set of single cells
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Finds multicellular programmes: genes that are cell-type-specific but whose
/// activity covaries across the samples the cell types share. Three stages.
/// First, each cell type's features are collapsed to one row per sample and put
/// through a sparse multi-CCA, giving every programme a weight vector per cell
/// type plus a provisional gene signature. Second, for every ordered pair of
/// cell types and every candidate gene, a mixed model asks whether a cell's own
/// programme score tracks the partner cell type's expression of that gene in
/// the same sample. Third, the partners are meta-analysed and the scores refit
/// onto the surviving genes by non-negative least squares.
///
/// The counts are streamed off the gene-major file and only the normalised
/// layer is read. DIALOGUE does not compute the features: whatever the caller
/// trusts as a low-dimensional description of each cell type goes in as
/// `features`.
///
/// @param f_path_gene Path to the `counts_genes.bin` file.
/// @param cell_type_indices List of integer vectors. 0-indexed(!) positions of
/// the cells belonging to each cell type. At least two cell types are needed.
/// @param features List of numeric matrices, one per cell type, shaped
/// `n_cells_in_type x k_i` with rows aligned to `cell_type_indices`. Needs at
/// least two columns per cell type.
/// @param sample_ids Integer vector. 0-indexed(!) sample code per cell, over
/// the *whole* store rather than per cell type. Must be long enough to cover
/// the largest index in `cell_type_indices`.
/// @param cell_quality Numeric vector. Quality covariate per cell, indexed the
/// same way as `sample_ids`. Upstream's `cellQ`, typically the z-scored log of
/// the library size.
/// @param gene_indices Integer vector. 0-indexed(!) positions of the genes to
/// consider when building signatures.
/// @param dialogue_params Named list. Contains the DIALOGUE parameters across
/// all three stages, see [params_dialogue_pmd()], [params_dialogue_hlm()] and
/// [params_dialogue_refine()]. The three blocks share one flat list.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with the following items
/// \itemize{
///   \item shared_samples - Integer vector. 0-indexed(!) sample codes present
///   in every cell type.
///   \item kept_features - List of integer vectors. 0-indexed(!) feature
///   columns surviving the ANOVA filter, per cell type.
///   \item mcp_cell_types - List of integer vectors. 0-indexed(!) cell types
///   each programme spans.
///   \item ws - List of matrices. Sparse canonical weights per cell type,
///   `kept_features x k`.
///   \item scores - List of matrices. Final programme scores per cell type,
///   `n_cells_in_type x k`, residualised on the quality covariate.
///   \item cca_scores - List of matrices. Stage one's canonical scores, kept
///   for comparison against the refit.
///   \item emp_p - Matrix. Empirical p per programme and cell type pair,
///   `k x n_pairs`, the columns in `combn(n_cell_types, 2)` order.
///   \item pair_cor - Matrix. Canonical correlation on the real fit, same
///   shape.
///   \item refit_fidelity - Matrix. Correlation between the canonical score
///   and the refit, `n_cell_types x k`. A low value means the gene-level refit
///   drifted away from the programme the decomposition found.
///   \item verdicts - List of equal-length vectors with the meta-analysis
///   verdict per gene: `cell_type`, `programme`, `gene` (all 0-indexed),
///   `up`, `n_supporting`, `support_fraction`, `p_up`, `p_down` and
///   `coefficient`.
///   \item permissive - Nested list `[cell_type][programme]` of `up` / `down`
///   gene positions (0-indexed).
///   \item strict - The same, for the stricter gene list.
/// }
///
/// @references Jerby-Arnon & Regev, Nature Biotechnology, 2022
///
/// @export
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_dialogue_sc(
    f_path_gene: &str,
    cell_type_indices: List,
    features: List,
    sample_ids: &[i32],
    cell_quality: &[f64],
    gene_indices: &[i32],
    dialogue_params: List,
    verbose: usize,
) -> Result<List> {
    let (cells, feature_mats) = dialogue_inputs_to_rust(cell_type_indices, features)?;
    let feature_refs: Vec<MatRef<f64>> = feature_mats.iter().map(r_matrix_to_faer).collect();
    let sample_ids: Vec<usize> = sample_ids.r_int_convert();
    let genes: Vec<usize> = gene_indices.r_int_convert();
    let params = DialogueParams::from_r_list(dialogue_params)?;

    let reader = ParallelSparseReader::new(f_path_gene).to_extendr()?;

    let res = dialogue_run(
        &reader,
        &cells,
        &feature_refs,
        &sample_ids,
        cell_quality,
        &genes,
        &params,
        verbose,
    )
    .to_extendr()?;

    Ok(dialogue_res_to_r_list(&res))
}
