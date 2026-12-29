//! Analysis methods for meta cells specifically: SCENIC, AUCell, HotSpot,
//! VISION, ULM / MLM, NMF and DIALOGUE.

use bixverse_r::enrichment::lm_activity::LmActivityParams;
use bixverse_r::enrichment_r_wrapper::r_list_to_feature_set_weights;
use bixverse_r::methods::nmf_hals::consensus::ConsensusParams;
use bixverse_r::methods::nmf_hals::HalsOpts;
use bixverse_r::methods_r_wrapper::hals_opts_from_r_list;
use bixverse_r::prelude::*;
use bixverse_r::single_cell::sc_analysis::dge_pathway_scores::{
    calculate_aucell, calculate_aucell_signed, AucellParams,
};
use bixverse_r::single_cell::sc_analysis::dialogue::{dialogue_run, DialogueParams};
use bixverse_r::single_cell::sc_analysis::hotspot::{
    HotSpotGeneRes, HotSpotPairRes, HotSpotParams, Hotspot,
};
use bixverse_r::single_cell::sc_analysis::lm_activity::calculate_lm_activity;
use bixverse_r::single_cell::sc_analysis::nebula::{run_nebula, NebulaScParams};
use bixverse_r::single_cell::sc_analysis::nmf_sc::{
    nmf_consensus_run_sparse, nmf_k_sweep_run_sparse, nmf_multiple_run_sparse,
    nmf_single_run_sparse,
};
use bixverse_r::single_cell::sc_analysis::scenic::{run_scenic_grn, ScenicParams};
use bixverse_r::single_cell::sc_analysis::ucell::{calculate_ucell, UcellParams};
use bixverse_r::single_cell::sc_analysis::vision::{
    calculate_vision, vision_with_autocorrelation, SignatureGenes,
};
use extendr_api::*;
use faer::{Mat, MatRef};

use crate::meta_cell::utils::*;
use crate::methods::nmf_utils::{consensus_res_to_r_list, k_sweep_to_r_list};
use crate::single_cell::utils::{
    dialogue_inputs_to_rust, dialogue_res_to_r_list, nebula_res_to_r_list, optional_knn,
    random_sig_genes, scores_to_r_matrix, ucell_signatures, vision_autocor_to_r_list,
};

/////////////
// extendR //
/////////////

extendr_module! {
    mod r_mc_analysis;
    // scenic
    fn rs_mc_scenic;
    // aucell
    fn rs_mc_aucell;
    fn rs_mc_aucell_signed;
    // ucell
    fn rs_mc_ucell;
    // hotspot
    fn rs_mc_hotspot_autocor;
    fn rs_mc_hotspot_gene_cor;
    // vision
    fn rs_mc_vision;
    fn rs_mc_vision_with_autocorrelation;
    // lm activity
    fn rs_mc_lm_activity;
    // dialogue
    fn rs_mc_dialogue;
    // nebula
    fn rs_nebula_mc;
    // nmf
    fn rs_nmf_single_mc;
    fn rs_nmf_multi_mc;
    fn rs_nmf_consensus_mc;
    fn rs_nmf_k_sweep_mc;
}

/////////////
// Helpers //
/////////////

/// Type for a resolved kNN graph
///
/// ### Fields
///
/// * `0` - Neighbour indices per meta cell. Self excluded when the graph is
///   built here; a provided graph is taken as it comes.
/// * `1` - The matching neighbour distances
type ResolvedKnn = extendr_api::Result<(Vec<Vec<usize>>, Vec<Vec<f32>>)>;

/// Resolve the kNN graph the HotSpot kernel runs over.
///
/// Either the pre-computed graph handed over from R, or one built from the
/// embedding.
///
/// ### Params
///
/// * `knn_data` - Optional pre-computed kNN data with `indices`, `dist`,
///   `dist_metric` and `k`
/// * `embd` - The embedding, metacells x dimensions. Unused when `knn_data`
///   is provided.
/// * `knn_params` - Parameters for the ANN search, only read when a graph is
///   built
/// * `seed` - Random seed for the ANN search
/// * `verbosity` - Parsed verbosity level
///
/// ### Returns
///
/// The [ResolvedKnn], i.e. the neighbour indices and their distances.
fn resolve_knn_graph(
    knn_data: Nullable<List>,
    embd: MatRef<f32>,
    knn_params: &KnnParams,
    seed: usize,
    verbosity: Verbosity,
) -> ResolvedKnn {
    knn_or_generate(
        optional_knn(knn_data)?,
        embd,
        knn_params,
        seed,
        verbosity.normal_verbosity(),
    )
    .to_extendr()
}

/////////////////////
// Metacell SCENIC //
/////////////////////

/// SCENIC on MetaCells
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Assumes that the sparse data is pre-filtered for the cells and genes you
/// wish to include: every column is a target gene. The regressors read the
/// normalised counts, as on single cells.
///
/// @param sparse_data List. The meta cell counts, see
/// [bixverse::mc_counts_to_list()].
/// @param tf_indices Integer vector. 0-indexed(!) column positions of the
/// transcription factors within `sparse_data`.
/// @param scenic_params Named list. Contains all of the parameters needed for
/// SCENIC, see [bixverse::params_scenic()].
/// @param seed Integer. Controls reproducibility of the function.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A genes x TFs importance matrix, rows in column order of
/// `sparse_data`, columns in the order of `tf_indices`.
///
/// @export
#[extendr]
fn rs_mc_scenic(
    sparse_data: List,
    tf_indices: Vec<i32>,
    scenic_params: List,
    seed: usize,
    verbose: usize,
) -> Result<RArray<f64, 2>> {
    let tf_indices = tf_indices.r_int_convert();
    let mc = McCounts::from_r_list(sparse_data)?;
    let scenic_params = ScenicParams::from_r_list(scenic_params)?;

    let grn_matrix = run_scenic_grn(
        &mc.counts()?.genes(),
        &mc.all_cells(),
        &mc.all_genes(),
        &tf_indices,
        &scenic_params,
        seed,
        verbose,
    )
    .to_extendr()?;

    Ok(faer_to_r_matrix(grn_matrix.as_ref()))
}

/////////////////////
// Metacell AUCell //
/////////////////////

/// Calculate AUCell in Rust (for meta cells)
///
/// @description
/// `r lifecycle::badge("experimental")`
/// The function will take in a list of gene set indices (0-indexed!) and
/// calculate an AUCell type statistic. Three options here: the recovery-curve
/// AUC of Aibar, et al. (the actual AUCell statistic), an AUC derived from the
/// Mann-Whitney statistic, or average precision. This version works on
/// MetaCell counts which are stored in memory directly. Genes are ranked
/// within each meta cell on the normalised counts.
///
/// @param sparse_data List. The meta cell counts, see
/// [bixverse::mc_counts_to_list()].
/// @param gs_list List. List with the gene set indices (0-indexed!) of the
/// genes of interest.
/// @param aucell_params List. The AUCell parameters, see
/// [bixverse::params_sc_aucell()].
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A matrix of meta cells x gene sets with the values representing
/// the AUC.
///
/// @export
#[extendr]
fn rs_mc_aucell(
    sparse_data: List,
    gs_list: List,
    aucell_params: List,
    verbose: usize,
) -> Result<RArray<f64, 2>> {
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

    let mc = McCounts::from_r_list(sparse_data)?;

    let res = calculate_aucell(
        &mc.counts()?.cells(),
        &gs_indices,
        &mc.all_cells(),
        Some(aucell_params),
        verbose,
    )
    .to_extendr()?;

    let auc_mat = Mat::from_fn(res[0].len(), res.len(), |i, j| res[j][i] as f64);
    Ok(faer_to_r_matrix(auc_mat.as_ref()))
}

/// Calculate AUCell delta scores of signed signatures (for meta cells)
///
/// @description
/// `r lifecycle::badge("experimental")`
/// See [bixverse::rs_aucell_signed()]. This version works on MetaCell counts
/// which are stored in memory directly.
///
/// @param sparse_data List. The meta cell counts, see
/// [bixverse::mc_counts_to_list()].
/// @param gs_list List of lists with `pos` and `neg`, the gene indices
/// (0-indexed!) of the two halves.
/// @param aucell_params List. The AUCell parameters, see
/// [bixverse::params_sc_aucell()].
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A matrix of meta cells x signatures.
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_mc_aucell_signed(
    sparse_data: List,
    gs_list: List,
    aucell_params: List,
    verbose: usize,
) -> Result<RMatrix<f64>> {
    let params = AucellParams::from_r_list(aucell_params)?;
    let mc = McCounts::from_r_list(sparse_data)?;
    let res = calculate_aucell_signed(
        &mc.counts()?.cells(),
        &r_list_to_sig_genes(gs_list)?,
        &mc.all_cells(),
        Some(params),
        false,
        verbose,
    )
    .to_extendr()?;
    Ok(scores_to_r_matrix(&res))
}

////////////////////
// Metacell UCell //
////////////////////

/// Calculate UCell scores in Rust (for meta cells)
///
/// @description
/// `r lifecycle::badge("experimental")`
/// See [bixverse::rs_ucell()]. This version works on MetaCell counts which are
/// stored in memory directly.
///
/// @param sparse_data List. The meta cell counts, see
/// [bixverse::mc_counts_to_list()].
/// @param gs_list List of lists, see [bixverse::rs_ucell()].
/// @param ucell_params List. The UCell parameters, see
/// [bixverse::params_sc_ucell()].
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A matrix of meta cells x signatures.
///
/// @references Andreatta and Carmona, Comput Struct Biotechnol J, 2021
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_mc_ucell(
    sparse_data: List,
    gs_list: List,
    ucell_params: List,
    verbose: usize,
) -> Result<RMatrix<f64>> {
    let params = UcellParams::from_r_list(ucell_params)?;
    let mc = McCounts::from_r_list(sparse_data)?;
    let res = calculate_ucell(
        &mc.counts()?.cells(),
        &ucell_signatures(gs_list)?,
        &mc.all_cells(),
        Some(params),
        false,
        verbose,
    )
    .to_extendr()?;
    Ok(scores_to_r_matrix(&res))
}

/////////////////////
// Metacell VISION //
/////////////////////

/// Calculate VISION pathway scores in Rust (for meta cells)
///
/// @description
/// `r lifecycle::badge("experimental")`
/// The function will take in a list of gene sets that contains lists of `"pos"`
/// and `"neg"` gene indices (0-indexed). You don't have to provide the `"neg"`,
/// but it can be useful to classify the delta of two stats (EMT, Th1; Th2) etc.
/// This version works on MetaCell counts which are stored in memory directly.
///
/// @param sparse_data List. The meta cell counts, see
/// [bixverse::mc_counts_to_list()].
/// @param gs_list Nested list. Each sublist contains the (0-indexed!) positive
/// and negative gene indices of that specific gene set.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A matrix of meta cells x vision scores per gene set.
///
/// @export
///
/// @references DeTomaso, et al., Nat. Commun., 2019
#[extendr]
fn rs_mc_vision(sparse_data: List, gs_list: List, verbose: usize) -> Result<RArray<f64, 2>> {
    let gene_signatures = r_list_to_sig_genes(gs_list)?;

    let mc = McCounts::from_r_list(sparse_data)?;

    let res = calculate_vision(
        &mc.counts()?.cells(),
        &gene_signatures,
        &mc.all_cells(),
        verbose,
    )
    .to_extendr()?;

    let vision_mat = Mat::from_fn(res.len(), res[0].len(), |i, j| res[i][j] as f64);

    Ok(faer_to_r_matrix(vision_mat.as_ref()))
}

/// ULM / MLM activity scores (for meta cells)
///
/// @description
/// `r lifecycle::badge("experimental")`
/// decoupler-style univariate (ULM) or multivariate (MLM) linear model
/// activity scores per meta cell on the normalised counts, over all genes.
/// This version works on MetaCell counts which are stored in memory directly.
///
/// @param sparse_data List. The meta cell counts, see
/// [bixverse::mc_counts_to_list()].
/// @param gs_list List. One element per set, each a list with `idx` (integer,
/// 0-indexed gene positions) and optionally `weight` (numeric, aligned with
/// `idx`; absent means weight 1).
/// @param lm_params List. With `method` (`"ulm"` or `"mlm"`), `stat` (`"t"` or
/// `"coef"`) and `p_values` (boolean).
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with the following elements
/// \itemize{
///   \item es - Numerical matrix of meta cells x sets with the scores.
///   \item p_values - Numerical matrix of meta cells x sets with the
///   two-sided p-values, or `NULL` if not requested.
/// }
///
/// @export
///
/// @keywords internal
///
/// @references Badia-i-Mompel, et al., Bioinform. Adv., 2022.
#[extendr]
fn rs_mc_lm_activity(
    sparse_data: List,
    gs_list: List,
    lm_params: List,
    verbose: usize,
) -> Result<List> {
    let mc = McCounts::from_r_list(sparse_data)?;
    let net = r_list_to_feature_set_weights(gs_list, mc.shape().1)?;
    let params = LmActivityParams::from_r_list(lm_params)?;

    let res = calculate_lm_activity(
        &mc.counts()?.cells(),
        &net,
        &mc.all_cells(),
        Some(params),
        verbose,
    )
    .to_extendr()?;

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

/// Calculate VISION pathway scores with auto-correlation (for meta cells)
///
/// @description
/// `r lifecycle::badge("experimental")`
/// The function will take in a list of gene sets that contains lists of `"pos"`
/// and `"neg"` gene indices (0-indexed). You don't have to provide the `"neg"`,
/// but it can be useful to classify the delta of two stats (EMT, Th1; Th2) etc.
/// Additionally, it will take a random gene list and calculate an
/// auto-correlation score based on Geary's C to identify pathways that show
/// significant patterns on the kNN graph generated on the provided embedding.
/// This version works on MetaCell counts which are stored in memory directly.
///
/// @param sparse_data List. The meta cell counts, see
/// [bixverse::mc_counts_to_list()].
/// @param embd Numerical matrix. The embedding matrix to use to generate the
/// kNN graph. Needs to be of the same order/length as the meta cells in
/// `sparse_data`.
/// @param knn_data Optional list. This contains pre-computed kNN data
/// (`indices`, `dist`, `k`) and the `dist_metric` it was built with. The user
/// has to ensure consistency! If provided, this will be used rather than a
/// graph built from the parameter list.
/// @param gs_list Nested list. Each sublist contains the (0-indexed!) positive
/// and negative gene indices of that specific gene set.
/// @param random_gs_list Double-nested list. The outer list represents the
/// clusters of gene sets and the inner list represents the permutations
/// within that cluster.
/// @param vision_params List. The kNN parameters, only read when no
/// `knn_data` is provided.
/// @param cluster_membership Integer vector. 1-indexed(!) position in
/// `random_gs_list` of the permuted cluster each gene set belongs to.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
/// @param seed Integer. Random seed for reproducibility.
///
/// @returns A list with the following items:
/// \itemize{
///   \item autocor_res - List with `auto_cor` (1 - Geary's C), `p_val` and
///   `fdr`, one entry per gene set.
///   \item vision_mat - A matrix of meta cells x vision scores per gene set.
/// }
///
/// @export
///
/// @references DeTomaso, et al., Nat. Commun., 2019
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_mc_vision_with_autocorrelation(
    sparse_data: List,
    embd: RMatrix<f64>,
    knn_data: Nullable<List>,
    gs_list: List,
    random_gs_list: List,
    vision_params: List,
    cluster_membership: Vec<i32>,
    verbose: usize,
    seed: usize,
) -> extendr_api::Result<List> {
    let verbosity = parse_verbosity_level(verbose);
    let mc = McCounts::from_r_list(sparse_data)?;
    let (n_metacells, _) = mc.shape();

    if embd.nrows() != n_metacells {
        return Err(Error::Other(format!(
            "The embedding has {} rows but there are {} meta cells",
            embd.nrows(),
            n_metacells
        )));
    }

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

    let counts = mc.counts()?;
    let all_cells = mc.all_cells();
    let res = vision_with_autocorrelation(
        |sigs: &[SignatureGenes]| calculate_vision(&counts.cells(), sigs, &all_cells, verbose),
        &signatures,
        &random_by_cluster,
        &cluster_membership.r_int_convert_shift(),
        knn,
        verbose,
    )
    .to_extendr()?;

    Ok(vision_autocor_to_r_list(res))
}

//////////////////////
// Metacell HotSpot //
//////////////////////

/// Calculate gene spatial auto-correlations (for meta cells)
///
/// @description
/// `r lifecycle::badge("experimental")`
/// This function implements the HotSpot auto-correlation functionality and
/// will return to what extent a given gene shows auto-correlation in the
/// kNN-graph over the meta cells. For details see DeTomaso, et al. This version
/// works on MetaCell counts which are stored in memory directly. There is no
/// streaming variant: streaming bounds disk re-reads, which is not a problem
/// an in-memory matrix has.
///
/// @param sparse_data List. The meta cell counts, see
/// [bixverse::mc_counts_to_list()].
/// @param embd Numerical matrix. The embedding matrix from which to generate
/// the kNN graph. Needs one row per entry of `cells_to_keep`.
/// @param knn_data Optional list. This contains pre-computed kNN data
/// (`indices`, `dist`, `k`) and the `dist_metric` it was built with. The user
/// has to ensure consistency! If provided, this will be used rather than a
/// graph built from the parameter list.
/// @param hotspot_params List. The HotSpot parameter list. The kNN parameters
/// are only read when no `knn_data` is provided.
/// @param cells_to_keep Integer vector. 0-index vector indicating which meta
/// cells to include in the analysis. Ensure that this is of same order/length
/// as the embedding matrix.
/// @param genes_to_use Integer vector. 0-index vector indicating which genes
/// to include.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
/// @param seed Integer. Random seed for reproducibility.
///
/// @returns A list with the following elements.
/// \itemize{
///   \item gene_idx - 0-based integer indicating the gene index.
///   \item gearys_c - Geary's C calculation for the autocorrelation
///   coefficient.
///   \item z_score - Z-score of the auto-correlation.
///   \item pval - P-value derived from the Z-score.
///   \item fdr - False discovery rate based on the p-value.
/// }
///
/// @export
///
/// @references DeTomaso, et al., Cell Systems, 2021
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_mc_hotspot_autocor(
    sparse_data: List,
    embd: RMatrix<f64>,
    knn_data: Nullable<List>,
    hotspot_params: List,
    cells_to_keep: Vec<i32>,
    genes_to_use: Vec<i32>,
    verbose: usize,
    seed: usize,
) -> extendr_api::Result<List> {
    assert!(
        embd.nrows() == cells_to_keep.len(),
        "The embedding matrix need to have the same nrow as the the cells to use."
    );

    let verbosity = parse_verbosity_level(verbose);
    let hotspot_params = HotSpotParams::from_r_list(hotspot_params)?;

    let embd = r_matrix_to_faer_fp32(&embd);
    let cells_to_keep = cells_to_keep.r_int_convert();
    let genes_to_use = genes_to_use.r_int_convert();

    let (knn_indices, knn_dist) = resolve_knn_graph(
        knn_data,
        embd.as_ref(),
        &hotspot_params.knn_params,
        seed,
        verbosity,
    )?;

    let mc = McCounts::from_r_list(sparse_data)?;
    let counts = mc.counts()?;
    let (gene_reader, cell_reader) = (counts.genes(), counts.cells());

    let res: HotSpotGeneRes = Hotspot::new(
        &gene_reader,
        &cell_reader,
        &cells_to_keep,
        &knn_indices,
        &knn_dist,
        Some(hotspot_params.graph_params),
    )
    .to_extendr()?
    .compute_all_genes(
        &genes_to_use,
        &hotspot_params.model,
        hotspot_params.normalise,
        verbose,
    )
    .to_extendr()?;

    Ok(list!(
        gene_idx = res.gene_idx,
        gearys_c = res.c,
        z_score = res.z,
        pval = res.pval,
        fdr = res.fdr
    ))
}

/// Calculate gene to gene spatial correlations (for meta cells)
///
/// @description
/// `r lifecycle::badge("experimental")`
/// This function implements the HotSpot gene <> gene local correlation
/// functionality from HotSpot, see DeTomaso, et al. This version works on
/// MetaCell counts which are stored in memory directly.
///
/// Three dense metacells x genes blocks are live at once, so keep
/// `genes_to_use` to the panel actually of interest rather than the whole
/// transcriptome.
///
/// @param sparse_data List. The meta cell counts, see
/// [bixverse::mc_counts_to_list()].
/// @param embd Numerical matrix. The embedding matrix from which to generate
/// the kNN graph. Needs one row per entry of `cells_to_keep`.
/// @param knn_data Optional list. This contains pre-computed kNN data
/// (`indices`, `dist`, `k`) and the `dist_metric` it was built with. The user
/// has to ensure consistency! If provided, this will be used rather than a
/// graph built from the parameter list.
/// @param hotspot_params List. The HotSpot parameter list. The kNN parameters
/// are only read when no `knn_data` is provided; `normalise` is unused on this
/// path.
/// @param cells_to_keep Integer vector. 0-index vector indicating which meta
/// cells to include in the analysis. Ensure that this is of same order/length
/// as the embedding matrix.
/// @param genes_to_use Integer vector. 0-index vector indicating which genes
/// to include.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
/// @param seed Integer. Random seed for reproducibility.
///
/// @returns A list with the following elements.
/// \itemize{
///   \item cor - The genes x genes local correlation matrix, in the order of
///   `genes_to_use`.
///   \item z - The Z-scores of these local correlations, same shape.
/// }
///
/// @export
///
/// @references DeTomaso, et al., Cell Systems, 2021
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_mc_hotspot_gene_cor(
    sparse_data: List,
    embd: RMatrix<f64>,
    knn_data: Nullable<List>,
    hotspot_params: List,
    cells_to_keep: Vec<i32>,
    genes_to_use: Vec<i32>,
    verbose: usize,
    seed: usize,
) -> extendr_api::Result<List> {
    assert!(
        embd.nrows() == cells_to_keep.len(),
        "The embedding matrix need to have the same nrow as the the cells to use."
    );

    let verbosity = parse_verbosity_level(verbose);
    let hotspot_params = HotSpotParams::from_r_list(hotspot_params)?;

    let embd = r_matrix_to_faer_fp32(&embd);
    let cells_to_keep = cells_to_keep.r_int_convert();
    let genes_to_use = genes_to_use.r_int_convert();

    let (knn_indices, knn_dist) = resolve_knn_graph(
        knn_data,
        embd.as_ref(),
        &hotspot_params.knn_params,
        seed,
        verbosity,
    )?;

    let mc = McCounts::from_r_list(sparse_data)?;
    let counts = mc.counts()?;
    let (gene_reader, cell_reader) = (counts.genes(), counts.cells());

    let res: HotSpotPairRes = Hotspot::new(
        &gene_reader,
        &cell_reader,
        &cells_to_keep,
        &knn_indices,
        &knn_dist,
        Some(hotspot_params.graph_params),
    )
    .to_extendr()?
    .compute_gene_cor(&genes_to_use, &hotspot_params.model, verbose)
    .to_extendr()?;

    Ok(list!(
        cor = faer_to_r_matrix(res.cor.as_ref()),
        z = faer_to_r_matrix(res.z_scores.as_ref())
    ))
}

/////////
// NMF //
/////////

/// Run NMF (HALS) on MetaCells
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Assumes that the sparse data is pre-filtered for the cells/genes you wish
/// to include. Indices in the sparse data need to be 0-indexed.
///
/// @param sparse_data List. The meta cell counts, see
/// [bixverse::mc_counts_to_list()].
/// @param k Integer. Number of latent factors to return.
/// @param preprocessing String. One of `c("none", "sd", "sqrt_sd")`.
/// @param use_second_layer Boolean. Run on the normalised counts, else on the
/// raw ones.
/// @param nmf_hals_params Named list. Contains the NMF parameters, see
/// [bixverse::params_nmf_hals()].
/// @param seed Integer. Random seed for initialisation.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with the following items
/// \itemize{
///   \item w - The `W` matrix of shape `n_meta_cells x k`.
///   \item h - The `H` matrix of shape `k x n_genes`.
///   \item final_loss - Final squared Frobenius reconstruction loss.
///   \item n_iter - Number of iterations the algorithm ran for.
///   \item converged - Did the NMF algorithm converge.
/// }
///
/// @export
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_nmf_single_mc(
    sparse_data: List,
    k: usize,
    preprocessing: &str,
    use_second_layer: bool,
    nmf_hals_params: List,
    seed: usize,
    verbose: usize,
) -> Result<List> {
    let sparse = McCounts::from_r_list(sparse_data)?.into_sparse()?;
    let nmf_hals_opt: HalsOpts<f32> = hals_opts_from_r_list(nmf_hals_params, seed)?;
    let nmf_res = nmf_single_run_sparse(
        sparse,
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

/// Run multiple NMF (HALS) restarts on MetaCells
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Assumes that the sparse data is pre-filtered for the cells/genes you wish
/// to include. Indices in the sparse data need to be 0-indexed.
///
/// @param sparse_data List. The meta cell counts, see
/// [bixverse::mc_counts_to_list()].
/// @param k Integer. Number of latent factors per run.
/// @param preprocessing String. One of `c("none", "sd", "sqrt_sd")`.
/// @param use_second_layer Boolean. Run on the normalised counts, else on the
/// raw ones.
/// @param nmf_hals_params Named list. Contains the NMF parameters, see
/// [bixverse::params_nmf_hals()]. The `nmf_init` field is ignored, restarts
/// always use random initialisation.
/// @param n_runs Integer. Number of random restarts.
/// @param seed Integer. Base random seed. Run `i` uses `seed + i`.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with the following items
/// \itemize{
///   \item w_all - Column-bound `W` matrices across all runs, shape
///   `n_meta_cells x (k * n_runs)`.
///   \item h_per_run - List of `H` matrices, each `k x n_genes`.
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
fn rs_nmf_multi_mc(
    sparse_data: List,
    k: usize,
    preprocessing: &str,
    use_second_layer: bool,
    nmf_hals_params: List,
    n_runs: usize,
    seed: usize,
    verbose: usize,
) -> Result<List> {
    let sparse = McCounts::from_r_list(sparse_data)?.into_sparse()?;
    let nmf_hals_opt: HalsOpts<f32> = hals_opts_from_r_list(nmf_hals_params, seed)?;
    let nmf_res = nmf_multiple_run_sparse(
        sparse,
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

/// Run consensus NMF on MetaCells
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Runs `n_runs` HALS NMF restarts, pools their components, drops unstable
/// ones by local density, k-means clusters the survivors and refits the
/// partner factor against the per-cluster median. Assumes that the sparse data
/// is pre-filtered for the cells/genes you wish to include. Indices in the
/// sparse data need to be 0-indexed.
///
/// @param sparse_data List. The meta cell counts, see
/// [bixverse::mc_counts_to_list()].
/// @param k Integer. Number of latent factors. Must be at least 2.
/// @param preprocessing String. One of `c("none", "sd", "sqrt_sd")`.
/// @param use_second_layer Boolean. Run on the normalised counts, else on the
/// raw ones.
/// @param nmf_hals_params Named list. Contains the NMF parameters, see
/// [bixverse::params_nmf_hals()]. The `nmf_init` field is ignored, restarts
/// always use random initialisation.
/// @param nmf_consensus_params Named list. Contains the consensus parameters,
/// see [bixverse::params_nmf_consensus()].
/// @param n_runs Integer. Number of restarts. Must be at least 2.
/// @param seed Integer. Base random seed. Restart `i` uses `seed + i`.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with the following items
/// \itemize{
///   \item w - The left factor matrix (n_meta_cells x k)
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
fn rs_nmf_consensus_mc(
    sparse_data: List,
    k: usize,
    preprocessing: &str,
    use_second_layer: bool,
    nmf_hals_params: List,
    nmf_consensus_params: List,
    n_runs: usize,
    seed: usize,
    verbose: usize,
) -> Result<List> {
    let sparse = McCounts::from_r_list(sparse_data)?.into_sparse()?;
    let nmf_hals_opt: HalsOpts<f32> = hals_opts_from_r_list(nmf_hals_params, seed)?;
    let consensus_opt: ConsensusParams<f32> = ConsensusParams::from_r_list(nmf_consensus_params)?;
    let nmf_res = nmf_consensus_run_sparse(
        sparse,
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
/// memory. Pick the k where stability is high and the error curve has not yet
/// flattened, then call [rs_nmf_consensus_mc()] there. Assumes that the sparse
/// data is pre-filtered for the cells/genes you wish to include. Indices in the
/// sparse data need to be 0-indexed.
///
/// @param sparse_data List. The meta cell counts, see
/// [bixverse::mc_counts_to_list()].
/// @param k_range Integer vector. Ranks to evaluate, every entry at least 2.
/// @param preprocessing String. One of `c("none", "sd", "sqrt_sd")`.
/// @param use_second_layer Boolean. Run on the normalised counts, else on the
/// raw ones.
/// @param nmf_hals_params Named list. Contains the NMF parameters, see
/// [bixverse::params_nmf_hals()].
/// @param nmf_consensus_params Named list. Contains the consensus parameters,
/// see [bixverse::params_nmf_consensus()].
/// @param n_runs Integer. Number of restarts per k. Must be at least 2.
/// @param seed Integer. Base random seed. The i-th k uses `seed + i * n_runs`.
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
fn rs_nmf_k_sweep_mc(
    sparse_data: List,
    k_range: &[i32],
    preprocessing: &str,
    use_second_layer: bool,
    nmf_hals_params: List,
    nmf_consensus_params: List,
    n_runs: usize,
    seed: usize,
    verbose: usize,
) -> Result<List> {
    let sparse = McCounts::from_r_list(sparse_data)?.into_sparse()?;
    let k_range = k_range.r_int_convert();
    let nmf_hals_opt: HalsOpts<f32> = hals_opts_from_r_list(nmf_hals_params, seed)?;
    let consensus_opt: ConsensusParams<f32> = ConsensusParams::from_r_list(nmf_consensus_params)?;
    let sweep_res = nmf_k_sweep_run_sparse(
        sparse,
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
// DIALOGUE //
//////////////

/// Run DIALOGUE over meta cells
///
/// @description
/// `r lifecycle::badge("experimental")`
/// The meta cell entry point into DIALOGUE, see [rs_dialogue_sc()] for what the
/// method does. This is a shim rather than a second implementation: everything
/// DIALOGUE asks of the expression matrix is per-gene, so the in-memory matrix
/// is wrapped as a gene-major reader and the same core runs.
///
/// Only the normalised counts are read.
///
/// Meta cells are already aggregates, so the sample a meta cell belongs to has
/// to be unambiguous: build them within samples, not across them. The random
/// intercept in stage two is over samples, and a meta cell straddling two of
/// them has no well-defined level.
///
/// @param sparse_data List. The meta cell counts, see
/// [bixverse::mc_counts_to_list()].
/// @param cell_type_indices List of integer vectors. 0-indexed(!) positions of
/// the meta cells belonging to each cell type. At least two cell types are
/// needed.
/// @param features List of numeric matrices, one per cell type, shaped
/// `n_metacells_in_type x k_i` with rows aligned to `cell_type_indices`. Needs
/// at least two columns per cell type.
/// @param sample_ids Integer vector. 0-indexed(!) sample code per meta cell,
/// over all meta cells rather than per cell type.
/// @param cell_quality Numeric vector. Quality covariate per meta cell, indexed
/// the same way as `sample_ids`.
/// @param gene_indices Integer vector. 0-indexed(!) positions of the genes to
/// consider when building signatures.
/// @param dialogue_params Named list. Contains the DIALOGUE parameters across
/// all three stages, see [params_dialogue_pmd()], [params_dialogue_hlm()] and
/// [params_dialogue_refine()]. The three blocks share one flat list.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list, identical in shape to [rs_dialogue_sc()].
///
/// @references Jerby-Arnon & Regev, Nature Biotechnology, 2022
///
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_mc_dialogue(
    sparse_data: List,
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

    let mc = McCounts::from_r_list(sparse_data)?;

    let res = dialogue_run(
        &mc.counts()?.genes(),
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

///////////////////////
// Metacell NEBULA   //
///////////////////////

/// Fit the NEBULA negative binomial gamma mixed model over meta cells
///
/// @description
/// `r lifecycle::badge("experimental")`
/// The arithmetic is the single cell one verbatim, only the counts come from
/// memory rather than the streamed store. What changes is the interpretation:
/// the cell-level overdispersion becomes the spread between aggregates within
/// a subject, not between cells, so it is smaller and absorbs whatever the
/// aggregation smoothed away. The subject-level term keeps its meaning. Do not
/// compare the two against a single cell run.
///
/// @param sparse_data List. The meta cell counts, see
/// [bixverse::mc_counts_to_list()].
/// @param metacells_to_keep Integer vector. 0-indexed(!) positions of the
/// meta cells to analyse, in any order. Must not hold duplicates.
/// @param gene_indices Integer vector. 0-indexed(!) positions of the genes to
/// fit.
/// @param subject_ids Integer vector. 0-indexed(!) subject label per meta
/// cell. One entry per row of `sparse_data`, not per element of
/// `metacells_to_keep`.
/// @param design Numeric matrix. Predictors of meta cells x coefficients, rows
/// aligned to `metacells_to_keep` and including an intercept.
/// @param offset Optional numeric vector. Strictly positive scaling factor per
/// selected meta cell. `NULL` uses the aggregated library sizes.
/// @param nebula_params Named list. The NEBULA parameters, see
/// [bixverse::params_nebula()], plus either `coef` (a 0-indexed(!) coefficient)
/// or `contrast` (one weight per coefficient).
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with the same elements [bixverse::rs_nebula_sc()] returns.
///
/// @references He, et al., Commun Biol, 2021
///
/// @export
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_nebula_mc(
    sparse_data: List,
    metacells_to_keep: Vec<i32>,
    gene_indices: Vec<i32>,
    subject_ids: Vec<i32>,
    design: RMatrix<f64>,
    offset: Nullable<Vec<f64>>,
    nebula_params: List,
    verbose: usize,
) -> Result<List> {
    let metacells_to_keep: Vec<usize> = metacells_to_keep.r_int_convert();
    let gene_indices: Vec<usize> = gene_indices.r_int_convert();
    let subject_ids: Vec<usize> = subject_ids.r_int_convert();

    let n_coef = design.ncols();
    // Column-major out of R, row-major into `run_nebula`.
    let design = mat_to_flat_row_major(r_matrix_to_faer(&design));

    let params = NebulaScParams::from_r_list(nebula_params)?;
    let mc = McCounts::from_r_list(sparse_data)?;
    let counts = mc.counts()?;

    let offset = match offset {
        Nullable::NotNull(o) => Some(o),
        Nullable::Null => None,
    };

    let res = run_nebula(
        &counts.genes(),
        &counts.cells(),
        &metacells_to_keep,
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
