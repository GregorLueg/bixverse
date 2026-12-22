//! scSLIDE (Jiang, et al., Cell, 2026): landmark densities per sample and the
//! diffusion map over the samples.

use bixverse_r::prelude::*;
use bixverse_r::single_cell::sc_analysis::scslide::{
    landmark_counts, run_scslide, sample_diffusion_map, SampleDmParams, ScSlideParams,
};
use extendr_api::*;

////////////////////
// extendr Module //
////////////////////

extendr_module! {
    mod r_sc_scslide;
    fn rs_scslide;
    fn rs_scslide_landmark_counts;
    fn rs_scslide_diffusion_map;
}

/////////////
// Helpers //
/////////////

/// A row-major buffer as an R matrix
///
/// ### Params
///
/// * `data` - The values, `nrow * ncol`
/// * `nrow` - Number of rows
/// * `ncol` - Number of columns
///
/// ### Returns
///
/// The matrix.
fn row_major_to_r(data: &[f64], nrow: usize, ncol: usize) -> RMatrix<f64> {
    RMatrix::new_matrix(nrow, ncol, |r, c| data[r * ncol + c])
}

/// The landmarks per cell as an R matrix
///
/// ### Params
///
/// * `rows` - Landmarks per cell
/// * `k` - Landmarks every cell must have
///
/// ### Returns
///
/// The cells x k matrix, or an error naming the first cell of another length.
fn cell_landmarks_to_r(rows: &[Vec<usize>], k: usize) -> Result<RMatrix<i32>> {
    if let Some((i, r)) = rows.iter().enumerate().find(|(_, r)| r.len() != k) {
        return Err(Error::Other(format!(
            "Cell {} has {} landmarks, expected k_count = {k}.",
            i + 1,
            r.len()
        )));
    }
    Ok(RMatrix::new_matrix(rows.len(), k, |r, c| rows[r][c] as i32))
}

/////////////
// scSLIDE //
/////////////

/// Landmark densities per sample
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Sketches the samples, fits a PLS against the phenotype, draws landmark
/// cells and counts each cell against its nearest landmarks.
///
/// @param f_path String. Path to the `counts_cells.bin` file.
/// @param cells_to_keep Integer. The cells to use (0-indexed!).
/// @param samples Integer. Sample per cell (0-indexed!).
/// @param y_sample Numeric matrix of samples x phenotype columns.
/// @param cell_types Optional integer. Cell type per cell (0-indexed!).
/// @param hvg Integer. The highly variable genes (0-indexed!).
/// @param embd Numeric matrix. The cell embedding.
/// @param scslide_params List. See [bixverse::params_scslide()].
/// @param seed Integer. Seed.
/// @param verbose Boolean. Controls verbosity.
///
/// @returns A list with `landmarks` (positions into the cells), `counts`
/// (landmarks x samples), `cell_landmarks` (cells x k_count), `pls_embedding`,
/// `sample_folds`, `training_cells` and `pls_genes` (one vector per fold). All
/// indices are 0-indexed.
///
/// @references Jiang, et al., Cell, 2026
///
/// @export
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_scslide(
    f_path: &str,
    cells_to_keep: Vec<i32>,
    samples: Vec<i32>,
    y_sample: RMatrix<f64>,
    cell_types: Option<Vec<i32>>,
    hvg: Vec<i32>,
    embd: RMatrix<f64>,
    scslide_params: List,
    seed: usize,
    verbose: bool,
) -> Result<List> {
    let params = ScSlideParams::from_r_list(scslide_params)?;
    let y = r_matrix_to_faer(&y_sample);
    let embd = r_matrix_to_faer_fp32(&embd);
    let cell_types = cell_types.map(|x| x.r_int_convert());
    let reader = ParallelSparseReader::new(f_path).to_extendr()?;

    let res = run_scslide(
        &reader,
        &cells_to_keep.r_int_convert(),
        &samples.r_int_convert(),
        y,
        cell_types.as_deref(),
        &hvg.r_int_convert(),
        embd.as_ref(),
        &params,
        seed,
        verbose,
    )
    .to_extendr()?;

    let n_landmarks = res.landmarks.len();
    let pls_genes: List = res
        .pls_genes
        .into_iter()
        .map(|g| g.r_int_convert())
        .collect::<Vec<_>>()
        .into_iter()
        .collect();

    Ok(list!(
        landmarks = res.landmarks.r_int_convert(),
        counts = row_major_to_r(&res.counts, n_landmarks, y_sample.nrows()),
        cell_landmarks = cell_landmarks_to_r(&res.cell_landmarks, params.k_count)?,
        pls_embedding = faer_to_r_matrix(res.pls_embedding.as_ref()),
        sample_folds = res.donor_folds.r_int_convert(),
        training_cells = res.training_cells.r_int_convert(),
        pls_genes = pls_genes
    ))
}

/// Landmark densities per sample from two embeddings
///
/// @description
/// `r lifecycle::badge("experimental")`
/// The counting step of [bixverse::rs_scslide()] on its own.
///
/// @param embd_one Numeric matrix. First modality, cells x dimensions.
/// @param embd_two Numeric matrix. Second modality, cells x dimensions.
/// @param landmarks Integer. The landmarks as rows (0-indexed!).
/// @param samples Integer. Sample per cell (0-indexed!).
/// @param n_samples Integer. Number of samples.
/// @param scslide_params List. See [bixverse::params_scslide()].
/// @param seed Integer. Seed.
///
/// @returns A list with `counts` (landmarks x samples) and `cell_landmarks`
/// (cells x k_count, 0-indexed).
///
/// @references Jiang, et al., Cell, 2026
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_scslide_landmark_counts(
    embd_one: RMatrix<f64>,
    embd_two: RMatrix<f64>,
    landmarks: Vec<i32>,
    samples: Vec<i32>,
    n_samples: usize,
    scslide_params: List,
    seed: usize,
) -> Result<List> {
    let params = ScSlideParams::from_r_list(scslide_params)?;
    let one = r_matrix_to_faer_fp32(&embd_one);
    let two = r_matrix_to_faer_fp32(&embd_two);
    let n_landmarks = landmarks.len();

    let (counts, cell_landmarks) = landmark_counts(
        one.as_ref(),
        two.as_ref(),
        &landmarks.r_int_convert(),
        &samples.r_int_convert(),
        n_samples,
        &params,
        seed,
    )
    .to_extendr()?;

    Ok(list!(
        counts = row_major_to_r(&counts, n_landmarks, n_samples),
        cell_landmarks = cell_landmarks_to_r(&cell_landmarks, params.k_count)?
    ))
}

/// Diffusion map over the samples
///
/// @description
/// `r lifecycle::badge("experimental")`
/// Chi-squared residuals of the landmark x sample counts, scaled per landmark,
/// then a diffusion map over the samples with cosine distance.
///
/// @param counts Numeric matrix of landmarks x samples.
/// @param dm_params List. See [bixverse::params_sample_dm()].
/// @param seed Integer. Seed.
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with `residuals` (landmarks x samples) and `dcs` (samples x
/// components).
///
/// @references Coifman and Lafon, Appl Comput Harmon Anal, 2006; Jiang, et
/// al., Cell, 2026
///
/// @export
///
/// @keywords internal
#[extendr]
fn rs_scslide_diffusion_map(
    counts: RMatrix<f64>,
    dm_params: List,
    seed: usize,
    verbose: usize,
) -> Result<List> {
    let params = SampleDmParams::from_r_list(dm_params)?;
    let (n_landmarks, n_samples) = (counts.nrows(), counts.ncols());
    let col_major = counts.data();
    let row_major: Vec<f64> = (0..n_landmarks)
        .flat_map(|r| (0..n_samples).map(move |c| col_major[c * n_landmarks + r]))
        .collect();

    let res = sample_diffusion_map(&row_major, n_landmarks, n_samples, &params, seed, verbose)
        .to_extendr()?;

    Ok(list!(
        residuals = row_major_to_r(&res.residuals, n_landmarks, n_samples),
        dcs = faer_to_r_matrix(res.dcs.as_ref())
    ))
}
