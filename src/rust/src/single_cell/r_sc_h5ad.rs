//! h5ad and AnnData Zarr export through `bixverse-sc-export`.

use extendr_api::*;
use std::collections::HashMap;
use std::path::Path;

use bixverse_r::prelude::*;
use bixverse_r::single_cell::sc_export::ad_export::{
    save_store_with, AdFormat, AdParts, Column, ColumnData, CountLayer, CsMatI, DenseMatrix,
    Embeddings, LevelType, ObsTable, SaveParams, UnsTable, VarTable, Varm,
};

/// gzip level of the numeric h5ad datasets, the one the rhdf5 writers used.
const H5AD_COMPRESSION: u8 = 6;

/////////////
// extendR //
/////////////

extendr_module! {
    mod r_sc_h5ad;
    fn rs_save_h5ad;
}

/////////////
// Helpers //
/////////////

/// Error unless a length matches the axis it belongs to
///
/// ### Params
///
/// * `what` - Name of the input, for the error message.
/// * `got` - Its length.
/// * `expected` - The length of the axis.
///
/// ### Returns
///
/// `Ok(())` if the lengths match.
fn check_len(what: &str, got: usize, expected: usize) -> Result<()> {
    if got == expected {
        Ok(())
    } else {
        Err(Error::Other(format!(
            "{what} has length {got}, expected {expected}."
        )))
    }
}

/// Unwrap the data of an R column, missing values included
///
/// ### Params
///
/// * `name` - Column name, for the error message.
/// * `data` - The result of one of the `as_*` accessors.
///
/// ### Returns
///
/// The data. Unlike the `TryFrom` conversions, which reject any `NA`, this
/// keeps them: `NA` codes, `NaN` and `"NA"` strings are all valid h5ad values.
fn na_ok<T>(name: &str, data: Option<T>) -> Result<T> {
    data.ok_or_else(|| Error::Other(format!("Column '{name}' could not be read.")))
}

/// Translate an R factor into an scx categorical
///
/// ### Params
///
/// * `name` - Column name, for error messages.
/// * `x` - The factor.
///
/// ### Returns
///
/// The categorical column data.
fn factor_to_categorical(name: &str, x: &Robj) -> Result<ColumnData> {
    let levels = x
        .get_attrib("levels")
        .and_then(|l| l.as_string_vector())
        .ok_or_else(|| Error::Other(format!("Factor '{name}' has no levels.")))?;
    let codes = na_ok(name, x.as_integer_slice())?
        .iter()
        // TODO: replace with an NA mask, see `r_list_to_columns`
        // `NA_integer_` becomes u32::MAX, which scx narrows to -1, the anndata
        // code for a missing value, in every code width
        .map(|&c| {
            if c == i32::MIN {
                u32::MAX
            } else {
                (c - 1) as u32
            }
        })
        .collect();
    Ok(ColumnData::Categorical {
        codes,
        levels,
        ordered: false,
        level_type: LevelType::Str,
    })
}

/// Translate a named R list of columns into scx columns
///
/// ### Params
///
/// * `cols` - Named list of factor, double, integer, logical or character
///   vectors. The R side decides the encoding; this only maps the types.
/// * `n` - Length every column must have.
///
/// ### Returns
///
/// The columns in list order.
fn r_list_to_columns(cols: List, n: usize) -> Result<Vec<Column>> {
    cols.iter()
        .map(|(name, x)| {
            let data = match x.rtype() {
                Rtype::Integers if x.inherits("factor") => factor_to_categorical(name, &x)?,
                Rtype::Integers => ColumnData::Int(na_ok(name, x.as_integer_slice())?.to_vec()),
                Rtype::Doubles => ColumnData::Float(na_ok(name, x.as_real_slice())?.to_vec()),
                Rtype::Logicals => ColumnData::Bool(
                    na_ok(name, x.as_logical_slice())?
                        .iter()
                        .map(|b| b.is_true())
                        .collect(),
                ),
                Rtype::Strings => ColumnData::String(na_ok(name, x.as_string_vector())?),
                _ => {
                    return Err(Error::Other(format!(
                        "Column '{name}' has a type with no h5ad encoding."
                    )))
                }
            };
            check_len(&format!("Column '{name}'"), data.len(), n)?;
            // TODO: pass NA masks (scx >= 0.4 `Column::with_missing`) to write
            // pandas nullable columns instead of the R-side workarounds
            Ok(Column::new(name, data))
        })
        .collect()
}

/// Translate a named R list of double matrices into row-major scx matrices
///
/// ### Params
///
/// * `mats` - Named list of numeric matrices.
/// * `n` - Number of rows every matrix must have.
///
/// ### Returns
///
/// A map from name to the row-major matrix.
fn r_list_to_dense(mats: List, n: usize) -> Result<HashMap<String, DenseMatrix>> {
    mats.iter()
        .map(|(name, x)| {
            let mat = RMatrix::<f64>::try_from(x)?;
            let (nrow, ncol) = (mat.nrows(), mat.ncols());
            check_len(&format!("Matrix '{name}'"), nrow, n)?;
            let col_major = mat.data();
            let data = (0..nrow)
                .flat_map(|i| (0..ncol).map(move |j| col_major[i + j * nrow]))
                .collect();
            Ok((
                name.to_string(),
                DenseMatrix {
                    shape: (nrow, ncol),
                    data,
                },
            ))
        })
        .collect()
}

/// Translate an R CSR list into a square sprs matrix
///
/// ### Params
///
/// * `name` - Matrix name, for error messages.
/// * `x` - List with `indptr`, `indices` (0-indexed) and `data`.
/// * `n` - Number of rows and columns.
///
/// ### Returns
///
/// The validated CSR matrix.
fn r_list_to_csr(name: &str, x: Robj, n: usize) -> Result<CsMatI<f32, u32>> {
    let csr = List::try_from(x)?;
    let get_u32 = |key: &str| -> Result<Vec<u32>> {
        Ok(<&[i32]>::try_from(&csr.dollar(key)?)?
            .iter()
            .map(|&i| i as u32)
            .collect())
    };
    let data = <&[f64]>::try_from(&csr.dollar("data")?)?
        .iter()
        .map(|&v| v as f32)
        .collect();
    CsMatI::try_new((n, n), get_u32("indptr")?, get_u32("indices")?, data)
        .map_err(|(_, _, _, e)| Error::Other(format!("obsp '{name}': {e}")))
}

//////////
// h5ad //
//////////

// No `export-zarr` on Windows, see Cargo.toml.
#[cfg(not(windows))]
fn zarr_format() -> Result<AdFormat> {
    Ok(AdFormat::Zarr)
}

#[cfg(windows)]
fn zarr_format() -> Result<AdFormat> {
    Err(extendr_api::Error::Other(
        "Zarr export is not available on Windows. Use save_h5ad().".into(),
    ))
}

/// Write a single cell experiment to h5ad or AnnData Zarr
///
/// @description
/// Streams the counts out of the cell-based binary file, cell batch by cell
/// batch, into a spec-compliant h5ad file (or an AnnData Zarr v3 store) via
/// `bixverse-sc-export`, together with the obs and var tables, dense
/// embeddings and sparse cell x cell graphs supplied from R. Counts are stored
/// as `float32`. All inputs are checked before the output is created.
///
/// @param f_path_cells String. Path to the `counts_cells.bin` file.
/// @param h5_path String. Path of the h5ad file or Zarr directory to create.
/// @param cell_indices Integer vector. The cells to write (0-indexed!), in
/// the order they shall appear in the file.
/// @param norm Boolean. Write the normalised instead of the raw counts.
/// @param obs_index Character vector. One name per cell.
/// @param obs Named list. The obs columns, see the R wrapper for the types.
/// @param var_index Character vector. One name per written gene.
/// @param var Named list. The var columns.
/// @param obsm Named list of numeric matrices with one row per cell.
/// @param varm Named list of numeric matrices with one row per written gene.
/// @param obsp Named list of CSR matrices, each a list with `indptr`,
/// `indices` (0-indexed) and `data`.
/// @param uns_json String. JSON object written to `uns`.
/// @param chunk_size Integer. Number of cells per streaming batch.
/// @param zarr Boolean. Write an AnnData Zarr store instead of an h5ad file.
/// @param gene_indices Optional integer vector. The genes to write
/// (0-indexed!), in output order. `NULL` writes every gene.
/// @param layer_names Character vector. Names of the extra layers.
/// @param layer_norm Boolean vector. Whether each layer holds the normalised
/// instead of the raw counts.
///
/// @returns Invisible `NULL`.
///
/// @export
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_save_h5ad(
    f_path_cells: &str,
    h5_path: &str,
    cell_indices: &[i32],
    norm: bool,
    obs_index: Vec<String>,
    obs: List,
    var_index: Vec<String>,
    var: List,
    obsm: List,
    varm: List,
    obsp: List,
    uns_json: &str,
    chunk_size: usize,
    zarr: bool,
    gene_indices: Nullable<Vec<i32>>,
    layer_names: Vec<String>,
    layer_norm: Logicals,
) -> Result<()> {
    check_len("layer_norm", layer_norm.len(), layer_names.len())?;
    let count_layer = |norm: bool| {
        if norm {
            CountLayer::Norm
        } else {
            CountLayer::Raw
        }
    };
    let cell_indices = cell_indices.r_int_convert();
    let gene_indices = gene_indices.into_option().map(|g| g.r_int_convert());
    let n_obs = cell_indices.len();
    let n_vars = var_index.len();

    check_len("obs_index", obs_index.len(), n_obs)?;
    let parts = AdParts {
        obs: ObsTable {
            index: obs_index,
            columns: r_list_to_columns(obs, n_obs)?,
        },
        var: VarTable {
            index: var_index,
            columns: r_list_to_columns(var, n_vars)?,
        },
        obsm: Embeddings {
            map: r_list_to_dense(obsm, n_obs)?,
        },
        varm: Varm {
            map: r_list_to_dense(varm, n_vars)?,
        },
        obsp: obsp
            .iter()
            .map(|(name, x)| Ok((name.to_string(), r_list_to_csr(name, x, n_obs)?)))
            .collect::<Result<Vec<_>>>()?,
        uns: UnsTable {
            raw: serde_json::from_str(uns_json).to_extendr()?,
            ..Default::default()
        },
    };
    let format = if zarr {
        zarr_format()?
    } else {
        AdFormat::H5ad {
            compression: Some(H5AD_COMPRESSION),
        }
    };

    let reader = ParallelSparseReader::new(f_path_cells).to_extendr()?;
    save_store_with(
        &reader,
        Path::new(h5_path),
        format,
        &SaveParams {
            cells: &cell_indices,
            genes: gene_indices.as_deref(),
            x: count_layer(norm),
            layers: layer_names
                .into_iter()
                .zip(layer_norm.iter().map(|n| count_layer(n.is_true())))
                .collect(),
            chunk_size: chunk_size.max(1),
        },
        parts,
    )
    .to_extendr()
}
