//! Meta cell counts from R as an in-memory single cell store, so the meta cell
//! bindings run the single cell drivers.

use bixverse_r::prelude::*;
use bixverse_r::single_cell::sc_data::store::in_memory::{InMemoryCounts, NormLayer};
use extendr_api::*;
use std::collections::HashMap;

/// Meta cell counts as they come from R, see
/// `bixverse::mc_counts_to_list()`.
///
/// Holds the R vectors of the raw layer and the structure, so
/// [Self::counts] borrows them without a copy.
pub struct McCounts {
    /// Raw counts, one double per stored entry.
    raw: Robj,
    /// Normalised counts, aligned with `raw`.
    norm: Vec<f32>,
    /// 0-based gene index of each stored entry.
    indices: Robj,
    /// Row offsets, one per meta cell plus one.
    indptr: Vec<usize>,
    /// `(meta cells, genes)`
    shape: (usize, usize),
}

impl McCounts {
    /// Read the list from R.
    ///
    /// ### Params
    ///
    /// * `sparse_data` - Named list with `data` (raw counts), `data_2`
    ///   (normalised counts), `indptr`, `indices`, `nrow` and `ncol`, in CSR.
    ///
    /// ### Returns
    ///
    /// The counts, or an error naming the element that is missing or of the
    /// wrong type.
    pub fn from_r_list(sparse_data: List) -> Result<Self> {
        let mut data: HashMap<&str, Robj> = r_list_to_map(sparse_data)?;
        if data.get("cs_type").and_then(|v| v.as_str()) != Some("csr") {
            return Err(Error::Other("Meta cell counts must be CSR".into()));
        }

        let mut take = |name: &str| {
            data.remove(name)
                .ok_or_else(|| Error::Other(format!("Meta cell counts miss '{name}'")))
        };
        let wrong_type =
            |name: &str| Error::Other(format!("Meta cell counts: '{name}' has the wrong type"));

        let raw = take("data")?;
        raw.as_real_slice().ok_or_else(|| wrong_type("data"))?;
        let indices = take("indices")?;
        indices
            .as_integer_slice()
            .ok_or_else(|| wrong_type("indices"))?;
        let norm = take("data_2")?
            .as_real_slice()
            .ok_or_else(|| wrong_type("data_2"))?
            .r_float_convert();
        let indptr = take("indptr")?
            .as_integer_slice()
            .ok_or_else(|| wrong_type("indptr"))?
            .r_int_convert();
        let mut dim = |name: &str| -> Result<usize> {
            take(name)?
                .as_integer()
                .and_then(|x| usize::try_from(x).ok())
                .ok_or_else(|| wrong_type(name))
        };
        let shape = (dim("nrow")?, dim("ncol")?);

        Ok(Self {
            raw,
            norm,
            indices,
            indptr,
            shape,
        })
    }

    /// The counts behind the single cell reader interface.
    ///
    /// Gene reads go through a cached transpose, freed with the return value.
    ///
    /// ### Returns
    ///
    /// The [InMemoryCounts], or an error if the parts do not describe one CSR
    /// matrix or a raw count is not a non-negative integer.
    pub fn counts(&self) -> Result<InMemoryCounts<'_, f64, i32>> {
        InMemoryCounts::new(
            self.raw.as_real_slice().unwrap_or_default(),
            self.indices.as_integer_slice().unwrap_or_default(),
            self.indptr.clone(),
            true,
            self.shape,
            NormLayer::Stored(&self.norm),
            None,
        )
        .map(InMemoryCounts::with_minor_cache)
        .to_extendr()
    }

    /// Both layers as `f32`, for the kernels that take a sparse matrix.
    ///
    /// ### Returns
    ///
    /// The CSR matrix with the raw counts in `data` and the normalised ones in
    /// `data_2`, or an error if the parts do not describe one CSR matrix.
    pub fn into_sparse(self) -> Result<CompressedSparseData2<f32>> {
        self.counts()?;
        let raw = self.raw.as_real_slice().unwrap_or_default();
        let indices = self.indices.as_integer_slice().unwrap_or_default();

        Ok(CompressedSparseData2::from_parts(
            raw.r_float_convert(),
            indices.iter().map(|&i| i as u32).collect(),
            self.indptr.iter().map(|&p| p as u64).collect(),
            Some(self.norm),
            CompressedSparseFormat::Csr,
            self.shape,
        ))
    }

    /// The dimensions.
    ///
    /// ### Returns
    ///
    /// `(meta cells, genes)`
    pub fn shape(&self) -> (usize, usize) {
        self.shape
    }

    /// Every meta cell, for the drivers that take the cells to use.
    ///
    /// ### Returns
    ///
    /// `0..n_metacells`
    pub fn all_cells(&self) -> Vec<usize> {
        (0..self.shape.0).collect()
    }

    /// Every gene, for the drivers that take the genes to use.
    ///
    /// ### Returns
    ///
    /// `0..n_genes`
    pub fn all_genes(&self) -> Vec<usize> {
        (0..self.shape.1).collect()
    }
}
