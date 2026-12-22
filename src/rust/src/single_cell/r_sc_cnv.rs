//! Copy number inference from expression, numbat's expression path (Gao, et
//! al., Nat Biotechnol, 2023) through `cnv-sc-rs`.

use bixverse_r::prelude::*;
use bixverse_r::single_cell::sc_analysis::cnv::cnv_sc_rs::cnv::{CnvParams, CnvResult};
use bixverse_r::single_cell::sc_analysis::cnv::cnv_sc_rs::posterior::{
    effective_state, N_LOG_ODDS,
};
use bixverse_r::single_cell::sc_analysis::cnv::cnv_sc_rs::reference::Reference;
use bixverse_r::single_cell::sc_analysis::cnv::cnv_sc_rs::segments::{Retest, Segment};
use bixverse_r::single_cell::sc_analysis::cnv::run_cnv_sc;
use extendr_api::*;

////////////////////
// extendr Module //
////////////////////

extendr_module! {
    mod r_sc_cnv;
    fn rs_cnv_sc;
}

/////////////
// Helpers //
/////////////

/// Lower-case name of a state enum, as numbat spells it
///
/// ### Params
///
/// * `s` - The state
///
/// ### Returns
///
/// The name, e.g. `"amp"`.
fn state_name(s: impl std::fmt::Debug) -> String {
    format!("{s:?}").to_lowercase()
}

/// The bins as an R list
///
/// ### Params
///
/// * `r` - The result
///
/// ### Returns
///
/// `signal` (cells x bins) and the `chrom`, `start`, `end` and `n_genes` of
/// each bin.
fn bins_to_r(r: &CnvResult<f32>) -> List {
    let bins = &r.bins.bins;
    let gene = |k: u32| r.bins.kept[k as usize] as usize;
    let n_bins = bins.len();
    let signal = RMatrix::new_matrix(r.bins.n_cells, n_bins, |c, b| {
        r.bins.data[c * n_bins + b] as f64
    });
    let col = |f: &dyn Fn(usize) -> i32| (0..n_bins).map(f).collect::<Vec<i32>>();
    list!(
        signal = signal,
        chrom = col(&|b| bins[b].chrom as i32),
        start = col(&|b| r.order.start[gene(bins[b].lo)] as i32),
        end = col(&|b| r.order.end[gene(bins[b].hi - 1)] as i32),
        n_genes = col(&|b| (bins[b].hi - bins[b].lo) as i32)
    )
}

/// The consensus segments as an R list
///
/// ### Params
///
/// * `r` - The result
///
/// ### Returns
///
/// One vector per column of the segment table. `bulk` is `NA` without one,
/// `multi_state` holds the states separated by commas or `NA`.
fn segments_to_r(r: &CnvResult<f32>) -> List {
    let segs = &r.consensus;
    let int = |f: fn(&Segment) -> i32| segs.iter().map(f).collect::<Vec<i32>>();
    let retest = |f: fn(&Retest) -> f64| {
        segs.iter()
            .map(|s| s.retest.as_ref().map_or(f64::NAN, f))
            .collect::<Vec<f64>>()
    };
    let bulk: Vec<Option<i32>> = segs.iter().map(|s| s.bulk.map(|b| b as i32)).collect();
    let multi_state: Vec<Option<String>> = r
        .multi_state
        .iter()
        .map(|m| {
            m.as_ref()
                .map(|s| s.iter().map(state_name).collect::<Vec<_>>().join(","))
        })
        .collect();
    list!(
        chrom = int(|s| s.chrom as i32),
        seg = int(|s| s.seg as i32),
        start = int(|s| s.start as i32),
        end = int(|s| s.end as i32),
        n_genes = int(|s| s.n_genes as i32),
        bulk = bulk,
        state = segs.iter().map(|s| state_name(s.state)).collect::<Vec<_>>(),
        state_post = segs
            .iter()
            .map(|s| state_name(effective_state(s)))
            .collect::<Vec<_>>(),
        phi_hat = retest(|t| t.phi_hat),
        s_phi = retest(|t| t.s_phi),
        llr = retest(|t| t.llr),
        p_neu = retest(|t| t.p_neu),
        p_amp = retest(|t| t.p_amp),
        p_del = retest(|t| t.p_del),
        p_loh = retest(|t| t.p_loh),
        multi_state = multi_state
    )
}

/// Widen single precision values for R
///
/// ### Params
///
/// * `x` - The values
///
/// ### Returns
///
/// The values in double precision.
fn widen(x: &[f32]) -> Vec<f64> {
    x.iter().map(|&v| v as f64).collect()
}

/// The per-cell posteriors as an R list
///
/// ### Params
///
/// * `r` - The result
///
/// ### Returns
///
/// `segments` (0-based rows of the segment table), `entropy`, `confident`,
/// `log_odds` (one used cells x segments matrix per log-odds column), `mu` and
/// `sigma`, or `NULL` if every segment is neutral.
fn posteriors_to_r(r: &CnvResult<f32>) -> Nullable<List> {
    let Some(p) = &r.posteriors else {
        return Nullable::Null;
    };
    let (n_cells, n_segs) = (p.cells.len(), p.segs.len());
    let log_odds: List = (0..N_LOG_ODDS)
        .map(|k| {
            RMatrix::new_matrix(n_cells, n_segs, |c, s| {
                p.log_odds[(c * n_segs + s) * N_LOG_ODDS + k] as f64
            })
        })
        .collect::<Vec<_>>()
        .into_iter()
        .collect();
    Nullable::NotNull(list!(
        segments = p.segs.iter().map(|&i| i as i32).collect::<Vec<i32>>(),
        entropy = r.entropy.clone(),
        confident = r.confident.clone(),
        log_odds = log_odds,
        mu = widen(&p.mu),
        sigma = widen(&p.sigma)
    ))
}

/// The clone posterior as an R list
///
/// ### Params
///
/// * `r` - The result
///
/// ### Returns
///
/// `prob` (used cells x genotypes), `clone` (0 the normal one), `p_tumour` and
/// the genotype events as `event_clone`, `event_col` (0-based column of the
/// posteriors) and `event_state`, or `NULL` if every segment is neutral.
fn clones_to_r(r: &CnvResult<f32>) -> Nullable<List> {
    let Some(c) = &r.clones else {
        return Nullable::Null;
    };
    let n_geno = c.genotypes.len();
    let events: Vec<(i32, i32, Option<String>)> = c
        .genotypes
        .iter()
        .enumerate()
        .flat_map(|(g, evs)| {
            evs.iter()
                .map(move |e| (g as i32, e.col as i32, e.state.map(state_name)))
        })
        .collect();
    let prob = RMatrix::new_matrix(c.clone.len(), n_geno, |i, g| c.prob[i * n_geno + g] as f64);
    Nullable::NotNull(list!(
        prob = prob,
        clone = c.clone.iter().map(|&x| x as i32).collect::<Vec<i32>>(),
        p_tumour = widen(&c.p_tumour),
        event_clone = events.iter().map(|e| e.0).collect::<Vec<_>>(),
        event_col = events.iter().map(|e| e.1).collect::<Vec<_>>(),
        event_state = events.into_iter().map(|e| e.2).collect::<Vec<_>>()
    ))
}

/////////////////
// Entry point //
/////////////////

/// Copy number inference from expression
///
/// @description
/// `r lifecycle::badge("experimental")`
/// numbat's expression path over the counts on disk, streamed in blocks of
/// cells.
///
/// @param f_path String. Path to the `counts_cells.bin` file.
/// @param cells_to_keep Integer. The cells to use (0-indexed!).
/// @param gene_indices Integer. The genes with a locus (0-indexed!).
/// @param chrom Integer. Chromosome (1 to 22) per gene.
/// @param start,end Integer. Position per gene in bp.
/// @param ref_cells Integer. The normal reference cells as positions into
/// `cells_to_keep` (0-indexed!).
/// @param ref_groups Optional integer. Reference profile per entry of
/// `ref_cells` (0-indexed!). `NULL` pools them into one.
/// @param cnv_params List. See [bixverse::params_sc_cnv()].
/// @param verbose Integer. `0L` - quiet; `1L` - normal verbosity; `2L` -
/// detailed verbosity.
///
/// @returns A list with
/// \itemize{
///   \item used - Integer. Cells that went through (0-indexed).
///   \item reference - Integer. Profile per cell (0-indexed), `NA` for dropped
///   cells.
///   \item leaf - Integer. Leaf cluster per cell, `NA` for none.
///   \item bins - List. The smoothed signal and the bin positions.
///   \item segments - List. The columns of the consensus segment table.
///   \item posteriors - List or `NULL`. Per-cell posteriors of the used cells.
///   \item clones - List or `NULL`. Genotype posterior of the used cells.
/// }
///
/// @references Gao, et al., Nat Biotechnol, 2023
///
/// @export
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_cnv_sc(
    f_path: &str,
    cells_to_keep: Vec<i32>,
    gene_indices: Vec<i32>,
    chrom: Vec<i32>,
    start: Vec<i32>,
    end: Vec<i32>,
    ref_cells: Vec<i32>,
    ref_groups: Option<Vec<i32>>,
    cnv_params: List,
    verbose: usize,
) -> Result<List> {
    let to_u32 = |x: &[i32]| x.iter().map(|&v| v as u32).collect::<Vec<u32>>();
    let to_u64 = |x: &[i32]| x.iter().map(|&v| v as u64).collect::<Vec<u64>>();

    let params = CnvParams::from_r_list(cnv_params)?;
    let ref_cells = to_u32(&ref_cells);
    let ref_groups = ref_groups.map(|g| to_u32(&g));
    let reference = match &ref_groups {
        None => Reference::Cells(&ref_cells),
        Some(group) => Reference::Groups {
            cells: &ref_cells,
            group,
            n_ref: group.iter().max().map_or(0, |&m| m as usize + 1),
        },
    };

    let reader = ParallelSparseReader::new(f_path).to_extendr()?;
    let res = run_cnv_sc(
        &reader,
        &cells_to_keep.r_int_convert(),
        &gene_indices.r_int_convert(),
        &to_u32(&chrom),
        &to_u64(&start),
        &to_u64(&end),
        &reference,
        Some(params),
        parse_verbosity_level(verbose),
    )
    .to_extendr()?;

    let mut leaf: Vec<Option<i32>> = vec![None; res.bins.n_cells];
    for g in &res.groups {
        if let Some(id) = g.leaf {
            for &c in &g.cells {
                leaf[c as usize] = Some(id as i32);
            }
        }
    }
    let reference: Vec<Option<i32>> = res.refs.iter().map(|x| x.map(|v| v as i32)).collect();

    Ok(list!(
        used = res.cells.iter().map(|&c| c as i32).collect::<Vec<i32>>(),
        reference = reference,
        leaf = leaf,
        bins = bins_to_r(&res),
        segments = segments_to_r(&res),
        posteriors = posteriors_to_r(&res),
        clones = clones_to_r(&res)
    ))
}
