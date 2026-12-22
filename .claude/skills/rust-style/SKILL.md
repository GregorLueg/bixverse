---
name: rust-style
description: Rust coding rules for bixverse's extendr crate in src/rust, the binding layer over bixverse-rs. Use this skill whenever writing, editing, or reviewing Rust code, including .rs files or any code blocks tagged as Rust. Covers error handling with thiserror, generic numeric traits, parallelism with Rayon, SIMD via the wide crate, GEMM via faer, cache-conscious data layouts, fused kernels, and documentation style. Apply these rules even when the user does not explicitly mention style.
---

# Rust style (bixverse)

The crate in `src/rust` is a binding layer. Algorithms, SIMD and numerical kernels belong upstream in `bixverse-rs`; the performance sections below apply when you work there, or to the rare conversion hot path here.

## Hard rules
- British English in documentation and comments: `normalise`, `centred`, `optimise`, `behaviour`.
- Every function, struct, enum and trait, public or private, has a doc comment with `### Params` and `### Returns` sections where they apply.
- Document fields in structures (even if private).
- Errors via `thiserror`. One package-level error enum. No `Box<dyn Error>`, no `anyhow` in library code.
- Generic over the float type via custom trait bounds (e.g. `AnnSearchFloat`, combinations of `Float + Send + Sync + SimdDistance + ComplexField`). Do not hardcode `f32` or `f64` in algorithm code if I do not ask explicitly for this when chasing performance.
- Numerical code is parallel by default via Rayon. Sequential is the exception, not the default.
- Heavy linear algebra goes through `faer` (GEMM, MatRef/MatMut, Par::Rayon for nested parallelism).
- If you see the opportunity for SIMD-accelerated code, let us add it. Specialised SIMD into specific functions (fused kernels), general SIMD (Euclidean distance) into traits (for example something like `SimdDistance`). More on SIMD later.
- No `unwrap()` in library code except where invariants are documented and locally obvious. `expect()` with a message is acceptable for "this cannot fail by construction" cases.

## Error handling
Single `thiserror`-derived enum per crate. Variants have struct fields (named, documented) rather than tuple variants when they carry context. Feature-gate variants belonging to optional features with `#[cfg(feature = "...")]`:

```rust
#[derive(Debug, Error)]
pub enum AnnSearchErrors {
    #[error("The query dimensions ({query_dim}) are not equal to the index dimensions ({index_dim}).")]
    DimensionMismatch {
        /// Dimension the index expects
        index_dim: usize,
        /// Provided query dimension
        query_dim: usize,
    },

    #[error("Distance metric '{0}' is not supported for this method.")]
    DistanceNotSupported(Dist),

    #[cfg(feature = "binary")]
    #[error("IO error: {0}")]
    IoError(#[from] std::io::Error),
}
```

Use `#[from]` for transparent conversions. Library functions return `Result<T, CrateError>`, not panics, for any condition the caller could reasonably hit.

## Documentation
Every public or private function, struct, enum, and trait gets a doc comment. Format:

```rust
/// One-line summary.
///
/// Longer description if the behaviour is non-obvious. Mention algorithmic
/// properties (memory bounds, parallelism strategy, when the path is taken).
///
/// ### Params
///
/// * `data` - Description, including expected layout (row-major, flattened)
/// * `dim` - Description
///
/// ### Returns
///
/// Description of the returned value and its layout.
///
/// ### References
///
/// Author et al., Journal, Year (where relevant)
```

For structs use per-field `///` doc comments on the fields themselves. Internal helpers (`fn` not `pub`) also get documentations. Do not be lazy!

Cite papers in doc comments for algorithms (Hamerly, Persad et al., Polański et al., Korsunsky et al., etc.).

## Parameter structs
Group related parameters into a `XxxParams` struct with `#[derive(Clone, Debug)]` (add `Copy` if all fields are `Copy`). Provide:

- `pub fn new(...) -> Self` documented constructor
- `impl Default for XxxParams` with sensible defaults
- An `Option<XxxParams>` parameter in the consuming function, resolved via `.unwrap_or_default()` or `.unwrap_or_else(...)` at the entry point

For optional fields where `None` means "auto-pick", resolve via a private `resolve_xxx` function with a documented heuristic. Keep the heuristic in one place.

## Performance patterns

### Cache locality
- Store matrices as flat `Vec<T>` in row-major order with explicit `dim` and `n`. Index with `&data[i * dim..(i + 1) * dim]`. If column-major order would benefit the algorithm, use that one. Basically use what is the best solution for the problem.
- Reorder data physically when it improves locality for the dominant access pattern (e.g. `optimise_memory_layout` reordering vectors to match tree-0 DFS order in an Annoy index).
- Use `chunks_exact(dim)` over manual indexing when iterating row-by-row.

### Parallelism
- Rayon `par_iter`, `par_chunks`, `par_chunks_mut` everywhere parallelism makes sense.
- Be wary of thread contention however. Consider which loops make sense to parallelise and which to execute sequentially.
- `for_each_init` with a thread-local scratch buffer (e.g. `Mat<T>` for GEMM tiles) to avoid per-iteration allocation.
- Fold-reduce pattern for accumulators: thread-local accumulators, then merge in `reduce`.
- Chunk size: `(n + num_threads - 1) / num_threads.max(1)`.
- Do not assume parallel is faster. Threshold constants (e.g. `GEMM_DIM_THRESHOLD`, `GEMM_DIRTY_THRESHOLD`, `SIMD_HAMERLY_K_THRESHOLD`) gate when each path activates; say in a `const` doc comment why the threshold exists (see Constants and tuning knobs).

### SIMD
- Custom traits in some libraries (for example `SimdDistance` for example exposes `T::dot_simd`, `T::euclidean_simd`, `T::add_assign_simd`, `T::calculate_l2_norm`). Use these, do not write SIMD intrinsics inline. If in doubt, ask.
- Implement the trait once for each float type; algorithm code remains generic.
- Inline hot path helpers with `#[inline]` or `#[inline(always)]` where measured.

### Fused kernels
- When two operations share an inner loop, fuse them. Compute argmin and bounds in the same scan, not in two passes.
- Avoid materialising intermediates when the final result needs only a reduction. Trace tricks: `||K - KBA||_F^2 = ||K||^2 - 2 tr(K^2 B A) + tr(A A^T B^T K^2 B)`.
- Never materialise `K^2` if `K @ (K @ X)` works. Document this in the function comment.

### GEMM via faer
- `MatRef::from_row_major_slice(slice, rows, cols)` for input matrices.
- `Mat::<T>::zeros(rows, cols)` or `Mat::<T>::new()` for outputs, reuse via `for_each_init`.
- `matmul(out.as_mut(), Accum::Replace, a, b.transpose(), T::one(), Par::Seq)` for tile-local kernels; `Par::Rayon(...)` only at the top of a non-parallel context.
- Outer parallelism via Rayon, inner GEMM with `Par::Seq` to avoid nested-parallel oversubscription.

### Sparse
- CSR with `data`, `indices`, `indptr` and a `shape: (usize, usize)`. Use `u32` for indices and `indptr` when the data fits.
- `transpose_and_convert` when an algorithm wants the other orientation. Cheap and idiomatic.
- Prune-and-renormalise for FW-style algorithms where tiny values explode memory; gate behind a `pruning` param.

## Constants and tuning knobs
Define performance thresholds as `const` at module top, each with a doc comment saying why it exists and what it trades off:

```rust
/// Tile size for GEMM-based assignment. Limits the intermediate dot-product
/// matrix to TILE_SIZE * k elements. 4096 is a reasonable default; tune to
/// your L2 cache size if needed.
const GEMM_TILE_SIZE: usize = 4096;
```

Do not bury magic numbers in function bodies.

Say why, not where it was measured. Doc comments are read by people without the session context, so leave out dataset names, measured numbers, machines, dates and benchmark results ("829k sNN: max degree 172", "1.8x on an M1 Max"). Write the general reason instead ("kNN graphs stay far below it"). If a value is not tuned, say so plainly. Measurements belong in the chat, not the code.

## Sectioning
Section dividers as `//` boxes:

```rust
//////////////////////
// CentroidDistance //
//////////////////////

// or with hyphens for sub-sections

///////////
// Tests //
///////////
```

Module-level doc with `//!` at the top of each file describing what is inside and any non-obvious design choices. Keep it short and sweet however. Do not overword when not needed.

## Tests
Inline `#[cfg(test)] mod tests` at the bottom of each module. Use `approx::assert_relative_eq!` for floats. Test names describe the scenario: `test_annoy_query_finds_self`, `test_hamerly_lloyd_simd_two_clusters`. Cover:

- Trivial inputs (single cluster, k=1)
- Edge cases (k larger than dataset, empty clusters)
- Reproducibility (same seed gives identical results)
- Path dispatch (forcing a specific code path via parameters)
- Numerical correctness against known values

## Things to refuse to write
- Algorithm code hardcoded to `f32` or `f64` instead of generic `T: CrateNameFloat` (contains for example `num_traits::{Float, FromPrimtivies, ToPrimitives}` etc.). The exception to this rule are situations where memory constraints exist, think single cell. However, do consider catastrophic cancellation in these operations and when upcasting to f64 SHOULD be done.
- `Box<dyn Error>` or `anyhow` in library code
- Inline SIMD intrinsics outside of trait implementations
- Materialising `K^2` (or any analogous intermediate) when `K @ (K @ X)` works
- Sequential loops over numerical work when parallel is the obvious choice
- Public items without doc comments
- Magic numbers in function bodies (use named `const`s)
- American spellings
