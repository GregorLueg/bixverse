# Diffusion map over the samples

**\[experimental\]** Chi-squared residuals of the landmark x sample
counts, scaled per landmark, then a diffusion map over the samples with
cosine distance.

## Usage

``` r
rs_scslide_diffusion_map(counts, dm_params, seed, verbose)
```

## Arguments

- counts:

  Numeric matrix of landmarks x samples.

- dm_params:

  List. See
  [`params_sample_dm()`](https://bixverse.github.io/bixverse/reference/params_sample_dm.md).

- seed:

  Integer. Seed.

- verbose:

  Integer. `0L` - quiet; `1L` - normal verbosity; `2L` - detailed
  verbosity.

## Value

A list with `residuals` (landmarks x samples) and `dcs` (samples x
components).

## References

Coifman and Lafon, Appl Comput Harmon Anal, 2006; Jiang, et al., Cell,
2026
