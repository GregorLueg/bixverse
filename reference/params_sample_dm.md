# Wrapper function for the sample diffusion map parameters

Parameters of
[`sample_diffusion_map()`](https://bixverse.github.io/bixverse/reference/sample_diffusion_map.md).

## Usage

``` r
params_sample_dm(n_dcs = 10L, k = 10L, t = 1L, alpha_norm = 1, scale_max = 10)
```

## Arguments

- n_dcs:

  Integer. Diffusion components. Must stay below the number of samples
  minus one. Defaults to `10L`.

- k:

  Integer. Neighbours per sample in the kernel, the last of which sets
  the adaptive bandwidth. Must stay below the number of samples.
  Defaults to `10L`.

- t:

  Integer. Diffusion time. The components are scaled by `lambda^t`.
  Defaults to `1L`.

- alpha_norm:

  Numeric. Density normalisation exponent, 1 for Laplace-Beltrami.
  Defaults to `1.0`.

- scale_max:

  Numeric. Upper clip of the per-landmark z-scores (Seurat's
  `scale.max`). Defaults to `10.0`.

## Value

A named list with the following elements:

- n_dcs - Integer. Diffusion components. Must stay below the number of
  samples minus one. Defaults to `10L`.

- k - Integer. Neighbours per sample in the kernel, the last of which
  sets the adaptive bandwidth. Must stay below the number of samples.
  Defaults to `10L`.

- t - Integer. Diffusion time. The components are scaled by `lambda^t`.
  Defaults to `1L`.

- alpha_norm - Numeric. Density normalisation exponent, 1 for
  Laplace-Beltrami. Defaults to `1.0`.

- scale_max - Numeric. Upper clip of the per-landmark z-scores (Seurat's
  `scale.max`). Defaults to `10.0`.

## References

Coifman and Lafon, Appl Comput Harmon Anal, 2006.
