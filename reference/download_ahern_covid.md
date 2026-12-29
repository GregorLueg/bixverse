# Download the COVID-19 PBMC data of the scSLIDE vignette

The 104k cell PBMC subset of Ahern, et al. that the scSLIDE authors use:
raw counts of 40 donors, ten healthy and ten each with mild, severe and
critical COVID-19, with donor-level metadata (disease, age, sex, time
since symptom onset). Load it with
[`load_h5ad()`](https://bixverse.github.io/bixverse/reference/load_h5ad.md).

## Usage

``` r
download_ahern_covid(quiet = FALSE)
```

## Arguments

- quiet:

  Boolean. If the download shall be quiet.

## Value

String. The path to the h5ad file.

## References

Ahern, et al., Cell, 2022; Jiang, et al., Cell, 2026

## Examples

``` r
if (FALSE) { # \dontrun{
# pulls the archive into the session tempdir()
path <- download_ahern_covid()
} # }
```
