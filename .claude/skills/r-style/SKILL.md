---
name: r-style
description: R coding rules for bixverse, the validated R layer over the bixverse-rs crates. Use this skill whenever writing, editing, or reviewing R code, including .R files, .Rmd, .qmd, or any code blocks tagged as R. Covers parameter wrappers, checkmate assertions, roxygen2 documentation, S3/S7/R6 selection, naming, and the Rust handoff pattern (if applicable in the package). Apply these rules even when the user does not explicitly mention style.
---

# R style (bixverse)

The `params_*()` constructors and their `check*Params()` / `assert*Params()` pairs are generated here. Edit the specs in `inst/params/*.R` and run `devforge::forge_params(".")`; the hand-written pattern below only applies to what a spec cannot express.

## Hard rules
- No `dplyr`, no `tibble`. Use `data.table` for tabular data. The speed and memory difference matters.
- Pipes: `%>%` (magrittr) is fine and used throughout. Native `|>` also acceptable. Do not mix within one expression.
- `purrr::map_*` over `*apply` for explicit return types.
- British English everywhere: `normalise`, `randomised`, `centred`, `favour`.
- Every exported function has full roxygen2 documentation. Internal helpers get `@keywords internal`, but do get documented. Do not be lazy.
- Every function input is validated with `checkmate`. No exceptions!
- `air` formatter. 80 character line width.
- Namespace calls: `pkg::fun()`, not `library(pkg)`.
- Anonymous functions: `\(x) { ... }`, not `function(x) { ... }`.
- Heavy computation goes to Rust via `rextendr`. Rust functions are prefixed `rs_`. If the package does not have a Rust set-up (evident by lack of `./src/Rust/*`) ask user if they want to add Rust as a dependency.

## Dependencies
Avoid *avoidable* dependencies. Most of the packages already depends on `checkmate`, `data.table`, `purrr`, `S7`, `R6`, `ggplot2` and others where they earn their keep. Do not pull in a new dependency for something one of the existing ones already does, and do not pull in `dplyr`/`tibble`/`tidyr` ever - they are slower and more memory-hungry than `data.table` for the workloads my packages handle.

## Parameter wrappers
Group related parameters into a `params_xxx()` constructor. Returns a named list. Validate every argument inside.

```r
#' Wrapper function for X parameters
#'
#' @param maxit Integer. Maximum number of iterations.
#' @param alpha Float. Should be between 1 and 2.
#' @param method String. One of `c("a", "b")`.
#'
#' @returns A list with the parameters for usage in subsequent functions.
#'
#' @export
params_xxx <- function(
  maxit = 200L,
  alpha = 1.0,
  method = c("a", "b")
) {
  method <- match.arg(method)
  # Checks
  checkmate::qassert(maxit, "I1")
  checkmate::qassert(alpha, "R1[1, 2]")
  checkmate::assertChoice(method, c("a", "b"))
  # Return
  list(
    maxit = maxit,
    alpha = alpha,
    method = method
  )
}
```

For each `params_xxx()`, write a paired `checkXxxParams()` / `assertXxxParams()` in the checkmate extensions file. Pattern:

```r
checkXxxParams <- function(x) {
  res <- checkmate::checkList(x)
  if (!isTRUE(res)) return(res)
  res <- checkmate::checkNames(names(x), must.include = c("maxit", "alpha"))
  if (!isTRUE(res)) return(res)
  rules <- list("maxit" = "I1", "alpha" = "R1[1, 2]")
  res <- purrr::imap_lgl(x, \(x, name) checkmate::qtest(x, rules[[name]]))
  if (!isTRUE(all(res))) {
    broken_elem <- names(res)[which(!res)][1]
    return(sprintf("Element `%s` does not conform.", broken_elem))
  }
  return(TRUE)
}

assertXxxParams <- checkmate::makeAssertionFunction(checkXxxParams)
```

Use `assertXxxParams()` at the top of any function consuming the list.

## roxygen2 discipline

Every function has, at minimum:
- One-line `@title` (implicit from first line) and `@description`
- `@param` for every argument, stating type and range
- `@returns` describing the structure of the return value, with `\itemize{}` for lists
- `@export` and `@references` when relevant

Internal helpers get `@keywords internal`.

## OOP selection
- Small grouping struct holding indices, names, or cached matrices: **S3**. List with `class<-`, methods via `set_xxx.ClassName` / `get_xxx.ClassName`. Use whenever a list starts getting too big and/or ugly.
- User-facing main analysis class with generics that should pipe: **S7**. Use `S7::new_class`, `S7::new_generic`, `S7::method(generic, Class) <- function(...)`.
- Encapsulated state, mutable internals, public/private split (e.g. database connectors, file-handle wrappers): **R6**.
- Avoid inheritance beyond one level. If you find yourself reaching for a third layer, write procedural code instead.

S7 method skeleton:
```r
#' @method do_thing ClassName
#'
#' @export
S7::method(do_thing, ClassName) <- function(object, ...) {
  checkmate::assertTRUE(S7::S7_inherits(object, ClassName))
  # ...
}
```

## Naming
- Functions and variables: `snake_case`.
- S3/S7/R6 classes: `PascalCase` (e.g. `SingleCells`, `ScMap`).
- Parameter wrappers: `params_xxx()`.
- Checkmate extensions: `checkXxxParams()` / `assertXxxParams()` (camelCase, matching upstream checkmate).
- Getters/setters: `get_xxx()` / `set_xxx()`.
- Method suffix indicating dispatch class: `xxx_sc` for `SingleCells` methods.
- Rust functions: `rs_xxx`. Always mark them as `experimental` with the `lifecycle` package. I expose them if I consider them potentially useful for other libraries, but users should not assume stable interfaces.
- Verbosity flag: `.verbose` (leading dot). Accepts boolean or integer 0/1/2.

## Defensive coding
- Validate every input with checkmate at function entry.
- Use early returns with informative warnings when state is missing (e.g. "No kNN matrix found. Returning NULL"), not silent failures.
- `match.arg()` for string choice arguments. Then assert the result with `checkmate::assertChoice` for the error message.
- When converting indices to Rust, check if Rust converts under the hood 1-indices to 0-indices or expects 0-indices. Big footgun.

## Performance handoff
If a function does anything beyond reshaping, aggregating, renaming, tiny computation or plotting, the inner loop goes to Rust. Wrap with an R function that:
1. Validates inputs with checkmate
2. Resolves file paths, indices, batch labels
3. Calls `rs_xxx()`
4. Wraps the result back into the appropriate R structure (data.table, S3, S7)

Do not write loops in R for numerical work. Use `data.table` and `purrr::map_*` for the surrounding glue.

## Sectioning
Section dividers with `#` and trailing dashes to column 80:

```r
# top section ------------------------------------------------------------------

## sub-section ----------------------------------------------------------------

### sub-sub-section ----------------------------------------------------------
```

## Things to refuse to write
- `library()` calls inside package code
- `dplyr`, `tibble`, `tidyr`-as-dependency (the pipe via `data.table` or base is fine)
- Functions without checkmate validation
- Functions without roxygen2
- Deeply nested inheritance
- Silent failures (return NULL with no warning)
- American spellings
