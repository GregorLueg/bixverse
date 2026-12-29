# integer coercion -------------------------------------------------------------

# The Rust parsers read most numeric fields with `as_real()`, which finds
# nothing in an integer and falls back to the Rust default without a word.
# `p_dbl()` lets `1L` through, so every constructor hands its numeric fields
# over as doubles. Sorted last, so all of the specs exist by the time this runs.

spec_names <- Filter(
  \(nm) inherits(get(nm), "devforge_spec"),
  grep("^spec_", ls(), value = TRUE)
)
specs_by_name <- lapply(spec_names, get, envir = environment())
names(specs_by_name) <- vapply(specs_by_name, \(s) s$name, character(1L))

dbl_fields <- function(spec) {
  names(Filter(
    \(f) f$type == "dbl" || (f$type == "free" && is.double(f$default)),
    spec$fields
  ))
}

coerce_calls <- function(spec) {
  merges <- Filter(\(f) f$type == "merge", spec$fields)
  c(
    lapply(dbl_fields(spec), \(nm) {
      call("<-", as.name(nm), call(".ints_to_dbl", as.name(nm)))
    }),
    unlist(
      lapply(names(merges), \(nm) {
        from <- merges[[nm]]$from
        # a language base picks one of several specs, so all of them count
        bases <- if (is.character(from)) {
          from
        } else {
          sub("^params_", "", grep("^params_", all.names(from), value = TRUE))
        }
        fields <- unique(unlist(lapply(specs_by_name[bases], dbl_fields)))
        fields <- setdiff(fields, merges[[nm]]$drop)
        if (length(fields) > 0L) {
          call(
            "<-",
            as.name(nm),
            call(".list_ints_to_dbl", as.name(nm), fields)
          )
        }
      }),
      use.names = FALSE
    )
  )
}

add_coercion <- function(spec) {
  calls <- Filter(Negate(is.null), coerce_calls(spec))
  if (spec$defaults_only || length(calls) == 0L) {
    return(spec)
  }

  extra <- spec$extra_ctor
  if (is.call(extra) && identical(extra[[1L]], as.name("{"))) {
    extra <- as.list(extra)[-1L]
  } else if (!is.null(extra)) {
    extra <- list(extra)
  }
  spec$extra_ctor <- as.call(c(as.name("{"), calls, extra))

  spec
}

# unknown names ----------------------------------------------------------------

# A typo or a renamed element in a nested list would otherwise ride along and
# never reach Rust.
make_merges_strict <- function(spec) {
  spec$fields <- lapply(spec$fields, \(f) {
    if (f$type == "merge") {
      f$strict <- TRUE
    }
    f
  })

  spec
}

for (nm in spec_names) {
  assign(nm, make_merges_strict(add_coercion(get(nm))))
}
