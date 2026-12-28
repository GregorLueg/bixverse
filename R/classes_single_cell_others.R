# ------------------------------------------------------------------------------
# this file contains additional, smaller s3 classes relevant for single cell
# analyses. general generics are found on the top of the file, otherwise you
# have per class the class generation and specific methods, getters, setters.
# ------------------------------------------------------------------------------

# additional single cell classes and methods -----------------------------------

## helpers ---------------------------------------------------------------------

#' Add "is_obs" attribute
#'
#' @param x data.table. The data.table to which to add the attribute.
#'
#' @returns `x` with added attribute
#'
#' @keywords internal
.add_is_obs_attr <- function(x) {
  data.table::setattr(x, "is_obs", TRUE)

  return(x)
}

## kNN class -------------------------------------------------------------------

#' Helper function to generate kNN data with distances
#'
#' @description
#' Wrapper class that stores kNN data for subsequent usage in various other
#' functions, methods and helpers.
#'
#' @param knn_data Named list with the following items:
#' \itemize{
#'   \item indices - Integer matrix containing the indices of the nearest
#'   neighbours (0-indexed).
#'   \item dist - Numerical matrix containing the distances to the nearest
#'   neighbours.
#'   \item dist_metric - String. Distance metric used.
#' }
#' @param used_cells Character vector. The cells used to generate the kNN graph
#' with the distances.
#'
#' @returns Generates the `SingleCellNearestNeighbour` class.
#'
#' @export
#'
#' @examples
#' # rebuild the kNN wrapper from an existing graph
#' sc <- demo_single_cells()
#' knn <- generate_knn_sc(sc, .validate_index = FALSE, .verbose = FALSE)
#' new_sc_knn(
#'   knn_data = list(
#'     indices = get_knn_mat(knn),
#'     dist = get_knn_dist(knn),
#'     dist_metric = "euclidean"
#'   ),
#'   used_cells = get_cell_names(sc)
#' )
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
new_sc_knn <- function(knn_data, used_cells) {
  # checks
  checkmate::assertList(knn_data)
  checkmate::assertNames(
    names(knn_data),
    must.include = c("indices", "dist", "dist_metric")
  )
  checkmate::qassert(used_cells, "S+")

  k <- ncol(knn_data$indices)
  n <- nrow(knn_data$indices)

  sc_knn <- list(
    indices = knn_data$indices,
    dist = knn_data$dist,
    k = k,
    n = n,
    dist_metric = knn_data$dist_metric,
    used_cells = used_cells
  )

  class(sc_knn) <- "SingleCellNearestNeighbour"

  return(sc_knn)
}

### primitives -----------------------------------------------------------------

#' @export
print.SingleCellNearestNeighbour <- function(x, ...) {
  cat(
    sprintf("SingleCellNearestNeighbour: %i cells, k = %i\n", x$n, x$k),
    sprintf("  Distance metric: %s\n", x$dist_metric),
    sprintf(
      "  Index range: [%i, %i]\n",
      min(x$indices, na.rm = TRUE),
      max(x$indices, na.rm = TRUE)
    ),
    sprintf(
      "  Distance range: [%.4f, %.4f]\n",
      min(x$dist, na.rm = TRUE),
      max(x$dist, na.rm = TRUE)
    ),
    sep = ""
  )
  invisible(x)
}

### methods --------------------------------------------------------------------

#### getters -------------------------------------------------------------------

#' @rdname get_knn_mat
#'
#' @export
get_knn_mat.SingleCellNearestNeighbour <- function(x, ...) {
  # checks
  checkmate::assertClass(x, "SingleCellNearestNeighbour")

  return(x[["indices"]])
}

#' @rdname get_knn_dist
#'
#' @export
get_knn_dist.SingleCellNearestNeighbour <- function(x, ...) {
  # checks
  checkmate::assertClass(x, "SingleCellNearestNeighbour")

  return(x[["dist"]])
}

#### conversion ----------------------------------------------------------------

#' Convert SingleCellNearestNeighbour to manifoldsR NearestNeighbours
#'
#' @description
#' Converts the bixverse single cell kNN class into the manifoldsR
#' `NearestNeighbours` class for use in UMAP, tSNE, etc. Note that the
#' bixverse class stores 0-indexed indices whereas manifoldsR expects
#' 1-indexed, so the conversion handles that.
#'
#' @param x `SingleCellNearestNeighbour` class.
#'
#' @returns A `NearestNeighbours` class compatible with manifoldsR.
#'
#' @export
#'
#' @examples
#' # hand the single cell kNN graph over to manifoldsR
#' sc <- demo_single_cells()
#' knn <- generate_knn_sc(sc, .validate_index = FALSE, .verbose = FALSE)
#' sc_knn_to_nearest_neighbours(knn)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
sc_knn_to_nearest_neighbours <- function(x) {
  checkmate::assertClass(x, "SingleCellNearestNeighbour")

  manifoldsR::new_nearest_neighbour(
    indices = as.vector(t(x$indices)) + 1L,
    dist = as.vector(t(x$dist)),
    k = x$k,
    n = x$n
  )
}

## single cell qc results ------------------------------------------------------

### modifiers ------------------------------------------------------------------

#' Rescue MAD-flagged cells that fall within safe bounds
#'
#' For each metric in `rescue_thresholds`, cells whose value is within
#' `[lower, upper]` are un-flagged from MAD. Hard-threshold flags are not
#' cleared; a warning is issued when overlaps occur. Calling `rescue_cells`
#' overwrites any prior rescue set for the metrics named.
#'
#' @param x A `CellQc` object.
#' @param rescue_thresholds Named list of numeric vectors with `lower`
#' and/or `upper`.
#'
#' @returns Updated `CellQc`.
#'
#' @export
#'
#' @examples
#' # un-flag MAD outliers that still sit above a sane library size
#' set.seed(42L)
#' metrics <- list(
#'   lib_size = c(rnorm(99, 1000, 100), 50),
#'   pct_mt = runif(100, 0, 20)
#' )
#' qc <- run_cell_qc(
#'   metrics,
#'   cells_to_keep = 0:99,
#'   directions = c(lib_size = "below", pct_mt = "above")
#' )
#' rescue_cells(qc, list(lib_size = c(lower = 500)))
rescue_cells <- function(x, rescue_thresholds) {
  checkmate::assertClass(x, "CellQc")
  checkmate::assertList(rescue_thresholds, types = "numeric", names = "unique")
  checkmate::assertNames(
    names(rescue_thresholds),
    subset.of = colnames(x$outlier_mat)
  )
  if (length(x$per_metric) == 0L) {
    stop("No MAD results to rescue from.")
  }

  for (nm in names(rescue_thresholds)) {
    within <- .within_bounds(x$metrics[[nm]], rescue_thresholds[[nm]])
    x$rescued_mat[, nm] <- x$outlier_mat[, nm] & within
    overlap <- x$rescued_mat[, nm] & x$hard_mat[, nm]
    if (any(overlap)) {
      warning(sprintf(
        "`%s`: %d cell(s) match rescue bounds but remain flagged by hard threshold.",
        nm,
        sum(overlap)
      ))
    }
  }

  x$combined <- rowSums((x$outlier_mat & !x$rescued_mat) | x$hard_mat) > 0
  x
}

#' Add hard-threshold flags to a CellQc object
#'
#' Unions new hard flags with existing ones per metric. Set `reset = TRUE`
#' to clear existing hard flags first.
#'
#' @param x A `CellQc` object.
#' @param hard_thresholds Named list. See `run_cell_qc`.
#' @param reset Logical. Clear existing hard flags before applying.
#'
#' @returns Updated `CellQc`.
#'
#' @export
#'
#' @examples
#' # add a hard mitochondrial cut on top of the MAD flags
#' set.seed(42L)
#' metrics <- list(
#'   lib_size = c(rnorm(99, 1000, 100), 50),
#'   pct_mt = runif(100, 0, 20)
#' )
#' qc <- run_cell_qc(
#'   metrics,
#'   cells_to_keep = 0:99,
#'   directions = c(lib_size = "below", pct_mt = "above")
#' )
#' flag_cells(qc, list(pct_mt = c(upper = 15)))
flag_cells <- function(x, hard_thresholds, reset = FALSE) {
  checkmate::assertClass(x, "CellQc")
  checkmate::assertList(hard_thresholds, types = "numeric", names = "unique")
  checkmate::assertNames(
    names(hard_thresholds),
    subset.of = colnames(x$hard_mat)
  )
  checkmate::qassert(reset, "B1")

  if (reset) {
    x$hard_mat[] <- FALSE
    x$hard_thresholds <- NULL
  }

  for (nm in names(hard_thresholds)) {
    new_hits <- !.within_bounds(x$metrics[[nm]], hard_thresholds[[nm]])
    x$hard_mat[, nm] <- x$hard_mat[, nm] | new_hits
  }

  existing <- if (is.null(x$hard_thresholds)) list() else x$hard_thresholds
  x$hard_thresholds <- utils::modifyList(existing, hard_thresholds)

  x$combined <- rowSums((x$outlier_mat & !x$rescued_mat) | x$hard_mat) > 0
  x
}

### R primitives ---------------------------------------------------------------

#' @export
#' @keywords internal
print.CellQc <- function(x, ...) {
  n_cells <- length(x$combined)
  n_outliers <- sum(x$combined)
  metric_names <- colnames(x$outlier_mat)
  group_levels <- unique(x$groups)
  grouped <- !(length(group_levels) == 1L && group_levels == "all")
  has_mad <- length(x$per_metric) > 0L

  cat(sprintf(
    "CellQc: %d cells, %d outliers (%.1f%%)\n",
    n_cells,
    n_outliers,
    100 * n_outliers / n_cells
  ))
  if (grouped) {
    cat(sprintf("Groups: %d\n", length(group_levels)))
  }
  cat("Metrics:\n")

  for (nm in metric_names) {
    n_mad <- sum(x$outlier_mat[, nm])
    n_hard <- sum(x$hard_mat[, nm])
    n_rescued <- sum(x$rescued_mat[, nm])
    n_final <- sum(
      (x$outlier_mat[, nm] & !x$rescued_mat[, nm]) | x$hard_mat[, nm]
    )

    parts <- character()
    if (has_mad) {
      parts <- c(parts, sprintf("mad = %d", n_mad))
    }
    if (n_rescued > 0L) {
      parts <- c(parts, sprintf("rescued = %d", n_rescued))
    }
    if (!is.null(x$hard_thresholds[[nm]])) {
      parts <- c(parts, sprintf("hard = %d", n_hard))
    }
    breakdown <- if (length(parts) > 0L) {
      sprintf(" (%s)", paste(parts, collapse = ", "))
    } else {
      ""
    }

    cat(sprintf("  - %s: %d outliers%s\n", nm, n_final, breakdown))

    if (has_mad) {
      for (g in group_levels) {
        thresholds <- x$per_metric[[nm]]$metrics[[g]]
        tp <- character()
        if (!is.na(thresholds["lower_threshold"])) {
          tp <- c(tp, sprintf("lower = %.2f", thresholds["lower_threshold"]))
        }
        if (!is.na(thresholds["upper_threshold"])) {
          tp <- c(tp, sprintf("upper = %.2f", thresholds["upper_threshold"]))
        }
        prefix <- if (grouped) sprintf("    MAD [%s] ", g) else "    MAD "
        cat(sprintf("%s%s\n", prefix, paste(tp, collapse = ", ")))
      }
    }

    hb <- x$hard_thresholds[[nm]]
    if (!is.null(hb)) {
      hp <- character()
      if ("lower" %in% names(hb)) {
        hp <- c(hp, sprintf("lower = %.2f", hb[["lower"]]))
      }
      if ("upper" %in% names(hb)) {
        hp <- c(hp, sprintf("upper = %.2f", hb[["upper"]]))
      }
      cat(sprintf("    Hard %s\n", paste(hp, collapse = ", ")))
    }
  }

  if (!is.null(x$per_group_stats)) {
    outlier_groups <- x$per_group_stats[(is_outlier)]
    cat(sprintf("Group outliers: %d\n", nrow(outlier_groups)))
    for (i in seq_len(nrow(outlier_groups))) {
      cat(sprintf(
        "  - [%s] %s\n",
        outlier_groups$metric[i],
        outlier_groups$group[i]
      ))
    }
  }

  invisible(x)
}

### getters --------------------------------------------------------------------

#' @rdname get_data
#'
#' @export
get_data.CellQc <- function(x, ...) {
  checkmate::assertClass(x, "CellQc")

  obs_dt <- data.table::as.data.table(x$metrics)[, `:=`(
    cell_idx = x$cell_idx,
    grp = x$groups,
    global_outlier = x$combined
  )]

  metric_names <- colnames(x$outlier_mat)
  for (nm in metric_names) {
    final <- (x$outlier_mat[, nm] & !x$rescued_mat[, nm]) | x$hard_mat[, nm]
    obs_dt[, sprintf("%s_is_outlier", nm) := final]
    obs_dt[, sprintf("%s_mad_outlier", nm) := x$outlier_mat[, nm]]
    obs_dt[, sprintf("%s_hard_outlier", nm) := x$hard_mat[, nm]]
    obs_dt[, sprintf("%s_rescued", nm) := x$rescued_mat[, nm]]
  }

  .add_is_obs_attr(obs_dt)
}

## list results ----------------------------------------------------------------

#' Generate an ScListRes instance
#'
#' @param res Named list. The results from a single cell analysis in list form.
#' @param cell_indices Integer. The cells that were included in the analysis.
#'
#' @returns `ScListRes` class for subsequant usage.
#'
#' @keywords internal
#'
#' @export
new_sc_list <- function(res, cell_indices) {
  # checks
  checkmate::assertList(res, names = "named")
  checkmate::assertInteger(cell_indices, len = length(res[[1]]))

  structure(
    res,
    class = "ScListRes",
    cell_indices = cell_indices
  )
}

### getters --------------------------------------------------------------------

#' @rdname get_data
#'
#' @export
get_data.ScListRes <- function(x, ...) {
  # checks
  checkmate::assertClass(x, "ScListRes")

  # function body
  obs_dt <- data.table::as.data.table(unclass(x))
  obs_dt[, cell_idx := (attr(x, "cell_indices") + 1)] # was zero indexed

  obs_dt <- .add_is_obs_attr(obs_dt)

  return(obs_dt)
}

## matrix results --------------------------------------------------------------

#' Generate an ScMatrixRes instance
#'
#' @param res Numeric matrix. Of shape samples x features.
#' @param cell_indices Integer. The cells that were included in the analysis.
#'
#' @returns `ScMatrixRes` class for subsequant usage.
#'
#' @keywords internal
#'
#' @export
new_sc_matrix <- function(res, cell_indices) {
  # checks
  checkmate::assertMatrix(
    res,
    mode = "numeric",
    row.names = "named",
    col.names = "named"
  )
  checkmate::assertInteger(cell_indices, len = nrow(res))

  structure(
    res,
    class = "ScMatrixRes",
    cell_indices = cell_indices
  )
}

### getters --------------------------------------------------------------------

#' @rdname get_data
#'
#' @export
get_data.ScMatrixRes <- function(x, columns = NULL, ...) {
  # checks
  checkmate::assertClass(x, "ScMatrixRes")
  checkmate::qassert(columns, c("0", "S+"))

  # function body
  # subsetting drops the attribute
  cell_indices <- attr(x, "cell_indices")
  if (!is.null(columns)) {
    x <- x[, columns, drop = FALSE]
  }

  obs_dt <- data.table::as.data.table(unclass(x))
  obs_dt[, cell_idx := cell_indices + 1] # was zero indexed

  obs_dt <- .add_is_obs_attr(obs_dt)

  return(obs_dt)
}

## scrublet --------------------------------------------------------------------

### helpers --------------------------------------------------------------------

#' Update doublet calls and summary statistics for a new Scrublet threshold
#'
#' Recomputes `predicted_doublets`, `z_scores`, and the three rate fields
#' (`detected_doublet_rate`, `detectable_doublet_fraction`,
#' `overall_doublet_rate`) for either the full result or a single group.
#'
#' @param scrublet_res A `ScrubletRes` object.
#' @param threshold Numeric. The new score threshold to apply.
#' @param sample_name Character or `NULL`. If `NULL`, updates apply to the
#' whole object (ungrouped). Otherwise, updates are scoped to the named group.
#' @param .verbose Logical. If `TRUE`, prints updated rate summaries to the
#' console.
#'
#' @returns The `ScrubletRes` object with updated doublet calls and summary
#' statistics.
#'
#' @keywords internal
.update_scrublet_threshold <- function(
  scrublet_res,
  threshold,
  sample_name,
  .verbose
) {
  if (is.null(sample_name)) {
    cell_mask <- rep(TRUE, length(scrublet_res$doublet_scores_obs))
    sim_scores <- scrublet_res$doublet_scores_sim
  } else {
    cell_mask <- scrublet_res$cell_groups == sample_name
    sim_scores <- scrublet_res$doublet_scores_sim[[sample_name]]
  }

  obs_scores <- scrublet_res$doublet_scores_obs[cell_mask]
  obs_errors <- scrublet_res$doublet_errors_obs[cell_mask]

  new_preds <- obs_scores > threshold
  new_z <- (obs_scores - threshold) / obs_errors

  scrublet_res$predicted_doublets[cell_mask] <- new_preds
  scrublet_res$z_scores[cell_mask] <- new_z

  detected_rate <- sum(new_preds) / length(new_preds)
  detectable_fraction <- sum(sim_scores > threshold) / length(sim_scores)
  overall_rate <- if (detectable_fraction > 0.01) {
    detected_rate / detectable_fraction
  } else {
    0.0
  }

  if (is.null(sample_name)) {
    scrublet_res$threshold <- threshold
    scrublet_res$detected_doublet_rate <- detected_rate
    scrublet_res$detectable_doublet_fraction <- detectable_fraction
    scrublet_res$overall_doublet_rate <- overall_rate
  } else {
    scrublet_res$threshold[sample_name] <- threshold
    scrublet_res$detected_doublet_rate[sample_name] <- detected_rate
    scrublet_res$detectable_doublet_fraction[sample_name] <- detectable_fraction
    scrublet_res$overall_doublet_rate[sample_name] <- overall_rate
  }

  if (.verbose) {
    prefix <- if (is.null(sample_name)) "" else sprintf("[%s] ", sample_name)
    cat(sprintf(
      "%sDetected doublet rate = %.1f%%\n",
      prefix,
      100 * detected_rate
    ))
    cat(sprintf(
      "%sEstimated detectable doublet fraction = %.1f%%\n",
      prefix,
      100 * detectable_fraction
    ))
    cat(sprintf("%sOverall doublet rate:\n", prefix))
    cat(sprintf("%s  Estimated = %.1f%%\n", prefix, 100 * overall_rate))
  }

  scrublet_res
}

### histogram plotting ---------------------------------------------------------

#' Plot Scrublet score distributions
#'
#' @description
#' Plots histograms of doublet scores for observed transcriptomes and simulated
#' doublets side by side. The threshold is shown as a dashed red vertical line.
#' For grouped results, plots a single group at a time.
#'
#' @param x A `ScrubletRes` object.
#' @param break_number Integer. Number of breaks to use in the histograms.
#' @param for_sample Optional character. For grouped results, the name of the
#' group to plot. Defaults to the first group if `NULL`.
#' @param ... Additional arguments (unused; required by the S3 generic).
#'
#' @returns A `patchwork` object with two `ggplot2` histograms.
#'
#' @export
#'
#' @keywords internal
#'
#' @examples
#' # observed against simulated doublet scores
#' sc <- demo_single_cells(prepped = FALSE)
#' res <- scrublet_sc(
#'   sc,
#'   scrublet_params = params_scrublet(
#'     pca = list(no_pcs = 10L),
#'     hvg = list(min_gene_var_pctl = 0.0),
#'     n_bins = 20L
#'   ),
#'   .verbose = FALSE
#' )
#' plot(res)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
plot.ScrubletRes <- function(x, break_number = 31L, for_sample = NULL, ...) {
  checkmate::assertClass(x, "ScrubletRes")
  checkmate::qassert(break_number, "I1")
  checkmate::qassert(for_sample, c("S1", "0"))

  is_grouped <- isTRUE(attr(x, "grouped"))

  if (is_grouped) {
    groups <- unique(x$cell_groups)
    sample_name <- if (is.null(for_sample)) groups[1] else for_sample

    if (!(sample_name %in% groups)) {
      stop(sprintf(
        "Sample '%s' not found. Available: %s",
        sample_name,
        paste(groups, collapse = ", ")
      ))
    }

    obs_scores <- x$doublet_scores_obs[x$cell_groups == sample_name]
    sim_scores <- x$doublet_scores_sim[[sample_name]]
    thr <- x$threshold[[sample_name]]
    title_suffix <- sprintf(" [%s]", sample_name)
  } else {
    obs_scores <- x$doublet_scores_obs
    sim_scores <- x$doublet_scores_sim
    thr <- x$threshold
    title_suffix <- ""
  }

  obs_plot <- ggplot2::ggplot(
    data.frame(score = obs_scores),
    ggplot2::aes(x = score)
  ) +
    ggplot2::geom_histogram(
      breaks = seq(0, 1, length.out = break_number),
      fill = "grey",
      colour = "darkgrey",
      ggplot2::aes(y = ggplot2::after_stat(density))
    ) +
    ggplot2::geom_vline(
      xintercept = thr,
      linewidth = 0.5,
      colour = "red",
      linetype = "dashed"
    ) +
    ggplot2::labs(
      title = paste0("Observed transcriptomes", title_suffix),
      x = "Doublet score",
      y = "Probability density"
    ) +
    ggplot2::theme_bw()

  sim_plot <- ggplot2::ggplot(
    data.frame(score = sim_scores),
    ggplot2::aes(x = score)
  ) +
    ggplot2::geom_histogram(
      breaks = seq(0, 1, length.out = break_number),
      fill = "grey",
      colour = "darkgrey",
      ggplot2::aes(y = ggplot2::after_stat(density))
    ) +
    ggplot2::geom_vline(
      xintercept = thr,
      linewidth = 0.5,
      colour = "red",
      linetype = "dashed"
    ) +
    ggplot2::labs(
      title = paste0("Simulated doublets", title_suffix),
      x = "Doublet score",
      y = "Probability density"
    ) +
    ggplot2::theme_bw()

  patchwork::wrap_plots(obs_plot, sim_plot, ncol = 2)
}

### readjusting thresholds -----------------------------------------------------

#' Manually readjust Scrublet doublet call thresholds
#'
#' @description
#' Updates doublet calls and associated summary statistics in a `ScrubletRes`
#' object using a user-supplied threshold. Intended for use after visual
#' inspection of the score histograms via [plot.ScrubletRes()].
#'
#' @param scrublet_res A `ScrubletRes` object.
#' @param threshold Numeric in `[0, 1]`. The new threshold to apply.
#' @param for_sample Optional character. For grouped results, the name of the
#' group to update. Defaults to the first group if `NULL`. Ignored for
#' ungrouped results.
#' @param .verbose Logical. If `TRUE`, prints updated rate summaries to the
#' console.
#'
#' @returns The `ScrubletRes` object with updated `predicted_doublets`,
#' `z_scores`, `threshold`, `detected_doublet_rate`,
#' `detectable_doublet_fraction`, and `overall_doublet_rate`.
#'
#' @export
#'
#' @examples
#' # move the automatic threshold after eyeballing the histograms
#' sc <- demo_single_cells(prepped = FALSE)
#' res <- scrublet_sc(
#'   sc,
#'   scrublet_params = params_scrublet(
#'     pca = list(no_pcs = 10L),
#'     hvg = list(min_gene_var_pctl = 0.0),
#'     n_bins = 20L
#'   ),
#'   .verbose = FALSE
#' )
#' call_doublets_manual(res, threshold = 0.3, .verbose = FALSE)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
call_doublets_manual <- function(
  scrublet_res,
  threshold,
  for_sample = NULL,
  .verbose = TRUE
) {
  checkmate::assertClass(scrublet_res, "ScrubletRes")
  checkmate::qassert(threshold, "N1[0,1]")
  checkmate::qassert(for_sample, c("S1", "0"))
  checkmate::qassert(.verbose, "B1")

  is_grouped <- isTRUE(attr(scrublet_res, "grouped"))

  if (!is_grouped) {
    return(.update_scrublet_threshold(scrublet_res, threshold, NULL, .verbose))
  }

  groups <- unique(scrublet_res$cell_groups)
  sample_name <- if (is.null(for_sample)) groups[1] else for_sample

  if (!(sample_name %in% groups)) {
    stop(sprintf(
      "Sample '%s' not found. Available: %s",
      sample_name,
      paste(groups, collapse = ", ")
    ))
  }

  .update_scrublet_threshold(scrublet_res, threshold, sample_name, .verbose)
}

### obs data -------------------------------------------------------------------

#' @rdname get_data
#'
#' @export
get_data.ScrubletRes <- function(x, ...) {
  # checks
  checkmate::assertClass(x, "ScrubletRes")

  # function body
  obs_dt <- data.table::data.table(
    doublet = x$predicted_doublets,
    doublet_score = x$doublet_scores_obs
  )
  obs_dt[, cell_idx := (attr(x, "cell_indices") + 1)] # was zero indexed

  obs_dt <- .add_is_obs_attr(obs_dt)

  return(obs_dt)
}

### print ----------------------------------------------------------------------

#' Print a ScrubletRes object
#'
#' @param x A `ScrubletRes` object.
#' @param ... Ignored.
#'
#' @returns Invisible `x`.
#'
#' @export
#'
#' @keywords internal
#'
#' @examples
#' # the doublet rates and the threshold that produced them
#' sc <- demo_single_cells(prepped = FALSE)
#' res <- scrublet_sc(
#'   sc,
#'   scrublet_params = params_scrublet(
#'     pca = list(no_pcs = 10L),
#'     hvg = list(min_gene_var_pctl = 0.0),
#'     n_bins = 20L
#'   ),
#'   .verbose = FALSE
#' )
#' print(res)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
print.ScrubletRes <- function(x, ...) {
  n_cells <- length(x$predicted_doublets)
  n_doublets <- sum(x$predicted_doublets)
  is_grouped <- isTRUE(attr(x, "grouped"))

  header <- if (is_grouped) {
    sprintf(
      "ScrubletRes (grouped by '%s', %d groups): %d cells, %d doublets (%.1f%%)\n",
      attr(x, "group_by_col"),
      length(unique(x$cell_groups)),
      n_cells,
      n_doublets,
      100 * n_doublets / n_cells
    )
  } else {
    sprintf(
      "ScrubletRes: %d cells, %d doublets (%.1f%%)\n",
      n_cells,
      n_doublets,
      100 * n_doublets / n_cells
    )
  }
  cat(header)

  if (is_grouped) {
    cat("Per-group:\n")
    for (g in names(x$threshold)) {
      mask <- x$cell_groups == g
      n_g <- sum(mask)
      d_g <- sum(x$predicted_doublets[mask])
      cat(sprintf(
        "  - %s: %d cells, %d doublets (%.1f%%), threshold = %.4f\n",
        g,
        n_g,
        d_g,
        100 * d_g / n_g,
        x$threshold[[g]]
      ))
    }
  } else {
    cat(sprintf("  Threshold:              %.4f\n", x$threshold))
    cat(sprintf(
      "  Detected doublet rate:  %.1f%%\n",
      100 * x$detected_doublet_rate
    ))
    cat(sprintf(
      "  Detectable fraction:    %.1f%%\n",
      100 * x$detectable_doublet_fraction
    ))
    cat(sprintf(
      "  Overall doublet rate:   %.1f%%\n",
      100 * x$overall_doublet_rate
    ))
    cat(sprintf(
      "  Simulated doublets:     %d\n",
      length(x$doublet_scores_sim)
    ))
  }

  extras <- character()
  if (!is.null(x$pca)) {
    extras <- c(extras, "PCA")
  }
  if (!is.null(x$pair_1)) {
    extras <- c(extras, "doublet pairs")
  }
  if (length(extras) > 0) {
    cat(sprintf(
      "  Optional data:          %s\n",
      paste(extras, collapse = ", ")
    ))
  }

  invisible(x)
}

## boost -----------------------------------------------------------------------

### obs data -------------------------------------------------------------------

#' @rdname get_data
#'
#' @export
get_data.BoostRes <- function(x, ...) {
  # checks
  checkmate::assertClass(x, "BoostRes")

  # function body
  obs_dt <- data.table::as.data.table(
    unclass(x)
  )
  obs_dt[, cell_idx := (attr(x, "cell_indices") + 1)] # was zero indexed

  obs_dt <- .add_is_obs_attr(obs_dt)

  return(obs_dt)
}

### print ----------------------------------------------------------------------

#' Print a BoostRes object
#'
#' @param x A `BoostRes` object.
#' @param ... Ignored.
#'
#' @returns Invisible `x`.
#'
#' @export
#'
#' @keywords internal
#'
#' @examples
#' # doublet calls from the boosted classifier
#' sc <- demo_single_cells(prepped = FALSE)
#' res <- doublet_detection_boost_sc(
#'   sc,
#'   boost_params = params_boost(
#'     hvg = list(min_gene_var_pctl = 0.0),
#'     pca = list(no_pcs = 10L),
#'     n_iters = 5L
#'   ),
#'   .verbose = FALSE
#' )
#' print(res)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
print.BoostRes <- function(x, ...) {
  n_cells <- length(x$doublet)
  n_doublets <- sum(x$doublet)
  is_grouped <- isTRUE(attr(x, "grouped"))

  if (is_grouped) {
    cat(sprintf(
      "BoostRes (grouped by '%s', %d groups): %d cells, %d doublets (%.1f%%)\n",
      attr(x, "group_by_col"),
      length(unique(x$cell_groups)),
      n_cells,
      n_doublets,
      100 * n_doublets / n_cells
    ))
    cat("Per-group:\n")
    for (g in unique(x$cell_groups)) {
      mask <- x$cell_groups == g
      n_g <- sum(mask)
      d_g <- sum(x$doublet[mask])
      cat(sprintf(
        "  - %s: %d cells, %d doublets (%.1f%%)\n",
        g,
        n_g,
        d_g,
        100 * d_g / n_g
      ))
    }
  } else {
    cat(sprintf(
      "BoostRes: %d cells, %d doublets (%.1f%%)\n",
      n_cells,
      n_doublets,
      100 * n_doublets / n_cells
    ))
    cat(sprintf(
      "  Score range: [%.4f, %.4f]\n",
      min(x$doublet_score),
      max(x$doublet_score)
    ))
  }

  invisible(x)
}

## scdblfinder -----------------------------------------------------------------

### obs data -------------------------------------------------------------------

#' @rdname get_data
#'
#' @export
get_data.ScDblFinderRes <- function(x, ...) {
  # checks
  checkmate::assertClass(x, "ScDblFinderRes")

  # results
  obs_dt <- data.table::as.data.table(x[c(
    "predicted_doublets",
    "doublet_score",
    "cxds_scores",
    "weighted",
    "cluster_labels"
  )])
  obs_dt[, cell_idx := (attr(x, "cell_indices") + 1)]

  obs_dt <- .add_is_obs_attr(obs_dt)

  return(obs_dt)
}

### getters --------------------------------------------------------------------

#' Get the feature matrix used for the classifier
#'
#' @param x An object to get the feature matrix from. This will only include
#' the values of the observed cells.
#' @param ... Additional parameters to forward to the method.
#'
#' @export
#'
#' @examples
#' # the features the scDblFinder classifier was trained on
#' sc <- demo_single_cells(prepped = FALSE)
#' res <- scdblfinder_sc(
#'   sc,
#'   scdblfinder_params = params_scdblfinder(
#'     pca = list(no_pcs = 10L),
#'     n_genes = 25L,
#'     cxds_genes = 25L
#'   ),
#'   return_features = TRUE,
#'   .verbose = FALSE
#' )
#' dim(get_feature_mat(res))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
get_feature_mat <- function(x, ...) {
  UseMethod("get_feature_mat")
}

#' @rdname get_feature_mat
#'
#' @export
get_feature_mat.ScDblFinderRes <- function(x, ...) {
  checkmate::assertClass(x, "ScDblFinderRes")

  if (is.null(x$features)) {
    warning(paste(
      "You did not extract the features during run of the function.",
      "Returning NULL."
    ))
  }

  return(x$features)
}

#' @rdname get_scores
#'
#' @param score_type Either `"weighted"` or `"cxds_scores"`.
#'
#' @export
get_scores.ScDblFinderRes <- function(
  x,
  ...,
  score_type = c("weighted", "cxds_scores")
) {
  score_type <- match.arg(score_type)
  checkmate::assertClass(x, "ScDblFinderRes")
  x[[score_type]]
}

### print ----------------------------------------------------------------------

#' Print a ScDblFinderRes object
#'
#' @param x A `ScDblFinderRes` object.
#' @param ... Ignored.
#'
#' @returns Invisible `x`.
#'
#' @export
#'
#' @keywords internal
#'
#' @examples
#' # threshold, score range and the cluster count behind the calls
#' sc <- demo_single_cells(prepped = FALSE)
#' res <- scdblfinder_sc(
#'   sc,
#'   scdblfinder_params = params_scdblfinder(
#'     pca = list(no_pcs = 10L),
#'     n_genes = 25L,
#'     cxds_genes = 25L
#'   ),
#'   .verbose = FALSE
#' )
#' print(res)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
print.ScDblFinderRes <- function(x, ...) {
  n_cells <- length(x$predicted_doublets)
  n_doublets <- sum(x$predicted_doublets)
  n_clusters <- length(unique(x$cluster_labels))
  features_extracted <- !is.null(x$features)
  is_grouped <- isTRUE(attr(x, "grouped"))

  if (is_grouped) {
    cat(sprintf(
      "ScDblFinderRes (grouped by '%s', %d groups): %d cells, %d doublets (%.1f%%)\n",
      attr(x, "group_by_col"),
      length(unique(x$cell_groups)),
      n_cells,
      n_doublets,
      100 * n_doublets / n_cells
    ))
    cat("Per-group:\n")
    for (g in names(x$threshold)) {
      mask <- x$cell_groups == g
      n_g <- sum(mask)
      d_g <- sum(x$predicted_doublets[mask])
      cat(sprintf(
        "  - %s: %d cells, %d doublets (%.1f%%), threshold = %.4f\n",
        g,
        n_g,
        d_g,
        100 * d_g / n_g,
        x$threshold[[g]]
      ))
    }
    cat(sprintf("  Total clusters:    %d (prefixed)\n", n_clusters))
    cat(sprintf("  Features available: %s\n", features_extracted))
  } else {
    cat(sprintf(
      "ScDblFinderRes: %d cells, %d doublets (%.1f%%)\n",
      n_cells,
      n_doublets,
      100 * n_doublets / n_cells
    ))
    cat(sprintf("  Threshold:        %.4f\n", x$threshold))
    cat(sprintf(
      "  Score range:      [%.4f, %.4f]\n",
      min(x$doublet_score),
      max(x$doublet_score)
    ))
    cat(sprintf("  Final clusters:   %d\n", n_clusters))
    cat(sprintf("  Features available: %s\n", features_extracted))
  }

  invisible(x)
}

## hotspot gene <> gene results ------------------------------------------------

#' Helper function to generate HotSpot data
#'
#' @description
#' Wrapper class that stores the HotSpot
#'
#' @param hotspot_res Named list with the following items:
#' \itemize{
#'   \item z - Pairwise gene-gene matrix with the Z-scores.
#'   \item cor - Pairwise gene-gene matrix with the local correlation
#'   coefficients.
#' }
#' @param used_genes Character vector. The used genes to generate the matrices.
#' @param used_cells Character vector. The used cells to generate the matrices.
#'
#' @returns Generates the `sc_hotspot` class.
#'
#' @export
#'
#' @importFrom magrittr %>%
#'
#' @keywords internal
new_sc_hotspot_res <- function(hotspot_res, used_genes, used_cells) {
  # checks
  checkmate::assertList(hotspot_res, types = "matrix")
  checkmate::qassert(used_genes, "S+")
  checkmate::qassert(used_cells, "S+")

  # class generation
  sc_hotspot <- list(
    z = {
      hotspot_res$z %>% `rownames<-`(used_genes) %>% `colnames<-`(used_genes)
    },
    cor = {
      hotspot_res$cor %>% `rownames<-`(used_genes) %>% `colnames<-`(used_genes)
    },
    params = list(used_cells = used_cells),
    module_membership = NULL
  )

  class(sc_hotspot) <- "Hotspot"

  return(sc_hotspot)
}

### functions ------------------------------------------------------------------

#### primitives ----------------------------------------------------------------

#' @method print Hotspot
#'
#' @export
#'
#' @keywords internal
print.Hotspot <- function(x, ...) {
  n_genes <- nrow(x$z)
  n_cells <- length(x$params$used_cells)
  has_modules <- !is.null(x$module_membership)

  cat("Hotspot gene-gene local correlation results\n")
  cat(sprintf("  Genes: %d\n", n_genes))
  cat(sprintf("  Cells: %d\n", n_cells))

  if (has_modules) {
    membership <- x$module_membership
    n_assigned <- sum(!is.na(membership$cluster_member))
    n_modules <- length(unique(na.omit(membership$cluster_member)))
    cat(sprintf(
      "  Modules: %d (%d genes assigned, %d unassigned)\n",
      n_modules,
      n_assigned,
      n_genes - n_assigned
    ))
  } else {
    cat("  Modules: not yet computed (see generate_hotspot_membership)\n")
  }

  invisible(x)
}

#### plotting ------------------------------------------------------------------

#' Plot the Hotspot Z-score matrix
#'
#' @description
#' Heatmap of the pairwise gene-gene Z-scores. With module membership from
#' [generate_hotspot_membership()] the plot keeps the `top_k` largest modules,
#' orders genes within each module by hierarchical clustering and separates and
#' labels the module blocks, so the block structure is actually readable.
#' Without membership every gene is shown in the order it comes in.
#'
#' @param x A `Hotspot` object.
#' @param top_k Integer. Number of modules to keep, ranked by gene count. Set to
#' `NULL` to keep all of them. Ignored when no membership has been computed.
#' Defaults to `5L`.
#' @param max_genes Integer. Maximum number of genes to plot. Above this a
#' subsample is drawn, allocated across the kept modules in proportion to their
#' size. Set to `NULL` to disable. Defaults to `500L`.
#' @param seed Integer. Seed for reproducible subsampling.
#' @param ... Further arguments (currently unused).
#'
#' @returns A [ggplot2::ggplot] object.
#'
#' @method plot Hotspot
#'
#' @export
#'
#' @keywords internal
#'
#' @examples
#' # gene-gene Z-scores ordered by module membership
#' sc <- demo_single_cells()
#' hs <- hotspot_gene_cor_sc(sc, .verbose = FALSE)
#' hs <- generate_hotspot_membership(hs)
#' plot(hs)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
plot.Hotspot <- function(x, top_k = 5L, max_genes = 500L, seed = 42L, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required for plotting.")
  }

  # Globals scope check
  . <- `:=` <- cluster_member <- gene_id <- NULL
  gene_1 <- gene_2 <- z_score <- z_capped <- N <- NULL

  # Checks
  checkmate::assertClass(x, "Hotspot")
  checkmate::qassert(top_k, c("I1[1,)", "0"))
  checkmate::qassert(max_genes, c("I1[2,)", "0"))
  checkmate::qassert(seed, "I1")

  z_mat <- x$z

  membership <- x[["module_membership"]]
  if (!is.null(membership)) {
    membership <- data.table::copy(membership)[!is.na(cluster_member)]
  }

  if (is.null(membership) || nrow(membership) == 0L) {
    if (!is.null(x[["module_membership"]])) {
      warning("No gene was assigned to a module. Plotting all genes.")
    }

    gene_order <- rownames(z_mat)
    if (!is.null(max_genes) && length(gene_order) > max_genes) {
      set.seed(seed)
      gene_order <- sample(gene_order, max_genes)
    }
    blocks <- NULL
  } else {
    if (!is.null(top_k)) {
      sizes <- membership[, .N, by = cluster_member]
      data.table::setorder(sizes, -N, cluster_member)
      membership <- membership[
        cluster_member %in% utils::head(sizes$cluster_member, top_k)
      ]
    }

    if (!is.null(max_genes) && nrow(membership) > max_genes) {
      # Proportional allocation, but never below two genes: a module reduced to
      # a single tile is worse than not showing it at all.
      n_total <- nrow(membership)
      set.seed(seed)
      membership <- membership[,
        .SD[sample(.N, min(.N, max(2L, round(max_genes * .N / n_total))))],
        by = cluster_member
      ]
    }

    sizes <- membership[, .N, by = cluster_member]
    data.table::setorder(sizes, cluster_member)

    # Ordering within a module is what turns the block into something with
    # structure rather than a uniform square.
    gene_order <- unlist(
      purrr::map(sizes$cluster_member, \(module) {
        genes <- membership[cluster_member == module, gene_id]
        if (length(genes) < 3L) {
          return(genes)
        }
        sub_mat <- z_mat[genes, genes]
        genes[fastcluster::hclust(dist(sub_mat), method = "ward.D2")$order]
      }),
      use.names = FALSE
    )

    blocks <- data.table::data.table(
      module = sizes$cluster_member,
      n = sizes$N,
      end = cumsum(sizes$N)
    )
    blocks[, `:=`(
      mid_gene = gene_order[floor(end - n / 2) + 1L],
      label = sprintf("M%d (%d)", as.integer(module), n)
    )]
  }

  z_mat <- z_mat[gene_order, gene_order]

  plot_dt <- data.table::as.data.table(
    as.table(z_mat),
    keep.rownames = FALSE
  )
  data.table::setnames(plot_dt, c("gene_1", "gene_2", "z_score"))

  plot_dt[, gene_1 := factor(gene_1, levels = gene_order)]
  plot_dt[, gene_2 := factor(gene_2, levels = rev(gene_order))]

  cap <- quantile(abs(plot_dt$z_score), 0.99, na.rm = TRUE)
  plot_dt[, z_capped := pmax(pmin(z_score, cap), -cap)]

  p <- ggplot2::ggplot(plot_dt, ggplot2::aes(x = gene_1, y = gene_2)) +
    ggplot2::geom_tile(ggplot2::aes(fill = z_capped)) +
    ggplot2::scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      name = "Z-score"
    ) +
    ggplot2::coord_fixed() +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank()
    ) +
    ggplot2::labs(x = NULL, y = NULL)

  if (is.null(blocks)) {
    return(p + ggplot2::theme(axis.text = ggplot2::element_blank()))
  }

  # Discrete positions run 1..n, so a boundary after the block ending at `end`
  # sits at `end + 0.5`. The y levels are reversed, hence the mirror.
  n_plot <- length(gene_order)
  cuts <- utils::head(blocks$end, -1L)

  p +
    ggplot2::geom_vline(
      xintercept = cuts + 0.5,
      colour = "grey25",
      linewidth = 0.3
    ) +
    ggplot2::geom_hline(
      yintercept = n_plot - cuts + 0.5,
      colour = "grey25",
      linewidth = 0.3
    ) +
    ggplot2::scale_x_discrete(
      breaks = blocks$mid_gene,
      labels = blocks$label
    ) +
    ggplot2::scale_y_discrete(
      breaks = blocks$mid_gene,
      labels = blocks$label
    ) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
    ) +
    ggplot2::labs(
      subtitle = sprintf(
        "%d modules, %d genes shown",
        nrow(blocks),
        n_plot
      )
    )
}

#### getters -------------------------------------------------------------------

#' @method get_params Hotspot
#'
#' @export
S7::method(get_params, S7::new_S3_class("Hotspot")) <-
  function(object, to_json = FALSE, pretty_json = FALSE) {
    get_params.Hotspot(
      object = object,
      to_json = to_json,
      pretty_json = pretty_json
    )
  }


#' @rdname get_params
#'
#' @export
get_params.Hotspot <- function(
  object,
  to_json = FALSE,
  pretty_json = FALSE
) {
  # Checks
  checkmate::assertClass(
    object,
    "Hotspot"
  )
  checkmate::qassert(to_json, "B1")
  checkmate::qassert(pretty_json, "B1")

  to_ret <- object[["params"]]
  if (to_json) {
    to_ret <- jsonlite::toJSON(to_ret)
  }
  if (to_json && pretty_json) {
    to_ret <- jsonlite::prettify(to_ret)
  }

  return(to_ret)
}

#' Get the hotspot gene membership table
#'
#' @param x The object from which to retrieve the hotspot gene membership
#'
#' @export
#'
#' @examples
#' # the gene to module table hotspot clustered out
#' sc <- demo_single_cells()
#' hs <- hotspot_gene_cor_sc(sc, .verbose = FALSE)
#' hs <- generate_hotspot_membership(hs)
#' head(get_hotspot_membership(hs))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
get_hotspot_membership <- function(x) {
  UseMethod("get_hotspot_membership")
}


#' @rdname get_hotspot_membership
#'
#' @export
get_hotspot_membership.Hotspot <- function(
  x
) {
  # checks
  checkmate::assertClass(x, "Hotspot")

  x[["module_membership"]]
}

#### methods -------------------------------------------------------------------

#' Identify hotspot gene clusters
#'
#' @param x An object to generate the hotspot gene clusters for.
#' @param fdr_threshold Numeric. The maximum FDR for a given gene-gene local
#' correlation to be included.
#' @param min_size Integer. Minimum cluster size.
#'
#' @export
#'
#' @examples
#' # cluster the local gene-gene correlations into modules
#' sc <- demo_single_cells()
#' hs <- hotspot_gene_cor_sc(sc, .verbose = FALSE)
#' generate_hotspot_membership(hs)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
generate_hotspot_membership <- function(
  x,
  fdr_threshold = 0.05,
  min_size = 10L
) {
  UseMethod("generate_hotspot_membership")
}

#' @rdname generate_hotspot_membership
#'
#' @export
generate_hotspot_membership.Hotspot <- function(
  x,
  fdr_threshold = 0.05,
  min_size = 10L
) {
  # checks
  checkmate::assertClass(x, "Hotspot")
  checkmate::qassert(fdr_threshold, "N1[0, 1]")
  checkmate::qassert(min_size, "I1")

  gene_membership <- data.table::data.table(
    gene_id = rownames(x$z),
    cluster_member = rs_hotspot_cluster_genes(
      x$z,
      fdr_threshold = fdr_threshold,
      min_size = min_size
    )
  )

  x[["module_membership"]] <- gene_membership

  x
}

## miloR -----------------------------------------------------------------------

#' Generate a new miloR result
#'
#' @description
#' This is a helper class that wraps the miloR results together. The general
#' idea of the approach is to use the kNN graph generated in the single cell
#' data, generate representative neighbourhoods and calculate differential
#' abundances within these neighbourhoods. For further details on the method,
#' please refer to Dann, et al.
#'
#' @param nhoods Sparse dgCMatrix with cells x neighbourhoods.
#' @param sample_counts Numeric matrix. Represents neighbourhoods x samples,
#' i.e. the cells of each sample found in each neighbourhood.
#' @param spatial_dist Numeric. The distance to the k-th nearest neighbour per
#' neighbourhood, the `"k-distance"` weighting for the spatial FDR.
#' @param nhood_overlap Numeric. The cells each neighbourhood shares with all
#' the others, the `"graph-overlap"` weighting for the spatial FDR. Taken at
#' construction because it is a function of the neighbourhood matrix alone.
#' @param cell_idx Integer. 0-indexed position in the store of each row of
#' `nhoods`.
#' @param sample_codes Integer. 0-indexed sample (column of `sample_counts`) of
#' each row of `nhoods`.
#' @param params Named list. The parameters that were used to generate these
#' results.
#'
#' @returns An `miloR` class that contains the provided data and has
#' subsequent methods to calculate differential abundance statistics.
#'
#' @references Dann, et al., Nat Biotechnol, 2022
#'
#' @keywords internal
new_sc_miloR_res <- function(
  nhoods,
  sample_counts,
  spatial_dist,
  nhood_overlap,
  cell_idx,
  sample_codes,
  params
) {
  # checks
  checkmate::assertClass(nhoods, "dgCMatrix")
  checkmate::assertMatrix(
    sample_counts,
    mode = "numeric",
    col.names = "named"
  )
  checkmate::qassert(spatial_dist, "N+")
  checkmate::qassert(nhood_overlap, "N+")
  checkmate::assertInteger(cell_idx, any.missing = FALSE, len = nrow(nhoods))
  checkmate::assertInteger(
    sample_codes,
    any.missing = FALSE,
    len = nrow(nhoods)
  )
  checkmate::assertList(params, names = "named")

  # function body
  sc_milor <- list(
    nhoods = nhoods,
    sample_counts = sample_counts,
    spatial_dist = spatial_dist,
    nhood_overlap = nhood_overlap,
    cell_idx = cell_idx,
    sample_codes = sample_codes,
    nhoods_info = NULL,
    params = params
  )

  class(sc_milor) <- "miloR"

  return(sc_milor)
}

### getters --------------------------------------------------------------------

#' @method get_params miloR
#'
#' @export
S7::method(get_params, S7::new_S3_class("miloR")) <-
  function(object, to_json = FALSE, pretty_json = FALSE) {
    get_params.miloR(
      object = object,
      to_json = to_json,
      pretty_json = pretty_json
    )
  }

#' @rdname get_params
#'
#' @export
get_params.miloR <- function(
  object,
  to_json = FALSE,
  pretty_json = FALSE
) {
  # Checks
  checkmate::assertClass(
    object,
    "miloR"
  )
  checkmate::qassert(to_json, "B1")
  checkmate::qassert(pretty_json, "B1")

  to_ret <- object[["params"]]
  if (to_json) {
    to_ret <- jsonlite::toJSON(to_ret)
  }
  if (to_json && pretty_json) {
    to_ret <- jsonlite::prettify(to_ret)
  }

  return(to_ret)
}

#' Get the differential abundance results
#'
#' @param x An object from which to get the differential abundance results
#' from.
#'
#' @returns The differential abundance results stored in the object if found.
#'
#' @export
#'
#' @examples
#' # neighbourhood level differential abundance table
#' sc <- demo_single_cells(
#'   syn_data_params = params_sc_synthetic_data(
#'     n_cells = 500L,
#'     n_genes = 50L,
#'     n_samples = 6L,
#'     sample_bias = "even"
#'   )
#' )
#' milo <- get_miloR_abundances_sc(
#'   sc,
#'   sample_id_col = "sample_id",
#'   miloR_params = params_sc_miloR(k_refine = 10L),
#'   .verbose = FALSE
#' )
#' design_df <- data.frame(
#'   grp = rep(c("a", "b"), each = 3),
#'   row.names = sprintf("sample_%i", 1:6)
#' )
#' milo <- test_nhoods(milo, design = ~grp, design_df = design_df)
#' head(get_differential_abundance_res(milo))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
get_differential_abundance_res <- function(x) {
  UseMethod("get_differential_abundance_res")
}

#' @rdname get_differential_abundance_res
#'
#' @export
get_differential_abundance_res.miloR <- function(
  x
) {
  # checks
  checkmate::assertClass(x, "miloR")

  res <- x[["nhoods_info"]]

  if (is.null(res)) {
    warning(paste(
      "No differential abundance results found in x.",
      "Did you run test_nhoods()?",
      "Returning NULL."
    ))
  }

  res
}

#' Get the index cells
#'
#' @param x An object from which get the index cells.
#'
#' @returns The indices of the cells in the neighbourhood.
#'
#' @export
#'
#' @examples
#' # the cells the neighbourhoods were centred on
#' sc <- demo_single_cells(
#'   syn_data_params = params_sc_synthetic_data(
#'     n_cells = 500L,
#'     n_genes = 50L,
#'     n_samples = 6L,
#'     sample_bias = "even"
#'   )
#' )
#' milo <- get_miloR_abundances_sc(
#'   sc,
#'   sample_id_col = "sample_id",
#'   miloR_params = params_sc_miloR(k_refine = 10L),
#'   .verbose = FALSE
#' )
#' head(get_index_cells(milo))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
get_index_cells <- function(x) {
  UseMethod("get_index_cells")
}

#' @rdname get_index_cells
#'
#' @export
get_index_cells.miloR <- function(x) {
  # checks
  checkmate::assertClass(x, "miloR")

  x[["params"]]$index_cell
}

### helpers --------------------------------------------------------------------

#' The membership of a `miloR` object as Rust reads it
#'
#' @param x `miloR` object.
#'
#' @returns A list with `cells` (store cell per membership row), `rows` and
#' `cols` (the non-zeros, neighbourhood by neighbourhood), `index_cell` and
#' `sample_codes`. All 0-indexed integers.
#'
#' @keywords internal
.milo_membership <- function(x) {
  checkmate::assertClass(x, "miloR")
  if (is.null(x$cell_idx) || is.null(x$sample_codes)) {
    stop(paste(
      "This miloR object is from an older version.",
      "Rebuild it with get_miloR_abundances_sc()."
    ))
  }

  list(
    cells = x$cell_idx,
    rows = x$nhoods@i,
    cols = rep(seq_len(ncol(x$nhoods)) - 1L, times = diff(x$nhoods@p)),
    index_cell = as.integer(get_index_cells(x)),
    sample_codes = x$sample_codes
  )
}

#' Differential abundance statistics in neighbourhood order
#'
#' @param x `miloR` object after [bixverse::test_nhoods()].
#'
#' @returns A list with `log_fc` and `spatial_fdr`, one entry per
#' neighbourhood and `NA` where it was not tested.
#'
#' @keywords internal
.milo_da_stats <- function(x) {
  checkmate::assertClass(x, "miloR")
  info <- x$nhoods_info
  if (is.null(info)) {
    stop("No differential abundance results found. Run test_nhoods() first.")
  }
  if (all(is.na(info$SpatialFDR))) {
    stop(paste(
      "The neighbourhoods have no spatial FDR. Run test_nhoods() with",
      "a `fdr_weighting` other than \"none\"."
    ))
  }

  log_fc <- spatial_fdr <- rep(NA_real_, ncol(x$nhoods))
  log_fc[info$Nhood] <- info$logFC
  spatial_fdr[info$Nhood] <- info$SpatialFDR

  list(log_fc = log_fc, spatial_fdr = spatial_fdr)
}

#' Design matrix over the samples of a `miloR` object
#'
#' @param x `miloR` object.
#' @param design Formula for the experimental design.
#' @param design_df data.frame with the sample names as rownames.
#'
#' @returns The model matrix, rows in the order of the sample counts.
#'
#' @keywords internal
.milo_design <- function(x, design, design_df) {
  checkmate::assertClass(x, "miloR")
  checkmate::assertFormula(design)
  checkmate::assertDataFrame(design_df, row.names = "named")

  mm <- stats::model.matrix(design, data = design_df)

  if (ncol(x$sample_counts) != nrow(mm)) {
    stop(sprintf(
      "Design matrix (%i) and sample counts (%i) dimensions don't match.",
      nrow(mm),
      ncol(x$sample_counts)
    ))
  }

  if (any(colnames(x$sample_counts) != rownames(mm))) {
    if (!all(colnames(x$sample_counts) %in% rownames(mm))) {
      stop("Sample names in counts and design matrix don't match.")
    }
    warning("Reordering design matrix to match sample counts.")
    mm <- mm[colnames(x$sample_counts), , drop = FALSE]
  }

  mm
}

### methods --------------------------------------------------------------------

#### neighbourhood testing -----------------------------------------------------

#' Test neighbourhoods for differential abundance
#'
#' @description
#' Performs differential abundance testing on single-cell neighbourhoods with
#' edgeR's quasi-likelihood negative binomial framework, implemented in Rust
#' via the `edge-rs` crate. A generalised linear model is fitted to the
#' neighbourhood counts, one coefficient or contrast is tested, and the spatial
#' FDR correction accounts for the fact that neighbourhoods overlap and their
#' tests are therefore not independent.
#'
#' `filterByExpr()` is off here and cannot be turned on. It is a gene
#' expression heuristic and means nothing for a neighbourhood. Use `min_mean`
#' if you want to drop sparsely populated neighbourhoods.
#'
#' @param x `miloR` object for which to run the differential abundance
#' analysis.
#' @param design Formula for the experimental design, e.g. `~ grps`.
#' @param design_df data.frame. The metadata used to build the model matrix.
#' Its rownames need to cover the sample names of the neighbourhood counts.
#' @param coef Optional integer or character. Which coefficient(s) of the
#' design to drop from the null model, given as 1-based column positions or
#' column names. Defaults to the last column, as edgeR does.
#' @param contrast Optional numeric vector or matrix. Weights over the design
#' columns. Mutually exclusive with `coef`.
#' @param norm_method String. Library size normalisation. One of
#' `c("TMM", "TMMwsp", "RLE", "upperquartile", "logMS")`. Defaults to `"TMM"`.
#' `"logMS"` is Milo's own name for leaving every factor at one.
#' @param min_mean Numeric. Minimum mean count across samples. Neighbourhoods
#' below it are dropped. Defaults to `0` (no filtering).
#' @param robust Logical. Robust estimation of the quasi-likelihood dispersion.
#' Defaults to `TRUE`.
#' @param legacy Logical. Take edgeR's pre-4.0 quasi-likelihood pipeline, which
#' runs `estimateDisp()` and applies the Poisson bound. Defaults to `TRUE`, so
#' this keeps matching what Milo itself does.
#' @param fdr_weighting String. Spatial FDR weighting scheme. One of
#' `c("k-distance", "graph-overlap", "none")`. `"k-distance"` weights by the
#' distance to the k-th nearest neighbour, `"graph-overlap"` by the number of
#' cells shared with other neighbourhoods. Defaults to `"k-distance"`.
#'
#' @returns The `miloR` object with the differential abundance results added.
#'
#' @references Dann, et al., Nat Biotechnol, 2022; Chen, Lun and Smyth,
#' F1000Research, 2016
#'
#' @export
#'
#' @examples
#' # differential abundance of neighbourhoods across two sample groups
#' sc <- demo_single_cells(
#'   syn_data_params = params_sc_synthetic_data(
#'     n_cells = 500L,
#'     n_genes = 50L,
#'     n_samples = 6L,
#'     sample_bias = "even"
#'   )
#' )
#' milo <- get_miloR_abundances_sc(
#'   sc,
#'   sample_id_col = "sample_id",
#'   miloR_params = params_sc_miloR(k_refine = 10L),
#'   .verbose = FALSE
#' )
#' design_df <- data.frame(
#'   grp = rep(c("a", "b"), each = 3),
#'   row.names = sprintf("sample_%i", 1:6)
#' )
#' milo <- test_nhoods(milo, design = ~grp, design_df = design_df)
#' head(get_differential_abundance_res(milo))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
test_nhoods <- function(
  x,
  design,
  design_df,
  coef = NULL,
  contrast = NULL,
  norm_method = c("TMM", "TMMwsp", "RLE", "upperquartile", "logMS"),
  min_mean = 0,
  robust = TRUE,
  legacy = TRUE,
  fdr_weighting = c("k-distance", "graph-overlap", "none")
) {
  UseMethod("test_nhoods")
}

#' @rdname test_nhoods
#'
#' @export
test_nhoods.miloR <- function(
  x,
  design,
  design_df,
  coef = NULL,
  contrast = NULL,
  norm_method = c("TMM", "TMMwsp", "RLE", "upperquartile", "logMS"),
  min_mean = 0,
  robust = TRUE,
  legacy = TRUE,
  fdr_weighting = c("k-distance", "graph-overlap", "none")
) {
  Nhood <- PValue <- SpatialFDR <- NULL

  norm_method <- match.arg(norm_method)
  fdr_weighting <- match.arg(fdr_weighting)

  # checks
  checkmate::assertClass(x, "miloR")
  checkmate::qassert(min_mean, "N1[0,)")
  checkmate::qassert(robust, "B1")
  checkmate::qassert(legacy, "B1")
  checkmate::assertChoice(
    norm_method,
    c("TMM", "TMMwsp", "RLE", "upperquartile", "logMS")
  )
  checkmate::assertChoice(
    fdr_weighting,
    c("k-distance", "graph-overlap", "none")
  )

  mm <- .milo_design(x, design = design, design_df = design_df)

  # `filterByExpr` is a gene expression heuristic and means nothing for a
  # neighbourhood, so the filtering is left to `min_mean`. Milo's `logMS` is
  # edgeR's "none": leave every normalisation factor at one.
  edger_params <- params_edger_ql(
    norm_method = if (norm_method == "logMS") "none" else norm_method,
    filter = FALSE,
    min_mean = min_mean,
    robust = robust,
    legacy = legacy
  )

  # already neighbourhoods x samples, which is the orientation edgeR takes.
  # The rownames carry the neighbourhood index through the filter, so `Nhood`
  # lines up with the object without tracking the mask separately
  counts <- x$sample_counts
  rownames(counts) <- as.character(seq_len(nrow(counts)))

  res <- run_edger_ql(
    counts = counts,
    design = mm,
    coef = coef,
    contrast = contrast,
    edger_params = edger_params
  )

  data.table::setnames(
    res,
    old = c("feature_id", "log_fc", "log_cpm", "f_stat", "p_value"),
    new = c("Nhood", "logFC", "logCPM", "F", "PValue")
  )
  data.table::setnames(res, old = "fdr", new = "FDR")
  res[, Nhood := as.integer(Nhood)]

  # the two weightings are both functions of the neighbourhood matrix alone and
  # were taken when the object was built, so they only need subsetting here
  connectivity <- switch(
    fdr_weighting,
    "k-distance" = x$spatial_dist[res$Nhood],
    "graph-overlap" = x$nhood_overlap[res$Nhood],
    "none" = NULL
  )

  res[,
    SpatialFDR := if (is.null(connectivity)) {
      NA_real_
    } else {
      rs_spatial_fdr(p_values = PValue, connectivity = connectivity)
    }
  ]

  data.table::setcolorder(
    res,
    c("Nhood", "logFC", "logCPM", "F", "PValue", "FDR", "SpatialFDR")
  )

  x[["nhoods_info"]] <- res
  # any grouping belonged to the previous test
  x[["params"]][["nhood_groups"]] <- NULL

  return(x)
}

#### neighbourhood filtering ---------------------------------------------------

#' Find a redundancy-free subset of the neighbourhoods
#'
#' @description
#' A greedy set cover: each round keeps the neighbourhood covering the most
#' still uncovered cells, ties to the lowest index, until every cell in a
#' neighbourhood is covered. MiloDE thins its neighbourhoods this way, so that
#' no fit is spent on cells another one already has. The tie handling differs
#' from RcppGreedySetCover, so tied inputs can keep a different cover.
#'
#' @param x `miloR` object.
#'
#' @returns Integer. The `Nhood` indices to keep, ascending. Pass them to
#' [bixverse::de_nhoods_sc()].
#'
#' @references Missarova, et al., Genome Biol, 2024
#'
#' @export
#'
#' @examples
#' # how many neighbourhoods are needed to cover all the cells
#' sc <- demo_single_cells(
#'   syn_data_params = params_sc_synthetic_data(
#'     n_cells = 500L,
#'     n_genes = 50L,
#'     n_samples = 6L,
#'     sample_bias = "even"
#'   )
#' )
#' milo <- get_miloR_abundances_sc(
#'   sc,
#'   sample_id_col = "sample_id",
#'   miloR_params = params_sc_miloR(k_refine = 10L),
#'   order = "second",
#'   .verbose = FALSE
#' )
#' length(filter_nhoods(milo))
#' ncol(milo$nhoods)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
filter_nhoods <- function(x) {
  UseMethod("filter_nhoods")
}

#' @rdname filter_nhoods
#'
#' @export
filter_nhoods.miloR <- function(x) {
  # checks
  checkmate::assertClass(x, "miloR")

  rs_milo_filter_nhoods(nhoods = .milo_membership(x)) + 1L
}

#### neighbourhood grouping ----------------------------------------------------

#' Group differentially abundant neighbourhoods
#'
#' @description
#' miloR's `groupNhoods()`. Neighbourhoods with a spatial FDR below `da_fdr` and
#' a non-zero fold change are linked when they share at least `min_overlap`
#' cells and change in the same direction. Seeded Louvain splits that graph. A
#' significant neighbourhood without any link is a group of its own, the rest
#' stay unassigned and cannot bridge two groups.
#'
#' @param x `miloR` object after [bixverse::test_nhoods()].
#' @param da_fdr Numeric. Spatial FDR cut-off, exclusive.
#' @param min_overlap Integer. Cells two neighbourhoods need to share for a
#' link.
#' @param max_lfc_delta Optional numeric. Largest absolute difference in log
#' fold change along a link. `NULL` for no limit.
#' @param seed Integer. Seed for the Louvain clustering.
#'
#' @returns The `miloR` object with an integer `NhoodGroup` column in its
#' differential abundance results, `NA` where a neighbourhood is unassigned.
#'
#' @references Dann, et al., Nat Biotechnol, 2022
#'
#' @export
#'
#' @examples
#' # communities of neighbourhoods that change together
#' sc <- demo_single_cells(
#'   syn_data_params = params_sc_synthetic_data(
#'     n_cells = 500L,
#'     n_genes = 50L,
#'     n_samples = 6L,
#'     sample_bias = "very_uneven"
#'   )
#' )
#' milo <- get_miloR_abundances_sc(
#'   sc,
#'   sample_id_col = "sample_id",
#'   miloR_params = params_sc_miloR(k_refine = 10L),
#'   .verbose = FALSE
#' )
#' design_df <- data.frame(
#'   grp = rep(c("a", "b"), each = 3),
#'   row.names = sprintf("sample_%i", 1:6)
#' )
#' milo <- test_nhoods(milo, design = ~grp, design_df = design_df)
#' milo <- group_nhoods(milo)
#' table(get_differential_abundance_res(milo)$NhoodGroup, useNA = "ifany")
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
group_nhoods <- function(
  x,
  da_fdr = 0.1,
  min_overlap = 1L,
  max_lfc_delta = NULL,
  seed = 42L
) {
  UseMethod("group_nhoods")
}

#' @rdname group_nhoods
#'
#' @export
group_nhoods.miloR <- function(
  x,
  da_fdr = 0.1,
  min_overlap = 1L,
  max_lfc_delta = NULL,
  seed = 42L
) {
  NhoodGroup <- NULL

  # checks
  checkmate::assertClass(x, "miloR")
  checkmate::qassert(da_fdr, "N1[0,1]")
  checkmate::qassert(min_overlap, "I1[1,)")
  checkmate::qassert(max_lfc_delta, c("0", "N1[0,)"))
  checkmate::qassert(seed, "I1")

  da <- .milo_da_stats(x)
  group_params <- list(
    da_fdr = .ints_to_dbl(da_fdr),
    min_overlap = min_overlap,
    max_lfc_delta = .ints_to_dbl(max_lfc_delta),
    seed = seed
  )

  groups <- rs_milo_group_nhoods(
    nhoods = .milo_membership(x),
    log_fc = da$log_fc,
    spatial_fdr = da$spatial_fdr,
    group_params = group_params
  ) +
    1L
  groups[groups == 0L] <- NA_integer_

  # copy: `:=` on the stored table would also change the caller's object
  info <- data.table::copy(x$nhoods_info)
  info[, NhoodGroup := groups[info$Nhood]]
  x[["nhoods_info"]] <- info
  # the group tests rebuild the groups from these
  x[["params"]][["nhood_groups"]] <- group_params

  x
}

#### neighbourhood annotations -------------------------------------------------

#' Add neighbourhood info on majority cell type
#'
#' @description
#' This function adds cell type composition information to the `nhoods_info`
#' slot within the `miloR` object. For each neighbourhood, it calculates
#' the proportion of the majority cell type and identifies which cell type
#' is most abundant. This is useful for annotating differential abundance
#' results with the cellular composition of each neighbourhood.
#'
#' @param x `miloR` object on which to tag on additional neighbourhood
#' information.
#' @param cell_info Character vector. Represents the cell type annotations
#' you wish to add to the different neighbourhoods. Must be the same length
#' as the number of cells (rows) in the nhoods matrix.
#'
#' @returns Modified `miloR` object with updated `nhoods_info` containing
#' `majority_celltype` and `majority_prop` columns.
#'
#' @export
#'
#' @examples
#' # tag each neighbourhood with its majority cell type
#' sc <- demo_single_cells(
#'   syn_data_params = params_sc_synthetic_data(
#'     n_cells = 500L,
#'     n_genes = 50L,
#'     n_samples = 6L,
#'     sample_bias = "even"
#'   )
#' )
#' milo <- get_miloR_abundances_sc(
#'   sc,
#'   sample_id_col = "sample_id",
#'   miloR_params = params_sc_miloR(k_refine = 10L),
#'   .verbose = FALSE
#' )
#' design_df <- data.frame(
#'   grp = rep(c("a", "b"), each = 3),
#'   row.names = sprintf("sample_%i", 1:6)
#' )
#' milo <- test_nhoods(milo, design = ~grp, design_df = design_df)
#' milo <- add_nhoods_info(milo, cell_info = get_sc_obs(sc)$cell_grp)
#' head(get_differential_abundance_res(milo))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
add_nhoods_info <- function(
  x,
  cell_info
) {
  UseMethod("add_nhoods_info")
}

#' @rdname add_nhoods_info
#'
#' @export
add_nhoods_info.miloR <- function(x, cell_info) {
  # checks
  checkmate::assertClass(x, "miloR")
  checkmate::qassert(cell_info, "S+")

  # early return
  if (is.null(x[["nhoods_info"]])) {
    warning(paste(
      "No neighbourhood information found.",
      "Did you run test_nhoods() on the object?",
      "Returning object as is."
    ))
    return(x)
  }

  # check dimensions
  if (length(cell_info) != nrow(x$nhoods)) {
    stop(
      "Length of cell_info (",
      length(cell_info),
      ") doesn't match number of cells in nhoods (",
      nrow(x$nhoods),
      ")"
    )
  }

  nhood_indices <- Matrix::which(x$nhoods != 0, arr.ind = TRUE)

  celltype_counts <- table(
    celltype = cell_info[nhood_indices[, 1]],
    nhood = nhood_indices[, 2]
  ) %>%
    t() %>%
    unclass() %>%
    as.matrix()

  # calculate majority cell type and proportion for each neighbourhood
  nhood_info <- data.table::data.table(
    Nhood = as.integer(rownames(celltype_counts))
  )

  nhood_info[, `:=`(
    majority_celltype = colnames(celltype_counts)[apply(
      celltype_counts,
      1,
      which.max
    )],
    majority_prop = apply(celltype_counts, 1, max) / rowSums(celltype_counts)
  )]

  # copy: `:=` on the stored table would also change the caller's object
  x[["nhoods_info"]] <- data.table::copy(x[["nhoods_info"]])[
    nhood_info,
    on = "Nhood",
    `:=`(
      majority_celltype = i.majority_celltype,
      majority_prop = i.majority_prop
    )
  ]

  x
}

## scenic grns -----------------------------------------------------------------

#' Constructor for SCENIC GRN results
#'
#' @description
#' Stores the TF-gene importance matrix and associated metadata from a SCENIC
#' GRN inference run. Intended as input to downstream regulon generation
#' functions.
#'
#' @param importance_matrix Matrix. Importance matrix of shape
#' `(n_genes, n_tfs)` with gene identifiers as rownames and TF identifiers
#' as colnames.
#' @param gene_ids Character vector. Gene identifiers corresponding to rows.
#' @param tf_ids Character vector. TF identifiers corresponding to columns.
#' @param params List. The full SCENIC parameters used for the run.
#'
#' @returns An object of class `ScenicGrn`.
#'
#' @export
#'
#' @keywords internal
new_scenic_grn <- function(
  importance_matrix,
  gene_ids,
  tf_ids,
  params
) {
  checkmate::assertMatrix(importance_matrix, mode = "numeric")
  checkmate::qassert(gene_ids, "S+")
  checkmate::qassert(tf_ids, "S+")
  checkmate::assertList(params)
  checkmate::assertTRUE(nrow(importance_matrix) == length(gene_ids))
  checkmate::assertTRUE(ncol(importance_matrix) == length(tf_ids))

  scenic_grn <- list(
    importance_matrix = importance_matrix,
    gene_ids = gene_ids,
    tf_ids = tf_ids,
    params = params,
    tf_to_gene_results = data.table(),
    cis_targets_results = data.table()
  )

  class(scenic_grn) <- "ScenicGrn"
  return(scenic_grn)
}

### primitives -----------------------------------------------------------------

#### transforms ----------------------------------------------------------------

#' @export
as.matrix.ScenicGrn <- function(x, ...) {
  x$importance_matrix
}

#### prints --------------------------------------------------------------------

#' Print a ScenicGrn object
#'
#' @param x A `ScenicGrn` object.
#' @param ... Further arguments passed to or from other methods.
#'
#' @returns Invisibly returns `x`.
#'
#' @export
#'
#' @keywords internal
#'
#' @examples
#' # what the GRN inference produced and which steps have run
#' sc <- demo_single_cells()
#' grn <- scenic_grn_sc(
#'   sc,
#'   tf_ids = sprintf("gene_%02d", 1:5),
#'   scenic_params = params_scenic(
#'     min_counts = 1L,
#'     learner_params = list(n_trees = 20L)
#'   ),
#'   .verbose = FALSE
#' )
#' print(grn)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
print.ScenicGrn <- function(x, ...) {
  tf_to_gene_generated <- nrow(x$tf_to_gene_results) > 0
  cis_targets_results_generated <- nrow(x$cis_targets_results) > 0

  cat("ScenicGrn (GRN results)\n")
  cat("  No genes:                ", length(x$gene_ids), "\n")
  cat("  No TFs:                  ", length(x$tf_ids), "\n")
  cat("  Applied learner:         ", x$params$learner_type, "\n")
  cat("  TF to gene generated:    ", tf_to_gene_generated, "\n")
  cat("  CisTarget res generated: ", cis_targets_results_generated, "\n")

  invisible(x)
}

### getters --------------------------------------------------------------------

#' @method get_params ScenicGrn
#'
#' @export
S7::method(get_params, S7::new_S3_class("ScenicGrn")) <-
  function(object, to_json = FALSE, pretty_json = FALSE) {
    get_params.ScenicGrn(
      object = object,
      to_json = to_json,
      pretty_json = pretty_json
    )
  }

#' @rdname get_params
#'
#' @export
get_params.ScenicGrn <- function(
  object,
  to_json = FALSE,
  pretty_json = FALSE
) {
  # Checks
  checkmate::assertClass(
    object,
    "ScenicGrn"
  )
  checkmate::qassert(to_json, "B1")
  checkmate::qassert(pretty_json, "B1")

  to_ret <- object[["params"]]
  if (to_json) {
    to_ret <- jsonlite::toJSON(to_ret)
  }
  if (to_json && pretty_json) {
    to_ret <- jsonlite::prettify(to_ret)
  }

  return(to_ret)
}

#' Extract the TF to gene data from the ScenicGrn object
#'
#' @param x `ScenicGrn` object from which to extract the TF to gene data.table.
#'
#' @returns data.table with TF to gene information
#'
#' @export
#'
#' @examples
#' # the TF to gene links that survived the importance filter
#' sc <- demo_single_cells()
#' grn <- scenic_grn_sc(
#'   sc,
#'   tf_ids = sprintf("gene_%02d", 1:5),
#'   scenic_params = params_scenic(
#'     min_counts = 1L,
#'     learner_params = list(n_trees = 20L)
#'   ),
#'   .verbose = FALSE
#' )
#' grn <- identify_tf_to_genes(
#'   grn,
#'   method = "top_k",
#'   k_tfs = 3L,
#'   .verbose = FALSE
#' )
#' head(get_tf_to_gene(grn))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
get_tf_to_gene <- function(x) {
  UseMethod("get_tf_to_gene")
}

#' @rdname get_tf_to_gene
#'
#' @export
get_tf_to_gene.ScenicGrn <- function(x) {
  # checks
  checkmate::assertClass(x, "ScenicGrn")

  # return a proper copy
  tf_to_gene <- data.table::copy(x[["tf_to_gene_results"]])

  if (nrow(tf_to_gene) == 0) {
    warning(paste(
      "You did not seem to have run identify_tf_to_genes().",
      "Returning empty data.table"
    ))
  }

  return(tf_to_gene)
}

#' Extract the TF to gene data from the ScenicGrn object
#'
#' @param x `ScenicGrn` object from which to extract the TF to gene data.table.
#'
#' @returns data.table with TF to gene information
#'
#' @export
#'
#' @examples
#' # CisTarget against a synthetic ranking database
#' sc <- demo_single_cells()
#' tfs <- sprintf("gene_%02d", 1:5)
#' grn <- scenic_grn_sc(
#'   sc,
#'   tf_ids = tfs,
#'   scenic_params = params_scenic(
#'     min_counts = 1L,
#'     learner_params = list(n_trees = 20L)
#'   ),
#'   .verbose = FALSE
#' )
#' grn <- identify_tf_to_genes(
#'   grn,
#'   method = "top_k",
#'   k_tfs = 3L,
#'   .verbose = FALSE
#' )
#' genes <- get_gene_names(sc)
#' targets <- split(get_tf_to_gene(grn)$gene, get_tf_to_gene(grn)$tf)
#' rankings <- matrix(
#'   vapply(
#'     tfs,
#'     function(tf) {
#'       as.integer(rank(!(genes %in% targets[[tf]]), ties.method = "first"))
#'     },
#'     integer(length(genes))
#'   ),
#'   nrow = length(genes),
#'   dimnames = list(genes, sprintf("motif_%s", tfs))
#' )
#' annot <- data.table::data.table(
#'   motif = sprintf("motif_%s", tfs),
#'   TF = tfs,
#'   annotationSource = factor(
#'     c(rep("directAnnotation", 4), "inferredBy_MotifSimilarity")
#'   )
#' )
#' grn <- tf_to_genes_motif_enrichment(
#'   grn,
#'   motif_rankings = rankings,
#'   annot_data = annot,
#'   cis_target_params = params_cistarget(
#'     auc_threshold = 1,
#'     nes_threshold = 1,
#'     high_conf_cats = "directAnnotation",
#'     low_conf_cats = "inferredBy_MotifSimilarity"
#'   ),
#'   .verbose = FALSE
#' )
#' get_cistarget_res(grn)[, c("gs_name", "motif", "nes")]
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
get_cistarget_res <- function(x) {
  UseMethod("get_cistarget_res")
}

#' @rdname get_cistarget_res
#'
#' @export
get_cistarget_res.ScenicGrn <- function(x) {
  # checks
  checkmate::assertClass(x, "ScenicGrn")

  # return a proper copy
  cis_targets_results <- data.table::copy(x[["cis_targets_results"]])

  if (nrow(cis_targets_results) == 0) {
    warning(paste(
      "You did not seem to have run identify_tf_to_genes().",
      "Returning empty data.table"
    ))
  }

  return(cis_targets_results)
}

### generate tf to gene --------------------------------------------------------

### generate tf to gene --------------------------------------------------------
#' Identify the TF to gene regulation
#'
#' @description
#' Generates the TF to gene associations from the importance matrix produced
#' by the tree-based regression models. Two filtering strategies are available:
#'
#' \itemize{
#'   \item **Threshold** (`method = "threshold"`): For each gene, computes
#'     mean + `n_sd` * SD of the importance scores across all TFs and retains
#'     only pairs exceeding that threshold. This adapts to the per-gene
#'     importance distribution and is less sensitive to differences between
#'     learners.
#'   \item **Top-k** (`method = "top_k"`): Selects the top `k_tfs` TFs per
#'     gene and/or the top `k_genes` genes per TF. Both margins can be combined
#'     (union). At least one of `k_tfs` or `k_genes` must be provided.
#' }
#' Both methods accept an optional `min_importance` floor.
#'
#' @param x `ScenicGrn` object.
#' @param method Character. Either `"top_k"` or `"threshold"`.
#' @param k_tfs Optional integer. Top TFs per gene (only used when
#' `method = "top_k"`).
#' @param k_genes Optional integer. Top genes per TF (only used when
#' `method = "top_k"`).
#' @param n_sd Numeric. Number of standard deviations above the per-gene mean
#' to use as the threshold (only used when `method = "threshold"`). Default
#' is `2`.
#' @param min_importance Optional numeric in \[0, 1\]. Absolute minimum
#'   importance score for inclusion.
#' @param .verbose Boolean. Controls verbosity of the function.
#'
#' @returns The `ScenicGrn` object with a `tf_to_gene_results` data.table
#'   added.
#'
#' @export
#'
#' @examples
#' # keep the three strongest TFs per gene
#' sc <- demo_single_cells()
#' grn <- scenic_grn_sc(
#'   sc,
#'   tf_ids = sprintf("gene_%02d", 1:5),
#'   scenic_params = params_scenic(
#'     min_counts = 1L,
#'     learner_params = list(n_trees = 20L)
#'   ),
#'   .verbose = FALSE
#' )
#' grn <- identify_tf_to_genes(
#'   grn,
#'   method = "top_k",
#'   k_tfs = 3L,
#'   .verbose = FALSE
#' )
#' head(get_tf_to_gene(grn))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
identify_tf_to_genes <- function(
  x,
  method = c("threshold", "top_k"),
  k_tfs = NULL,
  k_genes = NULL,
  n_sd = 2,
  min_importance = NULL,
  .verbose = TRUE
) {
  UseMethod("identify_tf_to_genes")
}

#' @rdname identify_tf_to_genes
#'
#' @export
identify_tf_to_genes.ScenicGrn <- function(
  x,
  method = c("threshold", "top_k"),
  k_tfs = NULL,
  k_genes = NULL,
  n_sd = 2,
  min_importance = NULL,
  .verbose = TRUE
) {
  method <- match.arg(method)

  checkmate::assertClass(x, "ScenicGrn")
  checkmate::qassert(n_sd, "N1(0,)")
  checkmate::qassert(min_importance, c("N1[0, 1]", "0"))
  checkmate::qassert(.verbose, "B1")

  gene_tf_imp <- x$importance_matrix

  if (method == "top_k") {
    checkmate::qassert(k_tfs, c("I1", "0"))
    checkmate::qassert(k_genes, c("I1", "0"))
    if (is.null(k_tfs) && is.null(k_genes)) {
      stop("k_tfs and k_genes cannot both be NULL when method = 'top_k'.")
    }

    if (.verbose) {
      message("Extracting TF to gene associations via top-k filtering.")
    }

    parts <- list()
    if (!is.null(k_tfs)) {
      parts[[length(parts) + 1L]] <- data.table::as.data.table(
        rs_top_k_targets(gene_tf_imp, k_tfs, 1L, min_importance)
      )
    }
    if (!is.null(k_genes)) {
      parts[[length(parts) + 1L]] <- data.table::as.data.table(
        rs_top_k_targets(gene_tf_imp, k_genes, 2L, min_importance)
      )
    }
    tf_gene_dt <- data.table::rbindlist(parts)
  } else {
    if (.verbose) {
      message(
        sprintf(
          "Extracting TF to gene associations via per-gene threshold (mean + %.1f * SD).",
          n_sd
        )
      )
    }

    tf_gene_dt <- data.table::as.data.table(
      rs_importance_threshold(
        matrix = gene_tf_imp,
        n_sd = n_sd,
        min_value = min_importance
      )
    )
  }

  tf_gene_dt <- unique(tf_gene_dt, by = c("tf", "gene"))
  x$tf_to_gene_results <- tf_gene_dt
  return(x)
}

### tf to gene correlation -----------------------------------------------------

#### helpers -------------------------------------------------------------------

#' Get TF gene correlations for SingleCells
#'
#' @param tf_to_gene data.table. The TF to gene data.table
#' @param object `SingleCells` class.
#' @param spearman Boolean. Shall the Spearman correlation be used.
#' @param .verbose Boolean or integer. Verbosity.
#'
#' @returns Adds a `pairwise_cor` column to the tf_to_gene data.table
#'
#' @keywords internal
.tf_gene_cor_sc <- function(tf_to_gene, object, spearman, .verbose = TRUE) {
  # checks
  checkmate::assertDataTable(tf_to_gene)
  checkmate::assertNames(
    names(tf_to_gene),
    must.include = c("tf", "gene", "importance")
  )
  checkmate::assertTRUE(S7::S7_inherits(object, SingleCells))
  checkmate::qassert(spearman, "B1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  indices_1 <- get_sc_map(object)$gene_mapping[tf_to_gene$tf] - 1L
  indices_2 <- get_sc_map(object)$gene_mapping[tf_to_gene$gene] - 1L

  pairwise_cors <- rs_pairwise_gene_cors(
    f_path = get_rust_count_gene_f_path(object),
    gene_indices_1 = as.integer(indices_1),
    gene_indices_2 = as.integer(indices_2),
    cells_to_keep = as.integer(get_cells_to_keep(object)),
    spearman = spearman,
    verbose = parse_verbosity(.verbose)
  )

  tf_to_gene[, pairwise_cor := pairwise_cors]

  return(tf_to_gene)
}

#' Get TF gene correlations for MetaCells
#'
#' @param tf_to_gene data.table. The TF to gene data.table
#' @param object `MetaCells` class.
#' @param spearman Boolean. Shall the Spearman correlation be used.
#' @param .verbose Boolean or integer. Verbosity.
#'
#' @returns Adds a `pairwise_cor` column to the tf_to_gene data.table
#'
#' @keywords internal
.tf_gene_cor_mc <- function(tf_to_gene, object, spearman, .verbose = TRUE) {
  # checks
  checkmate::assertDataTable(tf_to_gene)
  checkmate::assertNames(
    names(tf_to_gene),
    must.include = c("tf", "gene", "importance")
  )
  checkmate::assertTRUE(S7::S7_inherits(object, MetaCells))
  checkmate::qassert(spearman, "B1")
  checkmate::qassert(.verbose, c("B1", "I1[0,2]"))

  indices_1 <- get_gene_indices(
    x = object,
    gene_ids = tf_to_gene$tf,
    rust_index = TRUE
  )
  indices_2 <- get_gene_indices(
    x = object,
    gene_ids = tf_to_gene$gene,
    rust_index = TRUE
  )

  count_list <- mc_counts_to_list(object = object)

  pairwise_cors <- rs_pairwise_gene_cors_mc(
    sparse_data = count_list,
    gene_indices_1 = indices_1,
    gene_indices_2 = indices_2,
    spearman = spearman,
    verbose = parse_verbosity(.verbose)
  )

  tf_to_gene[, pairwise_cor := pairwise_cors]

  return(tf_to_gene)
}

#### main function -------------------------------------------------------------

#' Generate TF to gene correlations
#'
#' @description
#' This function will calculate the correlations between the identified TF to
#' gene pairs. You need to have run [identify_tf_to_genes()]!
#'
#' Following SCENIC, the correlation is turned into a three-level sign at
#' `rho_threshold`: `+1` for activating links, `-1` for repressing ones and `0`
#' for everything in the band between. `mode` then decides which of those you
#' keep. The default keeps the activating links only, which is what SCENIC does
#' with `onlyPositiveCorr = TRUE`.
#'
#' @param x `ScenicGrn` object for which to generate the TF to gene
#' associations.
#' @param object `SingleCells` or `MetaCells` object that was used to generate
#' the original GRNs.
#' @param rho_threshold Float. Absolute correlation above which a TF to gene
#' link counts as activating or repressing. Defaults to `0.03`, the SCENIC
#' value.
#' @param mode String. Which links to keep. One of
#' `c("activating", "repressing", "both")`. Defaults to `"activating"`.
#' @param remove_self Boolean. Shall self loops (where TF controls its own
#' expression) be removed. Defaults to `TRUE`. Note that [build_regulons()]
#' adds the TF back to its own regulon, which is also what SCENIC does.
#' @param spearman Boolean. Shall Spearman correlation be used. Defaults to
#' `TRUE`.
#' @param cor_filter Deprecated. Use `rho_threshold` and `mode` instead. If
#' given, it is treated as a one-sided lower bound on the correlation and
#' `rho_threshold` and `mode` are ignored.
#' @param .verbose Boolean. Controls verbosity of the function.
#'
#' @returns Adds a `pairwise_cor` and a `cor_sign` column to the TF to gene
#' results.
#'
#' @references Aibar, et al., Nat Methods, 2017
#'
#' @export
#'
#' @examples
#' # sign the TF to gene links and keep the activating ones
#' sc <- demo_single_cells()
#' grn <- scenic_grn_sc(
#'   sc,
#'   tf_ids = sprintf("gene_%02d", 1:5),
#'   scenic_params = params_scenic(
#'     min_counts = 1L,
#'     learner_params = list(n_trees = 20L)
#'   ),
#'   .verbose = FALSE
#' )
#' grn <- identify_tf_to_genes(
#'   grn,
#'   method = "top_k",
#'   k_tfs = 3L,
#'   .verbose = FALSE
#' )
#' grn <- tf_to_genes_correlations(grn, object = sc, .verbose = FALSE)
#' head(get_tf_to_gene(grn))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
tf_to_genes_correlations <- function(
  x,
  object,
  rho_threshold = 0.03,
  mode = c("activating", "repressing", "both"),
  remove_self = TRUE,
  spearman = TRUE,
  cor_filter = NULL,
  .verbose = TRUE
) {
  UseMethod("tf_to_genes_correlations")
}

#' @rdname tf_to_genes_correlations
#'
#' @export
tf_to_genes_correlations.ScenicGrn <- function(
  x,
  object,
  rho_threshold = 0.03,
  mode = c("activating", "repressing", "both"),
  remove_self = TRUE,
  spearman = TRUE,
  cor_filter = NULL,
  .verbose = TRUE
) {
  mode <- match.arg(mode)

  # checks
  checkmate::assertClass(x, "ScenicGrn")
  checkmate::assertTRUE(
    S7::S7_inherits(object, SingleCells) || S7::S7_inherits(object, MetaCells)
  )
  checkmate::qassert(rho_threshold, "N1[0, 1]")
  checkmate::assertChoice(mode, c("activating", "repressing", "both"))
  checkmate::qassert(remove_self, "B1")
  checkmate::qassert(spearman, "B1")
  checkmate::qassert(cor_filter, c("0", "N1"))
  checkmate::qassert(.verbose, "B1")

  # early return
  if (nrow(x$tf_to_gene_results) == 0) {
    warning(paste(
      "No TF to gene pairs found. Returning class as is.",
      "Did you run identify_tf_to_genes()?"
    ))
    return(x)
  }

  tf_to_gene <- get_tf_to_gene(x)

  if (.verbose) {
    message("Calculating the pairwise correlations between the TFs and genes")
  }

  tf_to_gene <- if (S7::S7_inherits(object, SingleCells)) {
    .tf_gene_cor_sc(tf_to_gene, object, spearman, .verbose)
  } else {
    .tf_gene_cor_mc(tf_to_gene, object, spearman, .verbose)
  }

  tf_to_gene[,
    cor_sign := as.integer(pairwise_cor > rho_threshold) -
      as.integer(pairwise_cor < -rho_threshold)
  ]

  if (!is.null(cor_filter)) {
    warning(paste(
      "`cor_filter` is deprecated, use `rho_threshold` and `mode`.",
      "Applying it as a one-sided lower bound and ignoring `mode`."
    ))
    tf_to_gene <- tf_to_gene[pairwise_cor >= cor_filter]
  } else {
    keep <- switch(mode, activating = 1L, repressing = -1L, both = c(-1L, 1L))
    if (.verbose) {
      message(sprintf(
        "Keeping %s TF <> gene links at |rho| > %.3f",
        mode,
        rho_threshold
      ))
    }
    tf_to_gene <- tf_to_gene[cor_sign %in% keep]
  }

  if (remove_self) {
    if (.verbose) {
      message("Removing self loops (TF controlling its own expression")
    }
    tf_to_gene <- tf_to_gene[tf != gene]
  }

  x[["tf_to_gene_results"]] <- tf_to_gene

  return(x)
}

### scenic cistarget -----------------------------------------------------------

#' Run the SCENIC motif enrichment
#'
#' @description
#' This function will run the motif enrichment based on RCisTarget (or in this
#' case the internal implementation via [run_cistarget()]). You need to provide
#' the expected rankings and TF annotations (for details, please see
#' [run_cistarget()]). Briefly, this function will run CisTarget and add the
#' results to the `ScenicGrn` object and add additionally a column `"in_motif"`,
#' for a given TF to gene set to say if it was part of the motifs associated
#' with this TF (or not). You have the option to limit this to only the
#' the high confidence TFs (default), or also include the low confidence TFs
#' (i.e., links from TF to motif that are less certain).
#'
#' @param x `ScenicGrn` object for which to generate the TF to gene
#' associations.
#' @param motif_rankings Integer matrix. Motif rankings for genes. Row names are
#' gene identifiers, column names are motif identifiers. Lower values indicate
#' higher regulatory potential.
#' @param annot_data data.table. Motif annotation database mapping motifs to
#' transcription factors. Must contain columns: `motif`, `TF`, and
#' `annotationSource`.
#' @param cis_target_params List. Output of [bixverse::params_cistarget()]:
#' \itemize{
#'   \item{auc_threshold - Numeric. Proportion of genes to use for AUC
#'   threshold calculation. Default 0.05 means top 5 percent of genes.}
#'   \item{nes_threshold - Numeric. Normalised Enrichment Score threshold for
#'   determining significant motifs. Default is 3.0.}
#'   \item{max_rank - Integer. Depth of the recovery curves used for the
#'   background and the leading edge. Default is 5000.}
#'   \item{n_mean - Integer. Rolling mean window for the approximate background
#'   curve. Default is 100.}
#'   \item{rcc_method - Character. Recovery curve calculation method: "approx"
#'   (approximate, faster) or "icistarget" (exact, slower).}
#'   \item{high_conf_cats - Character vector. Annotation categories considered
#'   high confidence (e.g., "directAnnotation", "inferredBy_Orthology").}
#'   \item{low_conf_cats - Character vector. Annotation categories considered
#'   lower confidence (e.g., "inferredBy_MotifSimilarity").}
#' }
#' @param gene_id_to_symbol Named character vector. Mapping from gene
#' identifiers used internally (e.g., Ensembl IDs) to the identifiers used
#' in the motif rankings (e.g., HGNC symbols). Names are internal IDs,
#' values are ranking IDs. If `NULL` (default), no mapping is applied and
#' the internal IDs are assumed to match the ranking rownames.
#' @param only_high_conf_tf Boolean. Shall only the high confidence TF to
#' motif association be used. Defaults to `TRUE`.
#' @param .verbose Boolean. Controls verbosity of the function.
#'
#' @returns Adds a data.table with the first tf to gene results to the class.
#'
#' @export
#'
#' @examples
#' # CisTarget against a synthetic ranking database
#' sc <- demo_single_cells()
#' tfs <- sprintf("gene_%02d", 1:5)
#' grn <- scenic_grn_sc(
#'   sc,
#'   tf_ids = tfs,
#'   scenic_params = params_scenic(
#'     min_counts = 1L,
#'     learner_params = list(n_trees = 20L)
#'   ),
#'   .verbose = FALSE
#' )
#' grn <- identify_tf_to_genes(
#'   grn,
#'   method = "top_k",
#'   k_tfs = 3L,
#'   .verbose = FALSE
#' )
#' genes <- get_gene_names(sc)
#' targets <- split(get_tf_to_gene(grn)$gene, get_tf_to_gene(grn)$tf)
#' rankings <- matrix(
#'   vapply(
#'     tfs,
#'     function(tf) {
#'       as.integer(rank(!(genes %in% targets[[tf]]), ties.method = "first"))
#'     },
#'     integer(length(genes))
#'   ),
#'   nrow = length(genes),
#'   dimnames = list(genes, sprintf("motif_%s", tfs))
#' )
#' annot <- data.table::data.table(
#'   motif = sprintf("motif_%s", tfs),
#'   TF = tfs,
#'   annotationSource = factor(
#'     c(rep("directAnnotation", 4), "inferredBy_MotifSimilarity")
#'   )
#' )
#' grn <- tf_to_genes_motif_enrichment(
#'   grn,
#'   motif_rankings = rankings,
#'   annot_data = annot,
#'   cis_target_params = params_cistarget(
#'     auc_threshold = 1,
#'     nes_threshold = 1,
#'     high_conf_cats = "directAnnotation",
#'     low_conf_cats = "inferredBy_MotifSimilarity"
#'   ),
#'   .verbose = FALSE
#' )
#' head(get_tf_to_gene(grn))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
tf_to_genes_motif_enrichment <- function(
  x,
  motif_rankings,
  annot_data,
  cis_target_params = params_cistarget(),
  gene_id_to_symbol = NULL,
  only_high_conf_tf = TRUE,
  .verbose = TRUE
) {
  UseMethod("tf_to_genes_motif_enrichment")
}

#' @rdname tf_to_genes_motif_enrichment
#'
#' @export
tf_to_genes_motif_enrichment.ScenicGrn <- function(
  x,
  motif_rankings,
  annot_data,
  cis_target_params = params_cistarget(),
  gene_id_to_symbol = NULL,
  only_high_conf_tf = TRUE,
  .verbose = TRUE
) {
  checkmate::assertClass(x, "ScenicGrn")
  checkmate::assertMatrix(
    motif_rankings,
    mode = "integer",
    row.names = "named",
    col.names = "named"
  )
  checkmate::assertDataTable(annot_data)
  checkmate::assertNames(
    names(annot_data),
    must.include = c("motif", "TF", "annotationSource")
  )
  assertCistargetParams(cis_target_params)
  checkmate::qassert(only_high_conf_tf, "B1")
  checkmate::qassert(.verbose, "B1")
  checkmate::assertCharacter(
    gene_id_to_symbol,
    names = "named",
    null.ok = TRUE
  )

  tf_gene_dt <- get_tf_to_gene(x)

  if (!is.null(gene_id_to_symbol)) {
    mapped_tf <- gene_id_to_symbol[tf_gene_dt$tf]
    mapped_gene <- gene_id_to_symbol[tf_gene_dt$gene]
    unmapped <- is.na(mapped_tf) | is.na(mapped_gene)
    if (any(unmapped) && .verbose) {
      message(sprintf(
        "  Dropping %d TF-gene pairs with no symbol mapping.",
        sum(unmapped)
      ))
    }
    tf_gene_dt_mapped <- tf_gene_dt[!unmapped]
    tf_gene_dt_mapped[, `:=`(
      tf_symbol = gene_id_to_symbol[tf],
      gene_symbol = gene_id_to_symbol[gene]
    )]
    tf_gene_lists <- split(
      tf_gene_dt_mapped$gene_symbol,
      tf_gene_dt_mapped$tf_symbol
    )
  } else {
    tf_gene_lists <- split(tf_gene_dt$gene, tf_gene_dt$tf)
    tf_gene_dt_mapped <- tf_gene_dt
  }

  if (.verbose) {
    message(paste(
      "Running CisTarget to associate TF to gene pairs",
      "with motif enrichment info."
    ))
  }

  cis_res <- run_cistarget(
    gs_list = tf_gene_lists,
    rankings = motif_rankings,
    annot_data = annot_data,
    cis_target_params = cis_target_params,
    .verbose = .verbose
  )
  x[["cis_targets_results"]] <- cis_res

  # helper: explode a semicolon-separated TF column, keeping only rows where
  # gs_name matches one of the TFs, then explode leading edge genes
  # build reverse mapping once if needed
  if (!is.null(gene_id_to_symbol)) {
    symbol_to_id <- setNames(names(gene_id_to_symbol), gene_id_to_symbol)
  }

  explode_leading_edge <- function(dt, tf_col) {
    dt <- dt[!is.na(get(tf_col))]
    if (nrow(dt) == 0L) {
      return(data.table::data.table(tf = character(), le_gene = character()))
    }
    exploded <- dt[,
      .(single_tf = unlist(strsplit(get(tf_col), ";"))),
      by = .(gs_name, leading_edge_genes)
    ][single_tf == gs_name]

    # no motif was annotated back to its own gene set's TF
    if (nrow(exploded) == 0L) {
      return(data.table::data.table(tf = character(), le_gene = character()))
    }

    le <- exploded[,
      .(le_gene = unlist(strsplit(leading_edge_genes, ";"))),
      by = .(tf = gs_name)
    ]

    # map back to internal IDs if a mapping was provided
    if (!is.null(gene_id_to_symbol)) {
      le[, tf := symbol_to_id[tf]]
      le[, le_gene := symbol_to_id[le_gene]]
      le <- le[!is.na(tf) & !is.na(le_gene)]
    }

    le
  }

  le_high <- explode_leading_edge(cis_res, "TF_highConf")

  tf_gene_dt[, in_leading_edge := FALSE]
  tf_gene_dt[le_high, in_leading_edge := TRUE, on = .(tf, gene = le_gene)]

  if (!only_high_conf_tf) {
    if (.verbose) {
      message(" Adding also low confidence TF to motif info")
    }

    le_low <- explode_leading_edge(cis_res, "TF_lowConf")
    tf_gene_dt[le_low, in_leading_edge := TRUE, on = .(tf, gene = le_gene)]
  }

  data.table::setorder(tf_gene_dt, tf)
  x$tf_to_gene_results <- tf_gene_dt
  return(x)
}

### scenic regulons ------------------------------------------------------------

#' Build the final regulons
#'
#' @description
#' Turns the TF to gene table into the gene sets you hand to [aucell_sc()].
#' [tf_to_genes_motif_enrichment()] only flags which pairs survived the
#' CisTarget leading edge, it does not remove anything, so this is the step that
#' applies that filter.
#'
#' Following SCENIC, the TF is added back to its own target list and regulons
#' below `min_genes` are dropped. Note the CisTarget leading edge usually cuts
#' hard: a module of a few hundred candidate targets typically ends up as a
#' regulon of a few dozen.
#'
#' @param x `ScenicGrn` object. You need to have run
#' [tf_to_genes_motif_enrichment()] for the leading edge filter to do anything.
#' @param use_leading_edge Boolean. Shall only the TF to gene pairs inside the
#' CisTarget leading edge be kept. Defaults to `TRUE`.
#' @param add_tf Boolean. Shall the TF be added to its own regulon. Defaults to
#' `TRUE`, following SCENIC.
#' @param min_genes Integer. Regulons with fewer genes than this are dropped.
#' Defaults to `10L`, the SCENIC value.
#' @param mode String. Which links to keep, based on the `cor_sign` column
#' added by [tf_to_genes_correlations()]. One of
#' `c("activating", "repressing", "both")`. With `"both"` the regulon names get
#' a `"_pos"` or `"_neg"` suffix so the two stay distinct. Defaults to
#' `"activating"`.
#' @param .verbose Boolean. Controls verbosity of the function.
#'
#' @returns A named list of character vectors, one per regulon.
#'
#' @references Aibar, et al., Nat Methods, 2017
#'
#' @export
#'
#' @examples
#' # turn the signed TF to gene table into regulon gene sets
#' sc <- demo_single_cells()
#' grn <- scenic_grn_sc(
#'   sc,
#'   tf_ids = sprintf("gene_%02d", 1:5),
#'   scenic_params = params_scenic(
#'     min_counts = 1L,
#'     learner_params = list(n_trees = 20L)
#'   ),
#'   .verbose = FALSE
#' )
#' grn <- identify_tf_to_genes(
#'   grn,
#'   method = "top_k",
#'   k_tfs = 3L,
#'   .verbose = FALSE
#' )
#' grn <- tf_to_genes_correlations(grn, object = sc, .verbose = FALSE)
#' lengths(build_regulons(
#'   grn,
#'   use_leading_edge = FALSE,
#'   min_genes = 3L,
#'   .verbose = FALSE
#' ))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
build_regulons <- function(
  x,
  use_leading_edge = TRUE,
  add_tf = TRUE,
  min_genes = 10L,
  mode = c("activating", "repressing", "both"),
  .verbose = TRUE
) {
  UseMethod("build_regulons")
}

#' @rdname build_regulons
#'
#' @export
build_regulons.ScenicGrn <- function(
  x,
  use_leading_edge = TRUE,
  add_tf = TRUE,
  min_genes = 10L,
  mode = c("activating", "repressing", "both"),
  .verbose = TRUE
) {
  mode <- match.arg(mode)

  # checks
  checkmate::assertClass(x, "ScenicGrn")
  checkmate::qassert(use_leading_edge, "B1")
  checkmate::qassert(add_tf, "B1")
  checkmate::qassert(min_genes, "I1[1,)")
  checkmate::assertChoice(mode, c("activating", "repressing", "both"))
  checkmate::qassert(.verbose, "B1")

  tf_to_gene <- get_tf_to_gene(x)

  # early return
  if (is.null(tf_to_gene) || nrow(tf_to_gene) == 0) {
    warning(paste(
      "No TF to gene pairs found. Returning NULL.",
      "Did you run identify_tf_to_genes()?"
    ))
    return(NULL)
  }

  if (use_leading_edge) {
    if (!"in_leading_edge" %in% names(tf_to_gene)) {
      warning(paste(
        "No `in_leading_edge` column found, so the CisTarget filter is",
        "skipped. Did you run tf_to_genes_motif_enrichment()?"
      ))
    } else {
      tf_to_gene <- tf_to_gene[(in_leading_edge)]
    }
  }

  # the sign is only there once tf_to_genes_correlations() has run
  if ("cor_sign" %in% names(tf_to_gene)) {
    keep <- switch(mode, activating = 1L, repressing = -1L, both = c(-1L, 1L))
    tf_to_gene <- tf_to_gene[cor_sign %in% keep]
  } else if (mode != "activating") {
    warning(paste(
      "No `cor_sign` column found, so `mode` is ignored.",
      "Did you run tf_to_genes_correlations()?"
    ))
  }

  if (nrow(tf_to_gene) == 0) {
    warning("No TF to gene pairs survived the filters. Returning NULL.")
    return(NULL)
  }

  # with mode = "both" a TF can carry an activating and a repressing regulon,
  # so the sign has to be part of the name
  split_key <- if (mode == "both" && "cor_sign" %in% names(tf_to_gene)) {
    paste0(
      tf_to_gene$tf,
      data.table::fifelse(tf_to_gene$cor_sign > 0L, "_pos", "_neg")
    )
  } else {
    tf_to_gene$tf
  }

  regulons <- split(tf_to_gene$gene, split_key)

  if (add_tf) {
    tf_per_regulon <- split(tf_to_gene$tf, split_key)
    regulons <- purrr::map2(
      regulons,
      tf_per_regulon,
      \(genes, tf) unique(c(tf[1], genes))
    )
  } else {
    regulons <- purrr::map(regulons, unique)
  }

  n_before <- length(regulons)
  regulons <- regulons[purrr::map_int(regulons, length) >= min_genes]

  if (length(regulons) == 0) {
    warning("No regulons left after the size filter. Returning NULL.")
    return(NULL)
  }

  if (.verbose) {
    message(sprintf(
      "Built %d regulons (%d dropped below %d genes). Median size: %.0f",
      length(regulons),
      n_before - length(regulons),
      min_genes,
      stats::median(purrr::map_int(regulons, length))
    ))
  }

  return(regulons)
}

## fast clusters ---------------------------------------------------------------

### getters --------------------------------------------------------------------

#' @rdname get_data
#'
#' @export
get_data.SingleCellFastClusters <- function(x, ...) {
  checkmate::assertClass(x, "SingleCellFastClusters")
  res <- data.table::copy(x$memberships)

  res <- .add_is_obs_attr(res)

  res
}

#' Get k-means centroids from a fast cluster result
#'
#' @param x `SingleCellFastClusters` object.
#'
#' @export
#'
#' @examples
#' # the k-means centroids the graph clustering was built on
#' sc <- demo_single_cells()
#' res <- fast_cluster_sc(
#'   sc,
#'   resolutions = 1.0,
#'   fc_params = params_sc_fast_cluster(n_centroids = 30L),
#'   return_kmeans = TRUE,
#'   .verbose = FALSE
#' )
#' dim(get_centroids_sc(res))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
get_centroids_sc <- function(x) {
  UseMethod("get_centroids_sc")
}

#' @rdname get_centroids_sc
#'
#' @export
get_centroids_sc.SingleCellFastClusters <- function(x) {
  checkmate::assertClass(x, "SingleCellFastClusters")
  if (is.null(x$centroids)) {
    warning(paste(
      "No centroids stored. Did you set return_kmeans = TRUE?",
      "Returning NULL."
    ))
  }
  x$centroids
}

#' Get k-means cluster assignments from a fast cluster result
#'
#' @param x `SingleCellFastClusters` object.
#'
#' @export
#'
#' @examples
#' # the centroid each cell was assigned to
#' sc <- demo_single_cells()
#' res <- fast_cluster_sc(
#'   sc,
#'   resolutions = 1.0,
#'   fc_params = params_sc_fast_cluster(n_centroids = 30L),
#'   return_kmeans = TRUE,
#'   .verbose = FALSE
#' )
#' head(get_kmeans_clusters(res))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
get_kmeans_clusters <- function(x) {
  UseMethod("get_kmeans_clusters")
}

#' @rdname get_kmeans_clusters
#'
#' @export
get_kmeans_clusters.SingleCellFastClusters <- function(x) {
  checkmate::assertClass(x, "SingleCellFastClusters")
  if (is.null(x$k_means_cluster)) {
    warning(paste(
      "No k-means clusters stored. Did you set return_kmeans = TRUE?",
      "Returning NULL."
    ))
  }
  x$k_means_cluster
}

### primitives -----------------------------------------------------------------

#' @export
#'
#' @keywords internal
print.SingleCellFastClusters <- function(x, ...) {
  cat(sprintf(
    "SingleCellFastClusters: %d cells, %d resolutions\n",
    nrow(x$memberships),
    length(x$resolutions)
  ))
  cat(sprintf("  Resolutions: %s\n", paste(x$resolutions, collapse = ", ")))
  cat(sprintf("  Grid stats stored: %s\n", !is.null(x$stats)))
  cat(sprintf("  k-means stored:    %s\n", !is.null(x$centroids)))

  invisible(x)
}

## sctypes ---------------------------------------------------------------------

### getters --------------------------------------------------------------------

#' @rdname get_scores
#'
#' @returns A numeric matrix of cells x cell types.
#'
#' @export
get_scores.ScTypeResults <- function(x, ...) {
  checkmate::assertClass(x, "ScTypeResults")
  m <- matrix(x$scores, nrow = x$n_cells, ncol = x$n_cell_types, byrow = TRUE)
  colnames(m) <- x$cell_types
  m
}

### cluster scoring ------------------------------------------------------------

#' Score clusters based on ScType
#'
#' @param x `ScTypeResults` object.
#' @param cluster_labels Integer vector. Cluster assignment, of length of the
#' scored cells.
#'
#' @returns A `data.table` with cluster_id, cell_type, scores and n_cells.
#'
#' @export
#'
#' @examples
#' # aggregate the per cell ScType scores onto a clustering
#' sc <- demo_single_cells()
#' markers <- data.table::data.table(
#'   cell_type = rep(sprintf("cell_type_%i", 1:3), each = 10),
#'   gene_id = sprintf("gene_%02d", 1:30)
#' )
#' cell_markers <- prepare_cell_markers(obj = sc, marker_df = markers)
#' scores <- calc_sc_type_scores(
#'   sc,
#'   cell_marker_list = cell_markers,
#'   .verbose = FALSE
#' )
#' clusters <- fast_cluster_sc(
#'   sc,
#'   resolutions = 1.0,
#'   fc_params = params_sc_fast_cluster(n_centroids = 30L),
#'   .verbose = FALSE
#' )
#' head(score_clusters(scores, cluster_labels = get_data(clusters)$res_1))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
score_clusters <- function(x, cluster_labels) {
  UseMethod("score_clusters")
}

#' @rdname score_clusters
#'
#' @export
score_clusters.ScTypeResults <- function(x, cluster_labels) {
  checkmate::assertClass(x, "ScTypeResults")
  checkmate::assertIntegerish(cluster_labels, len = x$n_cells)

  res <- rs_sc_type_cluster_assignment(
    sc_type_res = x,
    cluster_labels = as.integer(cluster_labels)
  )

  res <- data.table::setDT(res)

  return(res)
}

### per-cell assignment --------------------------------------------------------

#' Map 1-based ScType indices onto cell type names
#'
#' @param idx Integer vector. 1-based indices, `0L` denoting Unknown.
#' @param cell_types Character vector. The cell type names.
#'
#' @returns A character vector with `NA_character_` for the Unknowns.
#'
#' @keywords internal
.sc_type_labels <- function(idx, cell_types) {
  labels <- rep(NA_character_, length(idx))
  called <- idx > 0L
  labels[called] <- cell_types[idx[called]]
  labels
}

#' Constructor for the per-cell ScType results
#'
#' @param res List. The raw output of `rs_sc_type_assign_cells()`.
#'
#' @returns An `ScTypeCellResults` object, a list with
#' \itemize{
#'   \item cell_types - Character vector. The scored cell types.
#'   \item assignments - Character vector. Per-cell call, `NA` for Unknown.
#'   \item scores - Numeric vector. Winning score per cell.
#'   \item margins - Numeric vector. Best minus second best score per cell. A
#'   small margin flags an ambiguous call.
#'   \item agreement - Numeric vector. Fraction of sNN neighbours sharing the
#'   call. `NULL` if no graph was used.
#'   \item hybrid - Character vector. The hybrid call, `NULL` if no cluster
#'   column was provided.
#'   \item composition - A `data.table` with the per-cluster composition, or
#'   `NULL`.
#'   \item counts - Cluster by cell type count matrix, or `NULL`.
#' }
#'
#' @keywords internal
new_sc_type_cell_results <- function(res) {
  cell_types <- res$cell_types

  out <- list(
    cell_types = cell_types,
    assignments = .sc_type_labels(res$assignments, cell_types),
    scores = res$scores,
    margins = res$margins,
    agreement = res$agreement,
    hybrid = NULL,
    composition = NULL,
    counts = NULL
  )

  if (!is.null(res$composition)) {
    comp <- res$composition
    out$hybrid <- .sc_type_labels(res$hybrid_assignments, cell_types)
    out$composition <- data.table::data.table(
      cluster_id = comp$cluster_id,
      n_cells = comp$n_cells,
      n_unknown = comp$n_unknown,
      dominant = .sc_type_labels(comp$dominant, cell_types),
      purity = comp$purity,
      second = .sc_type_labels(comp$second, cell_types),
      second_fraction = comp$second_fraction,
      entropy = comp$entropy,
      cluster_mixed = comp$cluster_mixed
    )
    out$counts <- comp$counts
    colnames(out$counts) <- cell_types
    rownames(out$counts) <- comp$cluster_id
  }

  class(out) <- "ScTypeCellResults"

  out
}

#' @rdname get_scores
#'
#' @returns A numeric vector with the winning score per cell.
#'
#' @export
get_scores.ScTypeCellResults <- function(x, ...) {
  checkmate::assertClass(x, "ScTypeCellResults")
  x$scores
}

### primitives -----------------------------------------------------------------

#' @export
#'
#' @keywords internal
print.ScTypeCellResults <- function(x, ...) {
  cat(sprintf(
    "ScTypeCellResults: %d cells, %d cell types\n",
    length(x$assignments),
    length(x$cell_types)
  ))
  cat(sprintf("  Unknown cells:  %d\n", sum(is.na(x$assignments))))
  cat(sprintf("  Smoothing used: %s\n", !is.null(x$agreement)))
  if (is.null(x$composition)) {
    cat("  Cluster composition: not calculated\n")
  } else {
    cat(sprintf(
      "  Mixed clusters: %d out of %d\n",
      sum(x$composition$cluster_mixed),
      nrow(x$composition)
    ))
  }

  invisible(x)
}

#' @export
#'
#' @keywords internal
print.ScTypeResults <- function(x, ...) {
  cat(sprintf(
    "ScTypeResults: %d cells, %d cell types\n",
    x$n_cells,
    x$n_cell_types
  ))
  cat(sprintf("  Cell types: %s\n", paste(x$cell_types, collapse = ", ")))

  invisible(x)
}

## nmf result classes ----------------------------------------------------------

### NmfResult ------------------------------------------------------------------

#' Constructor for single-run NMF results
#'
#' @description
#' Stores the W (genes x components) and H (components x cells) matrices from
#' a single HALS NMF run, plus convergence metadata and provenance information.
#'
#' @param nmf_res Named list. Output of [rs_nmf_single_sc()] or
#' [rs_nmf_single_mc()]. Must contain `w`, `h`, `final_loss`, `n_iter`,
#' `converged`.
#' @param gene_ids Character vector. Gene identifiers for the rows of W.
#' @param cell_ids Character vector. Cell (or meta cell) identifiers for the
#' columns of H.
#' @param cell_indices Integer vector. 0-indexed cell positions used in the
#' run (Rust-side indices, kept for re-running / cross-referencing).
#' @param source_class String. One of `c("SingleCells", "MetaCells")`.
#' @param params List. The full set of parameters used for the run.
#'
#' @returns An object of class `NmfResult`.
#'
#' @export
#'
#' @keywords internal
new_nmf_result <- function(
  nmf_res,
  gene_ids,
  cell_ids,
  cell_indices,
  source_class,
  params
) {
  checkmate::assertList(nmf_res)
  checkmate::assertNames(
    names(nmf_res),
    must.include = c("w", "h", "final_loss", "n_iter", "converged")
  )
  checkmate::qassert(gene_ids, "S+")
  checkmate::qassert(cell_ids, "S+")
  checkmate::qassert(cell_indices, "I+")
  checkmate::assertChoice(source_class, c("SingleCells", "MetaCells"))
  checkmate::assertList(params)

  w <- t(nmf_res$h)
  h <- t(nmf_res$w)

  k <- ncol(w)
  comp_names <- sprintf("comp_%02d", seq_len(k))

  rownames(w) <- gene_ids
  colnames(w) <- comp_names
  rownames(h) <- comp_names
  colnames(h) <- cell_ids

  res <- list(
    w = w,
    h = h,
    gene_ids = gene_ids,
    cell_ids = cell_ids,
    cell_indices = cell_indices,
    final_loss = nmf_res$final_loss,
    n_iter = nmf_res$n_iter,
    converged = nmf_res$converged,
    source_class = source_class,
    params = params
  )

  class(res) <- "NmfResult"
  res
}

#### primitives ----------------------------------------------------------------

#' @export
#'
#' @keywords internal
print.NmfResult <- function(x, ...) {
  cat("NmfResult (single-run HALS NMF)\n")
  cat(sprintf("  Source class:     %s\n", x$source_class))
  cat(sprintf("  No genes:         %d\n", nrow(x$w)))
  cat(sprintf("  No cells:         %d\n", ncol(x$h)))
  cat(sprintf("  No components:    %d\n", ncol(x$w)))
  cat(sprintf("  Final loss:       %.4g\n", x$final_loss))
  cat(sprintf("  Iterations:       %d\n", x$n_iter))
  cat(sprintf("  Converged:        %s\n", x$converged))
  cat(sprintf("  Preprocessing:    %s\n", x$params$preprocessing))
  invisible(x)
}

#' @export
#'
#' @keywords internal
dim.NmfResult <- function(x) {
  c(nrow(x$w), ncol(x$h), ncol(x$w))
}

#### transforms ----------------------------------------------------------------

#' @export
as.matrix.NmfResult <- function(x, which = c("w", "h"), ...) {
  which <- match.arg(which)
  x[[which]]
}

#### getters -------------------------------------------------------------------

#' Get the W (gene loadings) matrix
#'
#' @param x An object holding NMF results.
#'
#' @export
#'
#' @examples
#' # gene loadings of a five factor NMF
#' sc <- demo_single_cells()
#' res <- nmf_sc(sc, k = 5L, .verbose = FALSE)
#' dim(get_w(res))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
get_w <- function(x) {
  UseMethod("get_w")
}

#' @rdname get_w
#'
#' @export
get_w.NmfResult <- function(x) {
  checkmate::assertClass(x, "NmfResult")
  x$w
}

#' Get the H (cell activations) matrix
#'
#' @param x An object holding NMF results.
#'
#' @export
#'
#' @examples
#' # per cell activations of a five factor NMF
#' sc <- demo_single_cells()
#' res <- nmf_sc(sc, k = 5L, .verbose = FALSE)
#' dim(get_h(res))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
get_h <- function(x) {
  UseMethod("get_h")
}

#' @rdname get_h
#'
#' @export
get_h.NmfResult <- function(x) {
  checkmate::assertClass(x, "NmfResult")
  x$h
}

#' @method get_params NmfResult
#'
#' @export
S7::method(get_params, S7::new_S3_class("NmfResult")) <-
  function(object, to_json = FALSE, pretty_json = FALSE) {
    get_params.NmfResult(
      object = object,
      to_json = to_json,
      pretty_json = pretty_json
    )
  }

#' @rdname get_params
#'
#' @export
get_params.NmfResult <- function(
  object,
  to_json = FALSE,
  pretty_json = FALSE
) {
  checkmate::assertClass(object, "NmfResult")
  checkmate::qassert(to_json, "B1")
  checkmate::qassert(pretty_json, "B1")

  to_ret <- object[["params"]]
  if (to_json) {
    to_ret <- jsonlite::toJSON(to_ret)
  }
  if (to_json && pretty_json) {
    to_ret <- jsonlite::prettify(to_ret)
  }
  to_ret
}

#' @rdname get_data
#'
#' @export
get_data.NmfResult <- function(x, ...) {
  checkmate::assertClass(x, "NmfResult")

  obs_dt <- data.table::as.data.table(t(x$h))
  obs_dt[, cell_idx := (x$cell_indices + 1L)]

  obs_dt <- .add_is_obs_attr(obs_dt)
  obs_dt
}

### StabilisedNmfResult --------------------------------------------------------

#' Constructor for stabilised (multi-run) NMF results
#'
#' @description
#' Stores the column-bound W matrices across runs, per-run H matrices,
#' per-run losses and convergence flags, plus the index of the best run.
#'
#' @param nmf_res Named list. Output of [rs_nmf_multi_sc()] or
#' [rs_nmf_multi_mc()]. Must contain `w_all`, `h_per_run`, `losses`,
#' `converged`, `best_idx`.
#' @param gene_ids Character vector. Gene identifiers for the rows of W.
#' @param cell_ids Character vector. Cell identifiers for the columns of H.
#' @param cell_indices Integer vector. 0-indexed cell positions used in the run.
#' @param source_class String. One of `c("SingleCells", "MetaCells")`.
#' @param params List. The full set of parameters used for the run.
#'
#' @returns An object of class `StabilisedNmfResult`.
#'
#' @export
#'
#' @keywords internal
new_stabilised_nmf_result <- function(
  nmf_res,
  gene_ids,
  cell_ids,
  cell_indices,
  source_class,
  params
) {
  checkmate::assertList(nmf_res)
  checkmate::assertNames(
    names(nmf_res),
    must.include = c("w_all", "h_per_run", "losses", "converged", "best_idx")
  )
  checkmate::qassert(gene_ids, "S+")
  checkmate::qassert(cell_ids, "S+")
  checkmate::qassert(cell_indices, "I+")
  checkmate::assertChoice(source_class, c("SingleCells", "MetaCells"))
  checkmate::assertList(params)

  k <- params$k
  n_runs <- length(nmf_res$h_per_run)
  comp_names <- sprintf("comp_%02d", seq_len(k))

  # Each h_per_run entry is (k x n_genes) from Rust; transpose to (n_genes x k)
  # and column-bind into w_all-style matrix.
  w_all <- do.call(cbind, lapply(nmf_res$h_per_run, t))

  # Each w in the original w_all column block is the cell-loading matrix;
  # transpose into per-run H matrices of shape (k x n_cells).
  h_per_run <- lapply(seq_len(n_runs), function(i) {
    col_start <- (i - 1L) * k + 1L
    col_end <- i * k
    t(nmf_res$w_all[, col_start:col_end, drop = FALSE])
  })

  w_all_colnames <- as.vector(outer(
    comp_names,
    sprintf("run_%02d", seq_len(n_runs)),
    function(comp, run) paste(run, comp, sep = ".")
  ))
  rownames(w_all) <- gene_ids
  colnames(w_all) <- w_all_colnames

  h_per_run <- lapply(h_per_run, function(h) {
    rownames(h) <- comp_names
    colnames(h) <- cell_ids
    h
  })
  names(h_per_run) <- sprintf("run_%02d", seq_len(n_runs))

  res <- list(
    w_all = w_all,
    h_per_run = h_per_run,
    gene_ids = gene_ids,
    cell_ids = cell_ids,
    cell_indices = cell_indices,
    losses = nmf_res$losses,
    converged = nmf_res$converged,
    best_idx = nmf_res$best_idx,
    source_class = source_class,
    params = params
  )

  class(res) <- "StabilisedNmfResult"
  res
}

#### primitives ----------------------------------------------------------------

#' @export
#'
#' @keywords internal
print.StabilisedNmfResult <- function(x, ...) {
  n_runs <- length(x$h_per_run)
  cat("StabilisedNmfResult (multi-run HALS NMF)\n")
  cat(sprintf("  Source class:     %s\n", x$source_class))
  cat(sprintf("  No genes:         %d\n", nrow(x$w_all)))
  cat(sprintf("  No cells:         %d\n", ncol(x$h_per_run[[1]])))
  cat(sprintf("  No components:    %d\n", x$params$k))
  cat(sprintf("  No runs:          %d\n", n_runs))
  cat(sprintf("  No converged:     %d / %d\n", sum(x$converged), n_runs))
  cat(sprintf(
    "  Loss range:       [%.4g, %.4g]\n",
    min(x$losses),
    max(x$losses)
  ))
  cat(sprintf(
    "  Best run:         %d (loss = %.4g)\n",
    x$best_idx,
    x$losses[x$best_idx]
  ))
  cat(sprintf("  Preprocessing:    %s\n", x$params$preprocessing))
  invisible(x)
}

#### getters -------------------------------------------------------------------

#' @rdname get_w
#'
#' @export
get_w.StabilisedNmfResult <- function(x) {
  checkmate::assertClass(x, "StabilisedNmfResult")
  x$w_all
}

#' @rdname get_h
#'
#' @export
get_h.StabilisedNmfResult <- function(x) {
  checkmate::assertClass(x, "StabilisedNmfResult")
  x$h_per_run
}

#' Get the best run from a stabilised NMF result
#'
#' @description
#' Extracts the run with the lowest reconstruction loss and returns it as a
#' single-run `NmfResult` for downstream methods.
#'
#' @param x `StabilisedNmfResult` object.
#'
#' @returns An `NmfResult` containing the W/H of the best run.
#'
#' @export
#'
#' @examples
#' # the restart with the lowest reconstruction loss
#' sc <- demo_single_cells()
#' res <- stabilised_nmf_sc(sc, k = 5L, n_runs = 5L, .verbose = FALSE)
#' get_best_run(res)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
get_best_run <- function(x) {
  UseMethod("get_best_run")
}

#' @rdname get_best_run
#'
#' @export
get_best_run.StabilisedNmfResult <- function(x) {
  checkmate::assertClass(x, "StabilisedNmfResult")

  k <- x$params$k
  best <- x$best_idx
  col_start <- (best - 1L) * k + 1L
  col_end <- best * k

  w_best <- x$w_all[, col_start:col_end, drop = FALSE]
  h_best <- x$h_per_run[[best]]

  comp_names <- sprintf("comp_%02d", seq_len(k))
  colnames(w_best) <- comp_names
  rownames(h_best) <- comp_names

  res <- list(
    w = w_best,
    h = h_best,
    gene_ids = x$gene_ids,
    cell_ids = x$cell_ids,
    cell_indices = x$cell_indices,
    final_loss = x$losses[best],
    n_iter = NA_integer_,
    converged = x$converged[best],
    source_class = x$source_class,
    params = x$params
  )

  class(res) <- "NmfResult"
  res
}

#' @method get_params StabilisedNmfResult
#'
#' @export
S7::method(get_params, S7::new_S3_class("StabilisedNmfResult")) <-
  function(object, to_json = FALSE, pretty_json = FALSE) {
    get_params.StabilisedNmfResult(
      object = object,
      to_json = to_json,
      pretty_json = pretty_json
    )
  }

#' @rdname get_params
#'
#' @export
get_params.StabilisedNmfResult <- function(
  object,
  to_json = FALSE,
  pretty_json = FALSE
) {
  checkmate::assertClass(object, "StabilisedNmfResult")
  checkmate::qassert(to_json, "B1")
  checkmate::qassert(pretty_json, "B1")

  to_ret <- object[["params"]]
  if (to_json) {
    to_ret <- jsonlite::toJSON(to_ret)
  }
  if (to_json && pretty_json) {
    to_ret <- jsonlite::prettify(to_ret)
  }
  to_ret
}

### ConsensusNmfResult ---------------------------------------------------------

#' Assemble the per-component consensus diagnostics
#'
#' @description
#' Turns the flat vectors the Rust side returns into one row per pooled
#' component. Rust pools component `j` of restart `r` at position `k * r + j`,
#' which is the order [bixverse::new_stabilised_nmf_result()] builds its
#' `w_all` column names in, so `component_id` joins straight onto the columns
#' of `get_w()` on a stabilised fit.
#'
#' @param nmf_res Named list. Raw consensus output, needs `labels`,
#' `local_density`, `kept` and `silhouette`.
#' @param k Integer. Components per restart.
#' @param n_runs Integer. Number of restarts.
#'
#' @returns A data.table with one row per pooled component and the columns
#' `component_id`, `run`, `component`, `pooled_idx`, `cluster`,
#' `local_density`, `silhouette` and `kept`. Dropped components carry `NA` in
#' `cluster` and `silhouette`.
#'
#' @keywords internal
.nmf_cluster_dt <- function(nmf_res, k, n_runs) {
  checkmate::assertList(nmf_res)
  checkmate::assertNames(
    names(nmf_res),
    must.include = c("labels", "local_density", "kept", "silhouette")
  )
  checkmate::qassert(k, "I1[1,)")
  checkmate::qassert(n_runs, "I1[1,)")

  n_pooled <- k * n_runs
  run <- rep(seq_len(n_runs), each = k)
  component <- rep(seq_len(k), times = n_runs)

  # `silhouette` is only as long as `kept`, so widen it back out rather than
  # handing the user two vectors of different lengths to line up themselves.
  silhouette <- rep(NA_real_, n_pooled)
  silhouette[nmf_res$kept] <- nmf_res$silhouette

  data.table::data.table(
    component_id = sprintf("run_%02d.comp_%02d", run, component),
    run = run,
    component = component,
    pooled_idx = seq_len(n_pooled),
    cluster = as.integer(nmf_res$labels),
    local_density = nmf_res$local_density,
    silhouette = silhouette,
    kept = seq_len(n_pooled) %in% nmf_res$kept
  )
}

#' Constructor for consensus NMF results
#'
#' @description
#' Stores the consensus W (genes x components) and H (components x cells)
#' matrices, the relative reconstruction errors and the clustering diagnostics
#' that produced them.
#'
#' @param nmf_res Named list. Output of [rs_nmf_consensus_sc()] or
#' [rs_nmf_consensus_mc()]. Must contain `w`, `h`, `rel_error`,
#' `rel_run_errors`, `labels`, `local_density`, `kept`, `silhouette`,
#' `stability`, `cluster_sizes`, `n_dropped`, `n_empty_clusters`.
#' @param gene_ids Character vector. Gene identifiers for the rows of W.
#' @param cell_ids Character vector. Cell (or meta cell) identifiers for the
#' columns of H.
#' @param cell_indices Integer vector. 0-indexed cell positions used in the
#' run (Rust-side indices, kept for re-running / cross-referencing).
#' @param source_class String. One of `c("SingleCells", "MetaCells")`.
#' @param params List. The full set of parameters used for the run.
#'
#' @returns An object of class `ConsensusNmfResult`.
#'
#' @references Kotliar et al., eLife, 2019
#'
#' @export
#'
#' @keywords internal
new_consensus_nmf_result <- function(
  nmf_res,
  gene_ids,
  cell_ids,
  cell_indices,
  source_class,
  params
) {
  checkmate::assertList(nmf_res)
  checkmate::assertNames(
    names(nmf_res),
    must.include = c(
      "w",
      "h",
      "rel_error",
      "rel_run_errors",
      "labels",
      "local_density",
      "kept",
      "silhouette",
      "stability",
      "cluster_sizes",
      "n_dropped",
      "n_empty_clusters"
    )
  )
  checkmate::qassert(gene_ids, "S+")
  checkmate::qassert(cell_ids, "S+")
  checkmate::qassert(cell_indices, "I+")
  checkmate::assertChoice(source_class, c("SingleCells", "MetaCells"))
  checkmate::assertList(params)

  # Rust factorises cells x genes, so its `w` is cells x k and its `h` is
  # k x genes. Flip both, same as new_nmf_result().
  w <- t(nmf_res$h)
  h <- t(nmf_res$w)

  k <- ncol(w)
  n_runs <- length(nmf_res$rel_run_errors)
  comp_names <- sprintf("comp_%02d", seq_len(k))

  rownames(w) <- gene_ids
  colnames(w) <- comp_names
  rownames(h) <- comp_names
  colnames(h) <- cell_ids

  res <- list(
    w = w,
    h = h,
    gene_ids = gene_ids,
    cell_ids = cell_ids,
    cell_indices = cell_indices,
    stability = nmf_res$stability,
    rel_error = nmf_res$rel_error,
    rel_run_errors = nmf_res$rel_run_errors,
    clusters = .nmf_cluster_dt(nmf_res, k = k, n_runs = n_runs),
    cluster_sizes = data.table::data.table(
      cluster = seq_len(k),
      n = as.integer(nmf_res$cluster_sizes)
    ),
    n_dropped = nmf_res$n_dropped,
    n_empty_clusters = nmf_res$n_empty_clusters,
    source_class = source_class,
    params = params
  )

  class(res) <- "ConsensusNmfResult"
  res
}

#### primitives ----------------------------------------------------------------

#' @export
#'
#' @keywords internal
print.ConsensusNmfResult <- function(x, ...) {
  cat("ConsensusNmfResult (consensus HALS NMF)\n")
  cat(sprintf("  Source class:     %s\n", x$source_class))
  cat(sprintf("  No genes:         %d\n", nrow(x$w)))
  cat(sprintf("  No cells:         %d\n", ncol(x$h)))
  cat(sprintf("  No components:    %d\n", ncol(x$w)))
  cat(sprintf("  No runs:          %d\n", length(x$rel_run_errors)))
  cat(sprintf("  Stability:        %.4g\n", x$stability))
  cat(sprintf("  Relative error:   %.4g\n", x$rel_error))
  cat(sprintf(
    "  Dropped:          %d / %d components\n",
    x$n_dropped,
    nrow(x$clusters)
  ))
  cat(sprintf("  Preprocessing:    %s\n", x$params$preprocessing))
  invisible(x)
}

#' @export
#'
#' @keywords internal
dim.ConsensusNmfResult <- function(x) {
  c(nrow(x$w), ncol(x$h), ncol(x$w))
}

#### transforms ----------------------------------------------------------------

#' @export
as.matrix.ConsensusNmfResult <- function(x, which = c("w", "h"), ...) {
  which <- match.arg(which)
  x[[which]]
}

#### getters -------------------------------------------------------------------

#' @rdname get_w
#'
#' @export
get_w.ConsensusNmfResult <- function(x) {
  checkmate::assertClass(x, "ConsensusNmfResult")
  x$w
}

#' @rdname get_h
#'
#' @export
get_h.ConsensusNmfResult <- function(x) {
  checkmate::assertClass(x, "ConsensusNmfResult")
  x$h
}

#' Get the consensus NMF stability diagnostics
#'
#' @description
#' Returns the mean silhouette of the consensus clusters, the relative
#' reconstruction errors and the per-component clustering table. A stability
#' near 1 means every restart found the same programmes; a low one means the
#' factorisation is not reproducible at this `k`.
#'
#' @param x An object holding consensus NMF results.
#'
#' @returns A list with `stability`, `rel_error`, `rel_run_errors`, `clusters`,
#' `cluster_sizes`, `n_dropped` and `n_empty_clusters`.
#'
#' @export
#'
#' @examples
#' # how much the restarts agreed on the consensus factors
#' sc <- demo_single_cells()
#' res <- consensus_nmf_sc(
#'   sc,
#'   k = 5L,
#'   n_runs = 5L,
#'   nmf_consensus_params = params_nmf_consensus(density_threshold = 2),
#'   .verbose = FALSE
#' )
#' get_stability(res)$stability
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
get_stability <- function(x) {
  UseMethod("get_stability")
}

#' @rdname get_stability
#'
#' @export
get_stability.ConsensusNmfResult <- function(x) {
  checkmate::assertClass(x, "ConsensusNmfResult")
  list(
    stability = x$stability,
    rel_error = x$rel_error,
    rel_run_errors = x$rel_run_errors,
    clusters = x$clusters,
    cluster_sizes = x$cluster_sizes,
    n_dropped = x$n_dropped,
    n_empty_clusters = x$n_empty_clusters
  )
}

#' @method get_params ConsensusNmfResult
#'
#' @export
S7::method(get_params, S7::new_S3_class("ConsensusNmfResult")) <-
  function(object, to_json = FALSE, pretty_json = FALSE) {
    get_params.ConsensusNmfResult(
      object = object,
      to_json = to_json,
      pretty_json = pretty_json
    )
  }

#' @rdname get_params
#'
#' @export
get_params.ConsensusNmfResult <- function(
  object,
  to_json = FALSE,
  pretty_json = FALSE
) {
  checkmate::assertClass(object, "ConsensusNmfResult")
  checkmate::qassert(to_json, "B1")
  checkmate::qassert(pretty_json, "B1")

  to_ret <- object[["params"]]
  if (to_json) {
    to_ret <- jsonlite::toJSON(to_ret)
  }
  if (to_json && pretty_json) {
    to_ret <- jsonlite::prettify(to_ret)
  }
  to_ret
}

#' @rdname get_data
#'
#' @export
get_data.ConsensusNmfResult <- function(x, ...) {
  checkmate::assertClass(x, "ConsensusNmfResult")

  obs_dt <- data.table::as.data.table(t(x$h))
  obs_dt[, cell_idx := (x$cell_indices + 1L)]

  obs_dt <- .add_is_obs_attr(obs_dt)
  obs_dt
}

### NmfKSweepResult ------------------------------------------------------------

#' Constructor for NMF k sweep results
#'
#' @description
#' Wraps the diagnostics of a consensus NMF sweep over several `k` in a
#' data.table, one row per `k`. Subclassing the data.table rather than boxing
#' it means `[`, `order()` and friends keep working.
#'
#' @param sweep_res Named list. Output of [rs_nmf_k_sweep_bulk()],
#' [rs_nmf_k_sweep_sc()] or [rs_nmf_k_sweep_mc()]. Must contain `k`,
#' `stability`, `best_error`, `median_error`, `consensus_failed`, `n_dropped`,
#' `n_empty_clusters` and `n_converged`.
#' @param source_class String. One of
#' `c("BulkCoExp", "SingleCells", "MetaCells")`.
#' @param params List. The full set of parameters used for the sweep.
#'
#' @returns An object of class `NmfKSweepResult`, which is also a data.table.
#' `stability` is `NA` for any `k` where the consensus step failed.
#'
#' @references Kotliar et al., eLife, 2019
#'
#' @export
#'
#' @keywords internal
new_nmf_k_sweep_result <- function(sweep_res, source_class, params) {
  checkmate::assertList(sweep_res)
  checkmate::assertNames(
    names(sweep_res),
    must.include = c(
      "k",
      "stability",
      "best_error",
      "median_error",
      "consensus_failed",
      "n_dropped",
      "n_empty_clusters",
      "n_converged"
    )
  )
  checkmate::assertChoice(
    source_class,
    c("BulkCoExp", "SingleCells", "MetaCells")
  )
  checkmate::assertList(params)

  dt <- data.table::as.data.table(sweep_res)

  # Rust hands back NaN for a failed consensus step. Make that an honest NA
  # rather than something that plots as a gap nobody noticed.
  data.table::set(
    dt,
    i = which(dt$consensus_failed),
    j = "stability",
    value = NA_real_
  )

  n_failed <- sum(dt$consensus_failed)
  if (n_failed > 0L) {
    warning(sprintf(
      paste(
        "The consensus step failed for %d of %d values of k (too few",
        "components survived the density filter). Their stability is NA.",
        "Raise `density_threshold` in params_nmf_consensus() or add restarts."
      ),
      n_failed,
      nrow(dt)
    ))
  }

  n_empty <- sum(dt$n_empty_clusters > 0L)
  if (n_empty > 0L) {
    warning(sprintf(
      paste(
        "%d of %d values of k left at least one cluster empty. Stability is",
        "reported as 0 when fewer than two clusters are populated, so treat",
        "those rows as uninformative rather than as genuinely unstable."
      ),
      n_empty,
      nrow(dt)
    ))
  }

  data.table::setattr(dt, "source_class", source_class)
  data.table::setattr(dt, "params", params)
  data.table::setattr(
    dt,
    "class",
    c("NmfKSweepResult", "data.table", "data.frame")
  )
  dt
}

#### primitives ----------------------------------------------------------------

#' @export
#'
#' @keywords internal
print.NmfKSweepResult <- function(x, ...) {
  usable <- x[which(!is.na(x$stability)), ]
  cat("NmfKSweepResult (consensus NMF k sweep)\n")
  cat(sprintf("  Source class:     %s\n", attr(x, "source_class")))
  cat(sprintf("  k range:          %d to %d\n", min(x$k), max(x$k)))
  cat(sprintf("  No runs per k:    %d\n", attr(x, "params")$n_runs))
  if (nrow(usable) > 0L) {
    cat(sprintf(
      "  Most stable k:    %d (stability = %.4g)\n",
      usable$k[which.max(usable$stability)],
      max(usable$stability)
    ))
  } else {
    cat("  Most stable k:    none, every k failed the consensus step\n")
  }
  cat("\n")
  NextMethod()
  invisible(x)
}

#' Plot a consensus NMF k sweep
#'
#' @description
#' Stability and relative reconstruction error against `k`, the standard cNMF
#' diagnostic. Pick the `k` where stability is still high and the error curve
#' has not yet flattened out. Values of `k` whose consensus step failed have no
#' stability point.
#'
#' @param x `NmfKSweepResult` object.
#' @param ... Additional params. Currently unused.
#'
#' @returns A `ggplot2` object with the two curves side by side.
#'
#' @references Kotliar et al., eLife, 2019
#'
#' @export
#'
#' @examples
#' # stability against reconstruction error across k
#' sc <- demo_single_cells()
#' res <- nmf_k_sweep_sc(
#'   sc,
#'   k_range = 2:4,
#'   n_runs = 3L,
#'   nmf_consensus_params = params_nmf_consensus(density_threshold = 2),
#'   .verbose = FALSE
#' )
#' plot(res)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
plot.NmfKSweepResult <- function(x, ...) {
  checkmate::assertClass(x, "NmfKSweepResult")

  plot_dt <- data.table::rbindlist(list(
    data.table::data.table(
      k = x$k,
      value = x$stability,
      metric = "Stability (mean silhouette)"
    ),
    data.table::data.table(
      k = x$k,
      value = x$median_error,
      metric = "Relative reconstruction error"
    )
  ))
  plot_dt <- plot_dt[which(!is.na(plot_dt$value)), ]

  ggplot2::ggplot(
    data = plot_dt,
    mapping = ggplot2::aes(x = k, y = value)
  ) +
    ggplot2::geom_line(colour = "grey40") +
    ggplot2::geom_point(size = 2) +
    ggplot2::facet_wrap(~metric, scales = "free_y") +
    ggplot2::scale_x_continuous(breaks = unique(plot_dt$k)) +
    ggplot2::labs(
      title = "Consensus NMF k sweep",
      subtitle = "High stability with error still falling is the sweet spot",
      x = "Number of components (k)",
      y = NULL
    ) +
    ggplot2::theme_minimal()
}

## trajectory results ----------------------------------------------------------

### palantir -------------------------------------------------------------------

#' Helper function to generate the Palantir results
#'
#' @description
#' Takes the raw Rust output of [bixverse::rs_palantir()] and maps every cell
#' index back onto the cell names the kNN graph was built over.
#'
#' @param rs_res List. The raw return of [bixverse::rs_palantir()].
#' @param used_cells Character vector. The cells the kNN graph was generated
#' over, in kNN row order.
#' @param modality String. The modality the kNN graph came from.
#' @param terminal_labels Optional named character vector. The terminal states
#' as the caller supplied them, i.e. lineage label to cell name. When given,
#' the labels become the column names of `branch_probs` and the names of
#' `terminal_states`. Detected terminal states have no labels to carry, so this
#' is `NULL` for those runs.
#'
#' @returns Generates the `PalantirRes` class.
#'
#' @export
#'
#' @keywords internal
new_palantir_res <- function(
  rs_res,
  used_cells,
  modality,
  terminal_labels = NULL
) {
  # checks
  checkmate::assertList(rs_res)
  checkmate::assertNames(
    names(rs_res),
    must.include = c(
      "pseudotime",
      "entropy",
      "branch_probs",
      "terminal_states",
      "waypoints",
      "start_cell",
      "multiscale"
    )
  )
  checkmate::qassert(used_cells, "S+")
  checkmate::qassert(modality, "S1")
  checkmate::qassert(terminal_labels, c("S+", "0"))

  # Rust hands back 0-indexed positions into used_cells
  terminal_states <- used_cells[rs_res$terminal_states + 1L]
  waypoints <- used_cells[rs_res$waypoints + 1L]
  start_cell <- used_cells[rs_res$start_cell + 1L]

  # the terminal states come back sorted, so the caller's labels are carried
  # over by cell name rather than by position
  if (!is.null(names(terminal_labels))) {
    labels <- names(terminal_labels)[match(terminal_states, terminal_labels)]
    names(terminal_states) <- ifelse(
      is.na(labels),
      terminal_states,
      labels
    )
  }

  pseudotime <- data.table::data.table(
    cell_id = used_cells,
    pseudotime = rs_res$pseudotime,
    entropy = rs_res$entropy
  )

  branch_probs <- rs_res$branch_probs
  dimnames(branch_probs) <- list(
    used_cells,
    names(terminal_states) %||% terminal_states
  )

  multiscale <- rs_res$multiscale
  dimnames(multiscale) <- list(
    used_cells,
    sprintf("MS_%i", seq_len(ncol(multiscale)))
  )

  palantir_res <- list(
    pseudotime = pseudotime,
    branch_probs = branch_probs,
    terminal_states = terminal_states,
    waypoints = waypoints,
    start_cell = start_cell,
    multiscale = multiscale,
    run_info = list(
      iterations = rs_res$iterations,
      converged = rs_res$converged,
      eigen_converged = rs_res$eigen_converged,
      eigen_residual = rs_res$eigen_residual,
      repair_edges = rs_res$repair_edges,
      stranded_waypoints = rs_res$stranded_waypoints,
      n_waypoints = length(waypoints),
      modality = modality
    )
  )

  class(palantir_res) <- "PalantirRes"

  return(palantir_res)
}

#### primitives ----------------------------------------------------------------

#' @export
print.PalantirRes <- function(x, ...) {
  info <- x[["run_info"]]
  cat(
    sprintf(
      "PalantirRes: %i cells, %i terminal %s (%s modality)\n",
      nrow(x$pseudotime),
      length(x$terminal_states),
      if (length(x$terminal_states) == 1L) "state" else "states",
      info$modality
    ),
    sprintf(
      "  Start cell: %s | waypoints: %i\n",
      x$start_cell,
      info$n_waypoints
    ),
    sprintf(
      "  Converged: %s (%i iterations)\n",
      info$converged,
      info$iterations
    ),
    sprintf(
      "  Repair edges: %i, stranded waypoints: %i\n",
      info$repair_edges,
      info$stranded_waypoints
    ),
    sep = ""
  )

  if (info$repair_edges > 0) {
    cat("  Note: the kNN graph was disconnected. Consider a larger knn.\n")
  }

  if (!isTRUE(info$eigen_converged)) {
    cat(sprintf(
      paste(
        "  Note: the diffusion eigensolve did not converge (residual %.2e).",
        "\n         The embedding is under-resolved, raise lanczos_max_restarts.\n"
      ),
      info$eigen_residual
    ))
  }

  invisible(x)
}

### paga -----------------------------------------------------------------------

#' Helper function to generate the PAGA results
#'
#' @description
#' Takes the raw Rust output of [bixverse::rs_paga()] and transforms the two
#' abstracted graphs into sparse matrices with the cluster levels as dimnames.
#'
#' @param rs_res List. The raw return of [bixverse::rs_paga()].
#' @param cluster_levels Character vector. The cluster levels, in the order the
#' 0-indexed partition labels referred to.
#' @param cluster_col String. The obs column the clustering came from.
#' @param modality String. The modality the kNN graph came from.
#'
#' @returns Generates the `PagaRes` class.
#'
#' @export
#'
#' @keywords internal
new_paga_res <- function(rs_res, cluster_levels, cluster_col, modality) {
  # checks
  checkmate::assertList(rs_res)
  checkmate::assertNames(
    names(rs_res),
    must.include = c("connectivities", "connectivities_tree", "sizes")
  )
  checkmate::qassert(cluster_levels, "S+")
  checkmate::qassert(cluster_col, "S1")
  checkmate::qassert(modality, "S1")

  connectivities <- sparse_list_to_mat(rs_res$connectivities)
  connectivities_tree <- sparse_list_to_mat(rs_res$connectivities_tree)

  dimnames(connectivities) <- dimnames(connectivities_tree) <- list(
    cluster_levels,
    cluster_levels
  )

  paga_res <- list(
    connectivities = connectivities,
    connectivities_tree = connectivities_tree,
    sizes = data.table::data.table(
      cluster = cluster_levels,
      n_cells = rs_res$sizes
    ),
    params = list(
      cluster_col = cluster_col,
      modality = modality
    )
  )

  class(paga_res) <- "PagaRes"

  return(paga_res)
}

#### primitives ----------------------------------------------------------------

#' @export
print.PagaRes <- function(x, ...) {
  # both graphs are stored symmetrically, hence the halving
  cat(
    sprintf(
      "PagaRes: %i clusters, %i cells (%s modality)\n",
      nrow(x$sizes),
      sum(x$sizes$n_cells),
      x$params$modality
    ),
    sprintf("  Clustering: %s\n", x$params$cluster_col),
    sprintf("  Abstracted edges: %.0f\n", length(x$connectivities@x) / 2),
    sprintf(
      "  Spanning forest edges: %.0f\n",
      length(x$connectivities_tree@x) / 2
    ),
    sep = ""
  )
  invisible(x)
}

### magic ----------------------------------------------------------------------

#' Helper function to generate the MAGIC imputed layer
#'
#' @description
#' Wraps the dense matrix [bixverse::rs_magic_impute()] returns. This is the
#' payload [bixverse::run_magic_sc()] writes into the cache, not a free
#' standing result, so it is read back with [bixverse::get_magic()].
#'
#' @param imputed Numeric matrix of cells x genes with the imputed counts.
#' Needs both dimnames set.
#' @param magic_params List. The parameters the run used, see
#' [bixverse::params_sc_magic()].
#' @param modality String. The modality of the kNN graph that did the
#' smoothing. The values themselves are always RNA.
#'
#' @returns Generates the `ScMagic` class.
#'
#' @export
#'
#' @keywords internal
new_sc_magic <- function(imputed, magic_params, modality) {
  # checks
  checkmate::assertMatrix(
    imputed,
    mode = "numeric",
    row.names = "unique",
    col.names = "unique"
  )
  assertScMagicParams(magic_params)
  checkmate::qassert(modality, "S1")

  sc_magic <- list(
    data = imputed,
    features = colnames(imputed),
    params = magic_params,
    modality = modality
  )

  class(sc_magic) <- "ScMagic"

  return(sc_magic)
}

#### primitives ----------------------------------------------------------------

#' @export
print.ScMagic <- function(x, ...) {
  features <- x[["features"]]
  shown <- if (length(features) > 8L) {
    paste0(paste(features[1:8], collapse = ", "), ", ...")
  } else {
    paste(features, collapse = ", ")
  }

  cat(
    sprintf(
      "ScMagic: %i cells x %i genes (%s graph)\n",
      nrow(x$data),
      length(features),
      x$modality
    ),
    sprintf(
      "  Steps: %i | layer: %s | clip: %s\n",
      x$params$n_steps,
      x$params$layer,
      format(x$params$clip_threshold)
    ),
    sprintf("  Genes: %s\n", shown),
    sep = ""
  )

  if (identical(x$params$n_steps, 0L)) {
    cat("  Note: n_steps = 0, these are the un-imputed values.\n")
  }

  invisible(x)
}

### gene trends ----------------------------------------------------------------

#' Helper function to generate the gene trend results
#'
#' @description
#' Takes the raw Rust output of [bixverse::rs_gene_trends()] and melts the
#' per-branch grid matrices into one long table, mapping the 0-indexed branch
#' cells back onto cell names.
#'
#' @param rs_res List. The raw return of [bixverse::rs_gene_trends()].
#' @param features Character vector. The genes that were fitted, in column
#' order of the expression matrix.
#' @param used_cells Character vector. The cells the fit ran over, in row order
#' of the expression matrix.
#' @param branches Character vector. Branch names, in column order of the fate
#' probability matrix.
#' @param params List. The parameters the run used.
#'
#' @returns Generates the `GeneTrendsRes` class.
#'
#' @export
#'
#' @keywords internal
new_gene_trends_res <- function(
  rs_res,
  features,
  used_cells,
  branches,
  params
) {
  # checks
  checkmate::assertList(rs_res)
  checkmate::assertNames(
    names(rs_res),
    must.include = c(
      "trends",
      "grids",
      "branch_cells",
      "n_cells",
      "jitter_used"
    )
  )
  checkmate::qassert(features, "S+")
  checkmate::qassert(used_cells, "S+")
  checkmate::qassert(branches, "S+")
  checkmate::assertList(params)

  # each trend matrix is grid points x genes, and `as.vector` unrolls it column
  # major, i.e. the whole grid of gene 1, then gene 2, and so on
  trends <- data.table::rbindlist(purrr::imap(rs_res$trends, \(mat, i) {
    data.table::data.table(
      branch = factor(branches[i], levels = branches),
      pseudotime = rep(rs_res$grids[[i]], times = length(features)),
      gene = factor(rep(features, each = nrow(mat)), levels = features),
      expression = as.vector(mat)
    )
  }))

  # Rust hands back 0-indexed positions into used_cells
  branch_cells <- purrr::map(rs_res$branch_cells, \(idx) used_cells[idx + 1L])
  names(branch_cells) <- branches

  n_cells <- as.integer(rs_res$n_cells)
  names(n_cells) <- branches
  jitter_used <- rs_res$jitter_used
  names(jitter_used) <- branches

  gene_trends_res <- list(
    trends = trends,
    branch_cells = branch_cells,
    branches = branches,
    params = params,
    run_info = list(
      n_cells = n_cells,
      jitter_used = jitter_used,
      resolution = nrow(rs_res$trends[[1]])
    )
  )

  class(gene_trends_res) <- "GeneTrendsRes"

  return(gene_trends_res)
}

#### primitives ----------------------------------------------------------------

#' @export
print.GeneTrendsRes <- function(x, ...) {
  info <- x[["run_info"]]

  cat(
    sprintf(
      "GeneTrendsRes: %i %s, %i genes, %i grid points\n",
      length(x$branches),
      if (length(x$branches) == 1L) "branch" else "branches",
      nlevels(x$trends$gene),
      info$resolution
    ),
    sprintf(
      "  Cells per branch: %s\n",
      paste(
        sprintf("%s (%i)", x$branches, info$n_cells),
        collapse = ", "
      )
    ),
    sprintf(
      "  Source: %s\n",
      if (isTRUE(x$params$use_magic)) {
        "MAGIC imputed counts"
      } else {
        "normalised counts"
      }
    ),
    sprintf(
      "  Length scale: %s | sigma: %s\n",
      format(x$params$gene_trend_params$length_scale),
      format(x$params$gene_trend_params$sigma)
    ),
    sep = ""
  )

  if (any(info$jitter_used > x$params$gene_trend_params$jitter)) {
    cat(
      "  Note: the Cholesky needed extra jitter on at least one branch.\n"
    )
  }

  invisible(x)
}

## tree results ---------------------------------------------------------------

### bonsai ---------------------------------------------------------------------

#' Build the node table of a Bonsai tree
#'
#' @description
#' Turns the 0-indexed parent array Rust hands back into a 1-indexed node table,
#' root parent `NA`. Leaves come first and carry the cell names.
#'
#' @param rs_res List. Needs `parent`, `branch`, `x` and `y`.
#' @param cell_names Character vector. One name per leaf, in leaf order.
#' @param leaf_sizes Integer. Cells behind each leaf, same order.
#'
#' @returns data.table with `node`, `parent`, `branch`, `is_leaf`, `cell_id`,
#' `n_cells`, `x` and `y`.
#'
#' @keywords internal
.bonsai_nodes <- function(rs_res, cell_names, leaf_sizes) {
  checkmate::assertList(rs_res)
  checkmate::assertNames(
    names(rs_res),
    must.include = c("parent", "branch", "x", "y")
  )
  checkmate::qassert(cell_names, "S+")
  checkmate::qassert(leaf_sizes, "I+")
  checkmate::assertTRUE(length(leaf_sizes) == length(cell_names))

  n_nodes <- length(rs_res$parent)
  n_leaves <- length(cell_names)
  parent <- rs_res$parent + 1L
  parent[parent == 0L] <- NA_integer_

  data.table::data.table(
    node = seq_len(n_nodes),
    parent = parent,
    branch = rs_res$branch,
    is_leaf = seq_len(n_nodes) <= n_leaves,
    cell_id = c(cell_names, rep(NA_character_, n_nodes - n_leaves)),
    n_cells = c(leaf_sizes, rep(NA_integer_, n_nodes - n_leaves)),
    x = rs_res$x,
    y = rs_res$y
  )
}

#' Helper function to generate the Bonsai results
#'
#' @description
#' Takes the raw Rust output of [bixverse::rs_sc_bonsai()] and maps the leaves
#' back onto the cell names and the genes back onto their identifiers.
#'
#' @param rs_res List. The raw return of [bixverse::rs_sc_bonsai()] or
#' [bixverse::rs_mc_bonsai()].
#' @param cell_idx Integer. The cells or metacells the tree was built over
#' (0-indexed!), in leaf order.
#' @param cell_names Character vector. The names of those cells or metacells.
#' @param genes_in Integer. The genes that went in (0-indexed!).
#' @param gene_ids Character vector. Identifiers of `genes_in`, same order.
#' @param bonsai_params List. The parameters of the run, see
#' [bixverse::params_sc_bonsai()].
#' @param leaf_sizes Optional integer. Cells behind each leaf. `NULL` means one
#' each, i.e. single cells.
#'
#' @returns Generates the `BonsaiTree` class.
#'
#' @export
#'
#' @keywords internal
new_bonsai_tree <- function(
  rs_res,
  cell_idx,
  cell_names,
  genes_in,
  gene_ids,
  bonsai_params,
  leaf_sizes = NULL
) {
  leaf_sizes <- leaf_sizes %||% rep(1L, length(cell_idx))

  # checks
  checkmate::assertList(rs_res)
  checkmate::assertNames(
    names(rs_res),
    must.include = c(
      "parent",
      "branch",
      "x",
      "y",
      "n_leaves",
      "loglik",
      "steps",
      "timings",
      "genes_used"
    )
  )
  checkmate::qassert(cell_idx, "I+")
  checkmate::qassert(cell_names, "S+")
  checkmate::qassert(genes_in, "I+")
  checkmate::qassert(gene_ids, "S+")
  checkmate::assertTRUE(length(genes_in) == length(gene_ids))
  assertScBonsaiParams(bonsai_params)
  checkmate::assertTRUE(rs_res$n_leaves == length(cell_idx))

  # Rust hands back the 0-indexed genes themselves, not positions in genes_in
  genes_used <- gene_ids[match(rs_res$genes_used, genes_in)]

  bonsai_tree <- list(
    nodes = .bonsai_nodes(rs_res, cell_names, leaf_sizes),
    loglik = rs_res$loglik,
    steps = data.table::data.table(
      step = rs_res$steps$step,
      loglik = rs_res$steps$loglik,
      seconds = rs_res$steps$seconds
    ),
    timings = data.table::data.table(
      stage = rs_res$timings$stage,
      seconds = rs_res$timings$seconds
    ),
    genes_used = genes_used,
    genes_dropped = setdiff(gene_ids, genes_used),
    cell_idx = cell_idx,
    layout = bonsai_params$layout,
    hyperbolic = bonsai_params$hyperbolic,
    params = bonsai_params
  )

  class(bonsai_tree) <- "BonsaiTree"

  return(bonsai_tree)
}

#### primitives ----------------------------------------------------------------

#' @export
print.BonsaiTree <- function(x, ...) {
  n_leaves <- sum(x$nodes$is_leaf)
  n_cells <- sum(x$nodes$n_cells, na.rm = TRUE)
  cat(
    sprintf(
      "BonsaiTree: %i leaves%s, %i inferred ancestors\n",
      n_leaves,
      if (n_cells > n_leaves) sprintf(" (%i cells)", n_cells) else "",
      nrow(x$nodes) - n_leaves
    ),
    sprintf(
      "  Genes: %i used, %i dropped\n",
      length(x$genes_used),
      length(x$genes_dropped)
    ),
    sprintf("  Loglikelihood: %.1f\n", x$loglik),
    sprintf(
      "  Layout: %s%s\n",
      x$layout,
      if (isTRUE(x$hyperbolic)) " (hyperbolic)" else ""
    ),
    sprintf(
      "  Seconds: %s\n",
      paste(
        sprintf("%s %.1f", x$timings$stage, x$timings$seconds),
        collapse = " | "
      )
    ),
    sep = ""
  )
  invisible(x)
}

#' Recompute the layout of a Bonsai tree
#'
#' @description
#' Lays the finished tree out again without searching. The tree is renumbered
#' on the Rust side, so the inferred ancestors can come back with different
#' node numbers; the leaves, and so the cells, keep theirs.
#'
#' @param x A `BonsaiTree` object.
#' @param layout String. One of `c("equal_angle", "equal_daylight",
#' "dendrogram")`.
#' @param hyperbolic Boolean. Project the layout onto the hyperbolic disk.
#'
#' @returns The `BonsaiTree` with the new coordinates.
#'
#' @export
#'
#' @examples
#' # the same tree as a dendrogram
#' sc <- demo_single_cells(
#'   prepped = FALSE,
#'   syn_data_params = params_sc_synthetic_data(n_cells = 200L, n_genes = 50L)
#' )
#' tree <- bonsai_sc(sc, .verbose = FALSE)
#' tree <- relayout_bonsai(tree, layout = "dendrogram")
#' plot(tree)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
relayout_bonsai <- function(
  x,
  layout = c("equal_angle", "equal_daylight", "dendrogram"),
  hyperbolic = FALSE
) {
  layout <- match.arg(layout)

  # checks
  checkmate::assertClass(x, "BonsaiTree")
  checkmate::assertChoice(
    layout,
    c("equal_angle", "equal_daylight", "dendrogram")
  )
  checkmate::qassert(hyperbolic, "B1")

  nodes <- x$nodes
  parent <- nodes$parent - 1L
  parent[is.na(parent)] <- -1L

  rs_res <- rs_bonsai_layout(
    parent = parent,
    branch = nodes$branch,
    n_leaves = sum(nodes$is_leaf),
    layout = layout,
    hyperbolic = hyperbolic
  )

  x$nodes <- .bonsai_nodes(
    rs_res,
    nodes$cell_id[nodes$is_leaf],
    nodes$n_cells[nodes$is_leaf]
  )
  x$layout <- layout
  x$hyperbolic <- hyperbolic

  return(x)
}

#' Plot a Bonsai tree
#'
#' @description
#' Draws every branch of the tree and a point per leaf, a cell or a metacell.
#' Radial layouts are drawn with straight branches at a fixed aspect ratio, the
#' dendrogram with right angles.
#'
#' @param x A `BonsaiTree` object.
#' @param colour_by Optional vector with one value per cell, in the cell order
#' of the tree (`x$nodes$cell_id[x$nodes$is_leaf]`). Numeric values get a
#' continuous scale, anything else a discrete one.
#' @param layout Optional string. One of `c("equal_angle", "equal_daylight",
#' "dendrogram")`. If it differs from the stored layout, the tree is laid out
#' again first, see [bixverse::relayout_bonsai()].
#' @param hyperbolic Optional boolean. As `layout`, for the hyperbolic
#' projection.
#' @param point_size Numeric. Size of the leaf points; the smallest size if
#' `size_by_cells = TRUE`.
#' @param size_by_cells Boolean. Scale each leaf point by the number of cells
#' behind it, which only differs between leaves for metacells.
#' @param edge_colour String. Colour of the branches.
#' @param ... Additional arguments (unused; required by the S3 generic).
#'
#' @returns A `ggplot2` object.
#'
#' @export
#'
#' @keywords internal
#'
#' @examples
#' # the tree coloured by cell type
#' sc <- demo_single_cells(
#'   prepped = FALSE,
#'   syn_data_params = params_sc_synthetic_data(n_cells = 200L, n_genes = 50L)
#' )
#' tree <- bonsai_sc(sc, .verbose = FALSE)
#' plot(tree, colour_by = get_sc_obs(sc, filtered = TRUE)$cell_grp)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
plot.BonsaiTree <- function(
  x,
  colour_by = NULL,
  layout = NULL,
  hyperbolic = NULL,
  point_size = 0.5,
  size_by_cells = FALSE,
  edge_colour = "grey60",
  ...
) {
  # checks
  checkmate::assertClass(x, "BonsaiTree")
  if (!is.null(colour_by)) {
    checkmate::assertAtomicVector(colour_by, len = sum(x$nodes$is_leaf))
  }
  checkmate::qassert(layout, c("S1", "0"))
  checkmate::qassert(hyperbolic, c("B1", "0"))
  checkmate::qassert(point_size, "N1(0,)")
  checkmate::qassert(size_by_cells, "B1")
  checkmate::qassert(edge_colour, "S1")

  layout <- layout %||% x$layout
  hyperbolic <- hyperbolic %||% x$hyperbolic
  if (layout != x$layout || hyperbolic != x$hyperbolic) {
    x <- relayout_bonsai(x, layout = layout, hyperbolic = hyperbolic)
  }

  nodes <- x$nodes
  edges <- nodes[!is.na(parent)]
  edges[, `:=`(x_parent = nodes$x[parent], y_parent = nodes$y[parent])]

  # dendrogram leaves run along y and depth along x, so a branch is a
  # horizontal run to the parent's depth, then a vertical one to the parent
  segments <- if (layout == "dendrogram") {
    data.table::rbindlist(list(
      edges[, .(x = x, y = y, xend = x_parent, yend = y)],
      edges[, .(x = x_parent, y = y, xend = x_parent, yend = y_parent)]
    ))
  } else {
    edges[, .(x = x, y = y, xend = x_parent, yend = y_parent)]
  }

  leaves <- nodes[(is_leaf)]
  if (!is.null(colour_by)) {
    leaves[, colour := colour_by]
  }

  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = segments,
      mapping = ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
      colour = edge_colour,
      linewidth = 0.2
    ) +
    ggplot2::theme_void()

  # built in one aes() call: adding to a mapping afterwards is not stable
  # across ggplot2 versions
  aes_args <- list(x = quote(x), y = quote(y))
  if (!is.null(colour_by)) {
    aes_args$colour <- quote(colour)
  }
  if (size_by_cells) {
    aes_args$size <- quote(n_cells)
  }
  point_args <- list(
    data = leaves,
    mapping = do.call(ggplot2::aes, aes_args)
  )
  if (!size_by_cells) {
    point_args$size <- point_size
  }
  p <- p + do.call(ggplot2::geom_point, point_args)
  if (size_by_cells) {
    p <- p + ggplot2::scale_size(range = c(point_size, point_size * 5))
  }
  if (!is.null(colour_by)) {
    p <- p + ggplot2::labs(colour = NULL)
  }

  if (layout != "dendrogram") {
    p <- p + ggplot2::coord_equal()
  }

  p
}

#' Store the leaf coordinates of a Bonsai tree as an embedding
#'
#' @description
#' Writes the 2D position of every leaf, cell or metacell, into the object's
#' embeddings, so the usual embedding plots can use it. The tree has to have
#' been built over the object's current cells (or all of its metacells), in the
#' same order.
#'
#' @param object `SingleCells` or `MetaCells` class.
#' @param tree A `BonsaiTree`, from [bixverse::bonsai_sc()] on this object.
#' @param name String. Name of the embedding.
#'
#' @returns The object with the embedding added.
#'
#' @export
#'
#' @examples
#' # Bonsai leaf coordinates next to the other embeddings
#' sc <- demo_single_cells(
#'   prepped = FALSE,
#'   syn_data_params = params_sc_synthetic_data(n_cells = 200L, n_genes = 50L)
#' )
#' tree <- bonsai_sc(sc, .verbose = FALSE)
#' sc <- set_bonsai_embedding(sc, tree)
#' get_available_embeddings(sc)
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
set_bonsai_embedding <- function(object, tree, name = "bonsai") {
  # checks
  checkmate::assertTRUE(
    S7::S7_inherits(object, SingleCells) || S7::S7_inherits(object, MetaCells)
  )
  checkmate::assertClass(tree, "BonsaiTree")
  checkmate::qassert(name, "S1")

  expected <- if (S7::S7_inherits(object, MetaCells)) {
    seq_len(S7::prop(object, "dims")[1]) - 1L
  } else {
    get_cells_to_keep(object)
  }
  if (!identical(tree$cell_idx, expected)) {
    stop(paste(
      "The tree was not built over the current cells of this object.",
      "Rerun bonsai_sc() after changing the cells to keep."
    ))
  }

  leaves <- tree$nodes[(is_leaf)]
  embd <- cbind(leaves$x, leaves$y)
  dimnames(embd) <- list(leaves$cell_id, c("bonsai_1", "bonsai_2"))

  set_embedding(x = object, embd = embd, name = name)
}

## specific markers ------------------------------------------------------------

#' Melt the one-vs-many marker results
#'
#' @description
#' Takes the raw Rust output of [bixverse::rs_calculate_dge_one_vs_many()] and
#' splits it into the per-rival statistics and the per-gene summaries across
#' those rivals. Both come back with 0-indexed group indices and are flattened
#' reference-major, so the kept gene names are recycled per block.
#'
#' @param rs_res List. The raw return of
#' [bixverse::rs_calculate_dge_one_vs_many()]. Must have at least one gene that
#' passed the proportion filter.
#' @param gene_names Character vector. All gene names in the original gene
#' order, subset with `rs_res$genes_to_keep`.
#' @param grp_names Character vector. Names of all groups, in the order they
#' were handed to Rust.
#'
#' @returns A list with elements `summary` and `per_comparison`, both
#' data.tables.
#'
#' @keywords internal
.melt_one_vs_many_res <- function(rs_res, gene_names, grp_names) {
  # checks
  checkmate::assertList(rs_res)
  checkmate::assertNames(
    names(rs_res),
    must.include = c(
      "reference",
      "rival",
      "summary_reference",
      "worst_rival",
      "genes_to_keep"
    )
  )
  checkmate::qassert(gene_names, "S+")
  checkmate::qassert(grp_names, "S+")

  genes_kept <- gene_names[rs_res$genes_to_keep]
  no_genes <- length(genes_kept)
  no_rivals <- length(grp_names) - 1L
  no_refs <- length(rs_res$summary_reference) %/% no_genes

  summary_dt <- data.table::data.table(
    ref_grp = grp_names[rs_res$summary_reference + 1L],
    gene_id = rep(genes_kept, times = no_refs),
    prop_ref = rs_res$prop_ref,
    mean_ref = rs_res$mean_ref,
    median_auroc = rs_res$median_auroc,
    min_auroc = rs_res$min_auroc,
    mean_auroc = rs_res$mean_auroc,
    max_auroc = rs_res$max_auroc,
    worst_rival = grp_names[rs_res$worst_rival + 1L],
    min_rank = rs_res$min_rank,
    simes_p = rs_res$simes_p,
    simes_fdr = rs_res$simes_fdr,
    max_p = rs_res$max_p,
    max_p_fdr = rs_res$max_p_fdr
  )

  # one column per reference, repeated per rival
  per_rival <- \(x) {
    x <- matrix(x, nrow = no_genes)
    as.vector(x[, rep(seq_len(no_refs), each = no_rivals), drop = FALSE])
  }

  per_comparison_dt <- data.table::data.table(
    ref_grp = grp_names[rs_res$reference + 1L],
    rival_grp = grp_names[rs_res$rival + 1L],
    gene_id = rep(genes_kept, times = no_refs * no_rivals),
    auroc = rs_res$auroc,
    lfc = rs_res$lfc,
    prop_ref = per_rival(rs_res$prop_ref),
    prop_rival = rs_res$prop_other,
    mean_ref = per_rival(rs_res$mean_ref),
    mean_rival = rs_res$mean_other,
    z_scores = rs_res$z_scores,
    p_values = rs_res$p_values,
    fdr = rs_res$fdr
  )

  list(summary = summary_dt, per_comparison = per_comparison_dt)
}

#' Constructor for the one-vs-many specific marker results
#'
#' @description
#' Holds the results of [bixverse::find_specific_markers_sc()]: the statistics
#' of each reference group against each of its rivals separately, plus the
#' per-gene summaries across those rivals. The summaries are the interesting
#' part, as a gene only marks the reference if it holds up against every rival.
#'
#' @param summary data.table. The per-gene summaries across all rivals.
#' @param per_comparison data.table. The per-rival statistics.
#' @param params List. The parameters the run used.
#'
#' @returns Generates the `ScSpecificMarkers` class.
#'
#' @export
#'
#' @keywords internal
new_sc_specific_markers <- function(summary, per_comparison, params) {
  # checks
  checkmate::assertDataTable(summary)
  checkmate::assertDataTable(per_comparison)
  checkmate::assertNames(
    names(summary),
    must.include = c("ref_grp", "gene_id", "median_auroc", "min_auroc")
  )
  checkmate::assertNames(
    names(per_comparison),
    must.include = c("ref_grp", "rival_grp", "gene_id", "auroc")
  )
  checkmate::assertList(params)

  sc_specific_markers <- list(
    summary = summary,
    per_comparison = per_comparison,
    params = params
  )

  class(sc_specific_markers) <- "ScSpecificMarkers"

  return(sc_specific_markers)
}

### getters --------------------------------------------------------------------

#' Get the per-gene marker summaries across all rivals
#'
#' @description
#' Returns the summaries a marker is judged on: the AUROC of the reference
#' against its rivals reduced to one row per gene and reference group. Rank on
#' `median_auroc` for a marker that survives a single closely related rival, or
#' on `min_auroc` when it has to beat every rival unambiguously.
#'
#' @param x `ScSpecificMarkers` object.
#'
#' @returns A copy of the summary data.table.
#'
#' @export
#'
#' @examples
#' # per gene summaries across every rival group
#' sc <- demo_single_cells()
#' res <- find_specific_markers_sc(
#'   sc,
#'   column_of_interest = "cell_grp",
#'   .verbose = FALSE
#' )
#' head(get_marker_summary(res))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
get_marker_summary <- function(x) {
  UseMethod("get_marker_summary")
}

#' @rdname get_marker_summary
#'
#' @export
get_marker_summary.ScSpecificMarkers <- function(x) {
  checkmate::assertClass(x, "ScSpecificMarkers")

  data.table::copy(x$summary)
}

#' Get the per-rival marker statistics
#'
#' @description
#' Returns the statistics that the summaries of
#' [bixverse::get_marker_summary()] are built from, i.e., one row per gene,
#' reference group and rival. Useful to find out which rival a gene fails
#' against.
#'
#' @param x `ScSpecificMarkers` object.
#'
#' @returns A copy of the per comparison data.table.
#'
#' @export
#'
#' @examples
#' # the per rival statistics the summaries are built from
#' sc <- demo_single_cells()
#' res <- find_specific_markers_sc(
#'   sc,
#'   column_of_interest = "cell_grp",
#'   .verbose = FALSE
#' )
#' head(get_marker_comparisons(res))
#'
#' unlink(sc@dir_data, recursive = TRUE, force = TRUE)
get_marker_comparisons <- function(x) {
  UseMethod("get_marker_comparisons")
}

#' @rdname get_marker_comparisons
#'
#' @export
get_marker_comparisons.ScSpecificMarkers <- function(x) {
  checkmate::assertClass(x, "ScSpecificMarkers")

  data.table::copy(x$per_comparison)
}

### primitives -----------------------------------------------------------------

#' @export
print.ScSpecificMarkers <- function(x, ...) {
  refs <- unique(x$summary$ref_grp)

  cat(
    sprintf(
      "ScSpecificMarkers: %i reference %s, %i genes tested\n",
      length(refs),
      if (length(refs) == 1L) "group" else "groups",
      data.table::uniqueN(x$summary$gene_id)
    ),
    sprintf("  Column:      %s\n", x$params$column_of_interest),
    sprintf("  References:  %s\n", paste(refs, collapse = ", ")),
    sprintf(
      "  Alternative: %s | min. proportion: %s\n",
      x$params$alternative,
      format(x$params$min_prop)
    ),
    sep = ""
  )

  invisible(x)
}

## dialogue results ------------------------------------------------------------

### DialogueResult -------------------------------------------------------------

#' Flatten the DIALOGUE signature lists into a table
#'
#' @param signatures Nested list `[cell_type][programme]` of `up` / `down`
#' 0-indexed gene positions, as Rust returns them.
#' @param cell_types Character. Cell type names, in index order.
#' @param gene_names Character. All gene identifiers, in index order.
#' @param list_name String. Which list this is, `"permissive"` or `"strict"`.
#'
#' @returns A data.table with `cell_type`, `programme`, `gene_id`, `direction`
#' and `list`.
#'
#' @keywords internal
.dialogue_signature_dt <- function(
  signatures,
  cell_types,
  gene_names,
  list_name
) {
  checkmate::assertList(signatures)
  checkmate::qassert(cell_types, "S+")
  checkmate::qassert(gene_names, "S+")
  checkmate::qassert(list_name, "S1")

  rows <- purrr::imap(signatures, \(per_type, type_idx) {
    purrr::imap(per_type, \(sig, prog_idx) {
      data.table::data.table(
        cell_type = cell_types[type_idx],
        programme = as.integer(prog_idx),
        gene_id = gene_names[c(sig$up, sig$down) + 1L],
        direction = rep(
          c("up", "down"),
          times = c(length(sig$up), length(sig$down))
        ),
        list = list_name
      )
    })
  })

  data.table::rbindlist(purrr::list_flatten(rows))
}

#' Name the feature columns a cell type kept
#'
#' @param feature Numeric matrix. That cell type's features.
#' @param kept Integer. 0-indexed columns that survived the ANOVA filter.
#'
#' @returns Character vector of column names.
#'
#' @keywords internal
.dialogue_feature_names <- function(feature, kept) {
  labels <- colnames(feature)
  if (is.null(labels)) {
    labels <- sprintf("feature_%i", seq_len(ncol(feature)))
  }
  labels[kept + 1L]
}

#' Constructor for the DialogueResult class
#'
#' @description
#' Wraps what [rs_dialogue_sc()] and [rs_mc_dialogue()] return, mapping every
#' index back into cell, gene, cell type and sample names.
#'
#' @param dialogue_res List. The raw Rust output.
#' @param prepped List. Output of [.prep_dialogue_inputs()].
#' @param gene_names Character. All gene identifiers, in index order.
#' @param source_class String. Class the result came off.
#' @param params List. Parameters the run used.
#'
#' @returns A `DialogueResult` object, a list with the following items
#' \itemize{
#'   \item programmes - data.table. One row per programme and cell type pair,
#'   with the empirical p-value and the canonical correlation.
#'   \item mcp_cell_types - List per programme of the cell types it spans.
#'   \item scores - Named list per cell type. Final programme scores, cells x
#'   programmes.
#'   \item cca_scores - The same for stage one's canonical scores.
#'   \item refit_fidelity - Matrix, cell types x programmes. Correlation
#'   between the two. A low value means the gene-level refit drifted away from
#'   the programme the decomposition found.
#'   \item ws - Named list per cell type of the sparse canonical weights.
#'   \item kept_features - Named list per cell type of the feature columns that
#'   survived the ANOVA filter.
#'   \item verdicts - data.table. What the meta-analysis concluded per gene.
#'   \item signatures - data.table. The permissive and strict gene lists.
#'   \item shared_samples - Character. Samples present in every cell type.
#'   \item cell_types - Character. The analysed cell types, in order.
#'   \item source_class - String.
#'   \item params - List.
#' }
#'
#' @keywords internal
#'
#' @export
new_dialogue_result <- function(
  dialogue_res,
  prepped,
  gene_names,
  source_class,
  params
) {
  # checks
  checkmate::assertList(dialogue_res)
  checkmate::assertNames(
    names(dialogue_res),
    must.include = c(
      "shared_samples",
      "kept_features",
      "mcp_cell_types",
      "ws",
      "scores",
      "cca_scores",
      "emp_p",
      "pair_cor",
      "refit_fidelity",
      "verdicts",
      "permissive",
      "strict"
    )
  )
  checkmate::assertList(prepped, names = "named")
  checkmate::qassert(gene_names, "S+")
  checkmate::qassert(source_class, "S1")
  checkmate::assertList(params)

  cell_types <- prepped$cell_types
  k <- nrow(dialogue_res$emp_p)
  mcp_names <- sprintf("mcp_%02d", seq_len(k))

  # the Rust side orders the pair columns as `combn(.., 2)` does, so this
  # reproduces them rather than guessing
  pairs <- utils::combn(cell_types, 2L)

  programmes <- data.table::data.table(
    programme = rep(seq_len(k), times = ncol(pairs)),
    cell_type_a = rep(pairs[1L, ], each = k),
    cell_type_b = rep(pairs[2L, ], each = k),
    emp_p = as.numeric(dialogue_res$emp_p),
    pair_cor = as.numeric(dialogue_res$pair_cor)
  )

  name_scores <- function(mats) {
    out <- purrr::imap(mats, \(m, i) {
      rownames(m) <- prepped$cell_ids[[i]]
      colnames(m) <- mcp_names
      m
    })
    names(out) <- cell_types
    out
  }

  kept_features <- purrr::imap(dialogue_res$kept_features, \(kept, i) {
    .dialogue_feature_names(prepped$features[[i]], kept)
  })
  names(kept_features) <- cell_types

  ws <- purrr::imap(dialogue_res$ws, \(m, i) {
    rownames(m) <- kept_features[[i]]
    colnames(m) <- mcp_names
    m
  })
  names(ws) <- cell_types

  refit_fidelity <- dialogue_res$refit_fidelity
  rownames(refit_fidelity) <- cell_types
  colnames(refit_fidelity) <- mcp_names

  verdicts <- data.table::data.table(
    cell_type = cell_types[dialogue_res$verdicts$cell_type + 1L],
    programme = dialogue_res$verdicts$programme + 1L,
    gene_id = gene_names[dialogue_res$verdicts$gene + 1L],
    up = dialogue_res$verdicts$up,
    n_supporting = dialogue_res$verdicts$n_supporting,
    support_fraction = dialogue_res$verdicts$support_fraction,
    p_up = dialogue_res$verdicts$p_up,
    p_down = dialogue_res$verdicts$p_down,
    coefficient = dialogue_res$verdicts$coefficient
  )

  signatures <- data.table::rbindlist(list(
    .dialogue_signature_dt(
      dialogue_res$permissive,
      cell_types,
      gene_names,
      "permissive"
    ),
    .dialogue_signature_dt(
      dialogue_res$strict,
      cell_types,
      gene_names,
      "strict"
    )
  ))

  res <- list(
    programmes = programmes,
    mcp_cell_types = purrr::map(
      dialogue_res$mcp_cell_types,
      \(idx) cell_types[idx + 1L]
    ),
    scores = name_scores(dialogue_res$scores),
    cca_scores = name_scores(dialogue_res$cca_scores),
    refit_fidelity = refit_fidelity,
    ws = ws,
    kept_features = kept_features,
    verdicts = verdicts,
    signatures = signatures,
    shared_samples = prepped$sample_levels[dialogue_res$shared_samples + 1L],
    cell_types = cell_types,
    source_class = source_class,
    params = params
  )

  class(res) <- "DialogueResult"
  res
}

#### getters -------------------------------------------------------------------

#' @rdname get_params
#'
#' @export
get_params.DialogueResult <- function(object, ...) {
  checkmate::assertClass(object, "DialogueResult")

  object$params
}

#' @method get_params DialogueResult
#'
#' @export
S7::method(get_params, S7::new_S3_class("DialogueResult")) <-
  function(object, to_json = FALSE, pretty_json = FALSE) {
    get_params.DialogueResult(object = object)
  }

#' @rdname get_results
#'
#' @export
get_results.DialogueResult <- function(object, ...) {
  checkmate::assertClass(object, "DialogueResult")

  object$programmes
}

#' @method get_results DialogueResult
#'
#' @export
S7::method(get_results, S7::new_S3_class("DialogueResult")) <-
  function(object) {
    get_results.DialogueResult(object = object)
  }

#### primitives ----------------------------------------------------------------

#' @export
#'
#' @keywords internal
print.DialogueResult <- function(x, ...) {
  k <- ncol(x$refit_fidelity)
  # the least significant pair is the one that decides whether a programme is
  # really multicellular, so report the max rather than the min
  worst <- vapply(
    seq_len(k),
    \(i) max(x$programmes$emp_p[x$programmes$programme == i]),
    numeric(1)
  )

  cat("DialogueResult (multicellular programmes)\n")
  cat(sprintf("  Source class:     %s\n", x$source_class))
  cat(sprintf(
    "  Cell types:       %i (%s)\n",
    length(x$cell_types),
    paste(x$cell_types, collapse = ", ")
  ))
  cat(sprintf("  Shared samples:   %i\n", length(x$shared_samples)))
  cat(sprintf("  Programmes:       %i\n", k))
  for (i in seq_len(k)) {
    cat(sprintf(
      "    mcp_%02d - worst pair p: %.4g | spans %i cell type(s)\n",
      i,
      worst[i],
      length(x$mcp_cell_types[[i]])
    ))
  }
  cat(sprintf("  Genes with a verdict: %i\n", nrow(x$verdicts)))
  cat(sprintf(
    "  Signature genes:  %i permissive | %i strict\n",
    sum(x$signatures$list == "permissive"),
    sum(x$signatures$list == "strict")
  ))

  invisible(x)
}

## NEBULA ----------------------------------------------------------------------

#' Generate a new NEBULA result
#'
#' @description
#' Wraps the NEBULA fits together. The per-gene test sits in `results`, the
#' full fixed-effect table in `coefficients` and `se`, so the variance
#' decomposition is available without re-running anything.
#'
#' @param results data.table. One row per gene that survived NEBULA's own
#' expression filter.
#' @param coefficients Numeric matrix of genes x coefficients. The fixed
#' effects on the design scale.
#' @param se Numeric matrix of genes x coefficients. The matching standard
#' errors.
#' @param params Named list. The parameters that were used to generate these
#' results.
#'
#' @returns A `ScNebula` class holding the provided data.
#'
#' @references He, et al., Commun Biol, 2021
#'
#' @keywords internal
new_sc_nebula_res <- function(results, coefficients, se, params) {
  # checks
  checkmate::assertDataTable(results)
  checkmate::assertNames(
    names(results),
    must.include = c("gene_id", "log_fc", "z", "p_value", "fdr")
  )
  checkmate::assertMatrix(coefficients, mode = "numeric")
  checkmate::assertMatrix(se, mode = "numeric")
  checkmate::assertList(params, names = "named")

  sc_nebula <- list(
    results = results,
    coefficients = coefficients,
    se = se,
    params = params
  )

  class(sc_nebula) <- "ScNebula"

  return(sc_nebula)
}

### print ----------------------------------------------------------------------

#' @export
print.ScNebula <- function(x, ...) {
  # convergence at or below -20 is nebula's own "this likely failed" marker
  failed <- sum(x$results$convergence <= -20L)
  collapsed <- sum(x$results$sigma_at_bound)

  cat(
    sprintf(
      "ScNebula: %i genes fitted, %i coefficients\n",
      nrow(x$results),
      ncol(x$coefficients)
    ),
    sprintf(
      "  Method:   %s | subject column: %s\n",
      x$params$nebula_params$nebula_method,
      x$params$subject_col
    ),
    sprintf("  Tested:   %s\n", x$params$tested),
    sprintf(
      "  Subjects: %i | cells: %i\n",
      x$params$n_subjects,
      x$params$n_cells
    ),
    sprintf(
      "  Warnings: %i did not converge, %i collapsed to a plain NB\n",
      failed,
      collapsed
    ),
    sep = ""
  )

  invisible(x)
}

### getters --------------------------------------------------------------------

#' @method get_params ScNebula
#'
#' @export
S7::method(get_params, S7::new_S3_class("ScNebula")) <-
  function(object, to_json = FALSE, pretty_json = FALSE) {
    get_params.ScNebula(
      object = object,
      to_json = to_json,
      pretty_json = pretty_json
    )
  }

#' @rdname get_params
#'
#' @export
get_params.ScNebula <- function(
  object,
  to_json = FALSE,
  pretty_json = FALSE
) {
  # checks
  checkmate::assertClass(object, "ScNebula")
  checkmate::qassert(to_json, "B1")
  checkmate::qassert(pretty_json, "B1")

  to_ret <- object[["params"]]
  if (to_json) {
    to_ret <- jsonlite::toJSON(to_ret)
  }
  if (to_json && pretty_json) {
    to_ret <- jsonlite::prettify(to_ret)
  }

  return(to_ret)
}
