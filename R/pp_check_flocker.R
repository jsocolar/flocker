#' Posterior predictive checks for flocker models
#'
#' Compare a discrepancy measured on observed data with the same discrepancy
#' measured on each posterior predictive replicate.
#' @param fit A fit returned by [flock()] or [nmix()].
#' @param check What posterior predictive check to perform. Either a built-in
#'   check configuration or a user-supplied discrepancy function. Passing
#'   `"help"` outputs a list of built-in checks. The default is
#'   [detection_history()]. A user-supplied discrepancy function must have
#'   argument `obs` and can optionally declare one or more of `unit_covs`,
#'   `event_covs`, and `level2_covs` in the format supplied to
#'   [make_flocker_data()] or [make_nmix_data()]. The function must return a
#'   numeric scalar or vector with the same length and, if named, the same
#'   names for the observed data and every posterior predictive replicate.
#'
#'   For visit-level fits, `obs` is a unit-by-visit matrix or a
#'   site-by-visit-by-season/species array in the original layout, with NA
#'   at unsampled visits. For
#'   older rep-constant single-season fits without retained ordered histories,
#'   a custom check receives a one-column matrix of detection totals.
#'   To use visit histories with those fits, reformat the original survey
#'   and supply it as `new_data`. Covariates are reconstructed
#'   from the comparison data or from those retained by the fit. Unit
#'   covariates are a data frame or, for dynamic fits, a list of data frames
#'   by season. Event covariates are a named list of matrices or arrays
#'   in the observation layout (site-by-visit matrices in augmented fits).
#'   For two-level single-season models, `level2_covs` is a data frame with one
#'   row per group, the grouping column, and the available group covariates.
#'   The grouping column is also in `unit_covs` for matching units to groups.
#'   Group covariates remain available in `unit_covs` repeated by unit.
#'   For other models, the optional argument receives NULL.
#'   When using `new_data`, write the discrepancy for the covariate layout
#'   used to format those data. A covariate can be supplied at a different
#'   level than it was at fitting time. The PPC uses that declared level
#'   even if an event covariate is constant within units.
#' @param ndraws Number of posterior draws to sample without replacement.
#'   NULL uses all draws. Ignored if `draw_ids` is supplied.
#' @param draw_ids Posterior draw indices, in the desired order.
#' @param new_data Optional flocker data formatted with observed outcomes.
#'   The replicates use this survey layout. NULL uses the fitted survey.
#'   For a rep-varying single-season fit, supply event covariates when
#'   formatting these data, even if their values are constant within units.
#' @param history_condition Passed to [predict_flocker()] or [predict_nmix()].
#'   The default draws fresh latent states or abundances. Full history
#'   conditioning uses the observed histories to reconstruct latent states or
#'   abundances before simulating new observations. Level-two-only conditioning
#'   is available for the fitted survey of a two-level or augmented fit.
#' @param discrepancy_args Named list of additional inputs for a
#'   user-supplied discrepancy. The inputs are held fixed across replicates.
#'   A supplied `level2_covs` overrides the automatically reconstructed table.
#'   Configure built-in checks with their helper functions.
#' @return A `flocker_pp_check` object with the observed discrepancy
#'   (`observed`), a draw-by-statistic matrix (`replicated`), the `draw_ids`,
#'   the check and conditioning mode, and any check-specific `details`.
#'   Use [plot()] for a graphical comparison. With `check = "help"`, prints
#'   the list of built-in checks and returns NULL invisibly.
#' @md
#' @export
#' @examples
#' pp_check_flocker(check = "help")
#'
#' \dontrun{
#' result <- pp_check_flocker(fit, check = detection_history(max_visits = 4),
#'                            ndraws = 100)
#' plot(result)
#'
#' # For a fit that retains visits, count detections at a chosen subset of sites.
#' detections <- function(obs, sites) {
#'   c(detections = sum(obs[sites, ], na.rm = TRUE))
#' }
#' pp_check_flocker(fit, check = detections,
#'                  discrepancy_args = list(sites = c(1, 3, 4)), ndraws = 100)
#' }
pp_check_flocker <- function(fit, check = detection_history(), ndraws = NULL,
                             draw_ids = NULL, new_data = NULL,
                             history_condition = FALSE, discrepancy_args = list()) {
  if (identical(check, "help")) {
    cat("Built-in posterior predictive checks:\n  detection_history()\n")
    return(invisible(NULL))
  }
  nmix_fit <- is_nmix_fit(fit)
  if (!nmix_fit && !is_flocker_fit(fit)) {
    stop("fit must be a fitted model returned by flock() or nmix().", call. = FALSE)
  }
  validate_new_data_type(new_data)
  validate_postprocessing_data(fit, new_data)
  require_observed_data(new_data, "Posterior predictive checking")
  if (length(discrepancy_args) || !is.list(discrepancy_args)) {
    arg_names <- names(discrepancy_args)
    if (!is.list(discrepancy_args) || is.null(arg_names) || anyNA(arg_names) ||
        any(!nzchar(arg_names)) || anyDuplicated(arg_names) ||
        any(arg_names %in% c("obs", "unit_covs", "event_covs"))) {
      stop("discrepancy_args must be a named list with unique names other than ",
           "obs, unit_covs, and event_covs.", call. = FALSE)
    }
  }

  object <- if (is.null(new_data)) fit else new_data
  data <- ppc_observed_data(object)
  setup <- if (inherits(check, "flocker_detection_history")) {
    if (length(discrepancy_args)) {
      stop("Configure the ordered history check with detection_history().", call. = FALSE)
    }
    if (data$totals_only) {
      stop("detection_history() requires ordered visits. Reformat the original ",
           "survey and supply it as new_data.", call. = FALSE)
    }
    setup_detection_history(check, data$obs, get_flocker_metadata(object)$type)
  } else if (is.function(check)) {
    if (!"obs" %in% names(formals(check))) {
      stop("A discrepancy function must declare an obs argument.", call. = FALSE)
    }
    list(statistic = check, name = "custom")
  } else {
    stop("check must be a check configured with detection_history(), ",
         "a discrepancy function, or 'help'.", call. = FALSE)
  }

  draw_ids_given <- !is.null(draw_ids)
  draw_ids <- validate_flocker_draw_ids(fit, draw_ids)
  if (!draw_ids_given && !is.null(ndraws)) {
    if (!is_one_pos_int(ndraws) || ndraws > length(draw_ids)) {
      stop("ndraws must be a positive integer no greater than the available draws.",
           call. = FALSE)
    }
    draw_ids <- sort(sample(draw_ids, ndraws))
  }

  covariate_names <- intersect(c("unit_covs", "event_covs", "level2_covs"),
                               names(formals(setup$statistic)))
  covariates <- data[setdiff(covariate_names, names(discrepancy_args))]
  evaluate <- function(obs) {
    value <- do.call(setup$statistic, c(list(obs = obs), covariates, discrepancy_args))
    if (!is.numeric(value) || !is.null(dim(value)) || !length(value) ||
        any(is.infinite(value))) {
      stop("The discrepancy must return a nonempty numeric scalar or vector ",
           "with finite or missing values.", call. = FALSE)
    }
    if (anyNA(names(value)) || any(!nzchar(names(value))) || anyDuplicated(names(value))) {
      stop("Discrepancy names must be nonempty and unique.", call. = FALSE)
    }
    value
  }

  observed <- evaluate(data$obs)
  predict <- if (nmix_fit) predict_nmix else predict_flocker
  replicated_obs <- predict(fit, draw_ids = draw_ids,
                            history_condition = history_condition, new_data = new_data)
  if (data$totals_only) {
    replicated_obs <- array(colSums(aperm(replicated_obs, c(2, 1, 3)), na.rm = TRUE),
                            dim = c(nrow(data$obs), 1L, length(draw_ids)))
  }
  if (!identical(dim(replicated_obs), c(dim(data$obs), length(draw_ids)))) {
    stop("Replicated observations do not match the observed layout.", call. = FALSE)
  }
  # Arrays store each simulated survey contiguously in draw order.
  size <- length(data$obs)
  mask <- as.vector(is.na(data$obs))
  replicated <- lapply(seq_along(draw_ids), function(i) {
    values <- replicated_obs[(i - 1) * size + seq_len(size)]
    if (!identical(is.na(values), mask)) {
      stop("Replicated observations do not match the observed visit mask.", call. = FALSE)
    }
    evaluate(array(values, dim(data$obs), dimnames(data$obs)))
  })

  if (identical(setup$name, "detection_history")) {
    comparisons <- align_detection_histories(c(list(observed), replicated), setup$details)
    observed <- comparisons[1L, ]
    replicated <- comparisons[-1L, , drop = FALSE]
  } else {
    matches_observed <- vapply(replicated, function(x) {
      length(x) == length(observed) && identical(names(x), names(observed))
    }, logical(1))
    if (!all(matches_observed)) {
      stop("The discrepancy must return the same length and names for observed ",
           "and replicated data.", call. = FALSE)
    }
    replicated <- do.call(rbind, replicated)
    if (is.null(names(observed))) {
      names(observed) <- if (length(observed) == 1L) "statistic" else
        paste0("statistic_", seq_along(observed))
      colnames(replicated) <- names(observed)
    }
  }
  rownames(replicated) <- paste0("draw_", draw_ids)
  structure(list(observed = observed, replicated = replicated, draw_ids = draw_ids,
                 check = setup$name, history_condition = history_condition,
                 details = setup$details), class = "flocker_pp_check")
}

ppc_observed_data <- function(object) {
  metadata <- get_flocker_metadata(object)
  data <- object$data
  type <- metadata$type
  positions <- get_positions(object)
  unit_positions <- get_positions(object, unit_level = TRUE)
  unit_names <- metadata$original_dimnames[[1L]]

  totals_only <- type == "single_C" && is.null(metadata$original_obs)
  if (totals_only) {
    obs <- matrix(data$ff_n_suc, ncol = 1L, dimnames = list(unit_names, "detections"))
  } else if (type == "single_C") {
    obs <- metadata$original_obs
  } else {
    dimnames(positions) <- metadata$original_dimnames
    obs <- array(data$ff_y[positions], dim(positions), dimnames(positions))
  }
  level2_columns <- intersect(metadata$level2_covs, names(data))
  unit_columns <- union(intersect(metadata$unit_covs, names(data)), level2_columns)
  event_columns <- intersect(metadata$event_covs, names(data))

  if (type == "augmented") {
    # Covariates are shared across species. Pick a packed row for each site
    # or visit from any species surveyed there.
    first_record <- function(x) {
      i <- rowSums(!is.na(x)) > 0L
      j <- max.col(!is.na(x), ties.method = "first")
      result <- x[cbind(seq_len(nrow(x)), j)]
      result[!i] <- NA_integer_
      result
    }
    unit_positions <- first_record(unit_positions)
    positions <- array(first_record(matrix(positions, prod(dim(obs)[1:2]))),
                       dim(obs)[1:2], dimnames(obs)[1:2])
  }
  unit_frame <- function(indices) {
    out <- data[indices, unit_columns, drop = FALSE]
    rownames(out) <- if (!anyNA(unit_names) && !anyDuplicated(unit_names)) unit_names
    out
  }
  unit_covs <- if (type == "multi") {
    stats::setNames(lapply(seq_len(ncol(unit_positions)), function(i) {
      unit_frame(unit_positions[, i])
    }), dimnames(unit_positions)[[2L]])
  } else unit_frame(unit_positions)
  level2_covs <- NULL
  if (type == "twolevel_single") {
    group <- metadata$level2_group
    groups <- metadata$level2_group_names
    level2_covs <- data[metadata$group_start, level2_columns, drop = FALSE]
    level2_covs[[group]] <- factor(groups, levels = groups)
    level2_covs <- level2_covs[c(group, level2_columns)]
    rownames(level2_covs) <- groups
    unit_covs[[group]] <- level2_covs[[group]][metadata$unit_group]
  }
  event_covs <- lapply(data[event_columns], function(x) {
    values <- x[positions]
    dim(values) <- dim(positions)
    dimnames(values) <- dimnames(positions)
    values
  })
  list(obs = obs, unit_covs = unit_covs, event_covs = event_covs, level2_covs = level2_covs,
       totals_only = totals_only)
}

#' Plot a flocker posterior predictive check
#'
#' @param x A result from [pp_check_flocker()].
#' @param prob Probability covered by the central posterior predictive
#'   interval. The plot also shows the observed values and predictive medians.
#' @param ... Unused.
#' @return A ggplot object.
#' @md
#' @export
plot.flocker_pp_check <- function(x, prob = 0.9, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Install ggplot2 to plot a flocker posterior predictive check.", call. = FALSE)
  }
  if (!is.numeric(prob) || length(prob) != 1L || !is.finite(prob) ||
      prob <= 0 || prob >= 1) {
    stop("prob must be a number between zero and one.", call. = FALSE)
  }
  probs <- c((1 - prob) / 2, 0.5, (1 + prob) / 2)
  intervals <- apply(x$replicated, 2L, stats::quantile, probs = probs,
                     names = FALSE, na.rm = TRUE)
  labels <- names(x$observed)
  history_check <- identical(x$check, "detection_history")
  if (history_check) labels <- sub("^[^:]+:", "", labels)
  plotted <- data.frame(label = factor(labels, levels = rev(unique(labels))),
                        observed = unname(x$observed), lower = intervals[1L, ],
                        median = intervals[2L, ], upper = intervals[3L, ])
  if (history_check) {
    visits <- as.integer(sub(":.*$", "", names(x$observed)))
    cohorts <- x$details$cohorts
    panels <- paste0(cohorts$visits, " visits (", cohorts$units, " units)")
    plotted$cohort <- factor(panels[match(visits, cohorts$visits)], levels = panels)
  }

  out <- ggplot2::ggplot(plotted, ggplot2::aes(y = .data$label)) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$lower, xend = .data$upper,
                                      yend = .data$label), colour = "#47788D") +
    ggplot2::geom_point(ggplot2::aes(x = .data$median), colour = "#47788D", shape = 21) +
    ggplot2::geom_point(ggplot2::aes(x = .data$observed)) +
    ggplot2::labs(x = if (history_check) "Number of units" else "Discrepancy",
                  y = if (history_check) "Detection history" else NULL,
                  caption = paste0("Black points: observed. Blue: predictive median and ",
                                   format(100 * prob), "% interval.")) +
    ggplot2::theme_minimal()
  if (history_check) {
    out <- out + ggplot2::facet_grid(rows = ggplot2::vars(.data$cohort),
                                     scales = "free_y", space = "free_y")
  }
  out
}

utils::globalVariables(".data")

#' Configure an ordered detection-history check
#'
#' Count distinct binary detection histories, keeping histories such as 1100
#' and 1001 separate. Use the result as the `check` in [pp_check_flocker()].
#' @param max_visits,min_visits Largest and smallest number of visits to
#'   consider. Both must be integers of at least two.
#' @param min_cohort Minimum number of units required to form a cohort.
#'   NULL uses the larger of 10 units and five percent of units with at least
#'   `min_visits` visits, rounded up.
#' @details Starting at `max_visits`, a cohort is formed whenever enough
#'   unassigned units have at least that many sampled visits. Each unit in a
#'   cohort contributes its first visits up to the cohort length. Units that
#'   have not been assigned are considered for the next shorter length, down
#'   to `min_visits`. The same units and visits are used in every replicate.
#'   For dynamic models the closure unit is a series-season. In augmented
#'   models, the check pools site-species histories of recorded species.
#'   For cohorts of up to four visits, all possible histories are included.
#'   For longer cohorts, histories absent from both the observed survey and
#'   every replicate are omitted.
#'
#'   The check requires ordered histories from an occupancy fit or from
#'   `new_data`, including for rep-constant single-season models.
#' @return A check specification for [pp_check_flocker()].
#' @md
#' @export
detection_history <- function(max_visits = 4, min_visits = 2, min_cohort = NULL) {
  if (!is_one_pos_int(min_visits, m = 1) || !is_one_pos_int(max_visits, m = 1) ||
      max_visits < min_visits) {
    stop("max_visits and min_visits must be integers with max_visits >= min_visits >= 2.",
         call. = FALSE)
  }
  if (!is.null(min_cohort) && !is_one_pos_int(min_cohort)) {
    stop("min_cohort must be NULL or a positive integer.", call. = FALSE)
  }
  structure(list(max_visits = max_visits, min_visits = min_visits,
                 min_cohort = min_cohort), class = "flocker_detection_history")
}

setup_detection_history <- function(check, obs, type) {
  if (type == "nmix") {
    stop("detection_history() requires an occupancy fit.", call. = FALSE)
  }
  species <- if (type == "augmented") {
    which(!grepl("^pseudospecies[0-9]+$", dimnames(obs)[[3L]]))
  }
  histories <- history_matrix(obs, species)
  effort <- rowSums(!is.na(histories))
  eligible <- effort >= check$min_visits
  min_cohort <- if (is.null(check$min_cohort)) max(10, ceiling(sum(eligible) * .05)) else
    check$min_cohort
  # Only effort values can add units as the candidate length decreases.
  longest <- min(check$max_visits, ncol(histories))
  candidate_lengths <- sort(unique(pmin(effort[eligible], longest)), decreasing = TRUE)
  available <- eligible
  cohorts <- list()
  for (visits in candidate_lengths) {
    units <- which(available & effort >= visits)
    if (length(units) >= min_cohort) {
      cohorts[[as.character(visits)]] <- units
      available[units] <- FALSE
    }
  }
  if (!length(cohorts)) {
    effort_counts <- table(effort[effort > 0])
    effort_summary <- if (length(effort_counts)) {
      paste(paste0(names(effort_counts), " visits: ", as.integer(effort_counts)),
            collapse = ", ")
    } else "no surveyed units"
    stop("No detection-history cohort meets min_cohort = ", min_cohort,
         " for the requested range of visit lengths. Survey effort (units): ",
         effort_summary, ".", call. = FALSE)
  }

  counts <- function(obs) {
    histories <- history_matrix(obs, species)
    values <- Map(function(units, visits) {
      entries <- do.call(paste0, as.data.frame(histories[units, seq_len(visits), drop = FALSE]))
      out <- table(entries)
      stats::setNames(as.numeric(out), paste0(visits, ":", names(out)))
    }, cohorts, as.integer(names(cohorts)))
    do.call(c, unname(values))
  }

  visits <- as.integer(names(cohorts))
  details <- list(
    cohorts = data.frame(visits = visits, units = unname(lengths(cohorts)),
                         visits_trimmed = as.integer(mapply(function(units, visits) {
                           sum(effort[units] - visits)
                         }, cohorts, visits))),
    min_cohort = min_cohort,
    n_excluded = sum(effort > 0) - sum(lengths(cohorts)),
    n_unsurveyed = sum(effort == 0)
  )
  list(statistic = counts, name = "detection_history", details = details)
}

history_matrix <- function(obs, species) {
  if (!is.null(species)) obs <- obs[, , species, drop = FALSE]
  if (length(dim(obs)) == 2L) return(obs)
  matrix(aperm(obs, c(1, 3, 2)), ncol = dim(obs)[2L])
}

align_detection_histories <- function(counts, details) {
  # Show all possible histories at the default lengths. At larger lengths,
  # keep the union seen in observed or replicated data to avoid 2^k columns.
  short <- details$cohorts$visits[details$cohorts$visits <= 4L]
  possible <- lapply(short, function(k) {
    grid <- expand.grid(rep(list(c(0L, 1L)), k))
    paste0(k, ":", do.call(paste0, grid))
  })
  keys <- unique(c(unlist(possible, use.names = FALSE),
                   unlist(lapply(counts, names), use.names = FALSE)))
  visits <- as.integer(sub(":.*$", "", keys))
  history <- sub("^[^:]+:", "", keys)
  keys <- keys[order(-visits, nchar(gsub("0", "", history)), history)]
  out <- matrix(0, length(counts), length(keys), dimnames = list(NULL, keys))
  for (i in seq_along(counts)) out[i, names(counts[[i]])] <- counts[[i]]
  out
}
