#### Generic posterior predictive checks ####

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
#'   user-supplied discrepancy. NULL (the default) supplies no extra inputs.
#'   The inputs are held fixed across replicates.
#'   The names `obs`, `unit_covs`, `event_covs`, and `level2_covs` are
#'   reserved for inputs supplied by the check.
#' @param by Optional name of a unit covariate or vector of group labels in
#'   site order. A site must have the same group in every season when it was
#'   surveyed. For augmented models, `by = "species"` checks each recorded
#'   species separately. Grouping holds the visits and seasons of each site
#'   together. User-supplied discrepancies receive the observations and
#'   covariates for the current group; `discrepancy_args` is passed unchanged.
#'   Detection-history cohorts are formed within groups. Groups without an
#'   eligible cohort are recorded in `details$skipped_groups`.
#'   See [plot()] and [ppc_pvalues()] for grouped results.
#' @return A `flocker_pp_check` object with the observed discrepancy
#'   (`observed`), a draw-by-statistic matrix (`replicated`), the `draw_ids`,
#'   the check and conditioning mode, and any check-specific `details`.
#'   For grouped checks, `groups` maps each discrepancy column to a group
#'   and statistic.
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
#'
#' grouped <- pp_check_flocker(fit, check = detection_history(), by = "habitat")
#' plot(grouped)
#' plot(grouped, style = "p_values", statistic = "4:1100")
#' }
pp_check_flocker <- function(fit, check = detection_history(), ndraws = NULL,
                             draw_ids = NULL, new_data = NULL,
                             history_condition = FALSE, discrepancy_args = NULL,
                             by = NULL) {
  if (identical(check, "help")) {
    cat("Built-in posterior predictive checks:\n",
        "  detection_history()\n  spatial_join_counts()\n", sep = "")
    return(invisible(NULL))
  }
  nmix_fit <- is_nmix_fit(fit)
  if (!nmix_fit && !is_flocker_fit(fit)) {
    stop("fit must be a fitted model returned by flock() or nmix().", call. = FALSE)
  }
  validate_new_data_type(new_data)
  validate_postprocessing_data(fit, new_data)
  require_observed_data(new_data, "Posterior predictive checking")
  covariate_names <- c("unit_covs", "event_covs", "level2_covs")
  if (!is.null(discrepancy_args) &&
      (!is.list(discrepancy_args) || length(discrepancy_args))) {
    arg_names <- names(discrepancy_args)
    if (!is.list(discrepancy_args) || is.null(arg_names) || anyNA(arg_names) ||
        any(!nzchar(arg_names)) || anyDuplicated(arg_names) ||
        any(arg_names %in% c("obs", covariate_names))) {
      stop("discrepancy_args, if provided, must be a named list with unique names other than ",
           "obs, unit_covs, event_covs, and level2_covs.", call. = FALSE)
    }
  }

  object <- if (is.null(new_data)) fit else new_data
  data <- ppc_observed_data(object)
  checks <- prepare_ppc_groups(check, data, by)

  draw_ids_given <- !is.null(draw_ids)
  draw_ids <- validate_flocker_draw_ids(fit, draw_ids)
  if (!draw_ids_given && !is.null(ndraws)) {
    if (!is_one_pos_int(ndraws) || ndraws > length(draw_ids)) {
      stop("ndraws must be a positive integer no greater than the available draws.",
           call. = FALSE)
    }
    draw_ids <- sort(sample(draw_ids, ndraws))
  }

  evaluators <- lapply(checks$checks, function(item) {
    covariates <- item$data[intersect(covariate_names, names(formals(item$setup$statistic)))]
    function(obs) evaluate_ppc_statistic(item$setup$statistic, obs, covariates, discrepancy_args)
  })
  observed <- Map(function(item, evaluate) evaluate(item$data$obs), checks$checks, evaluators)
  predict <- if (nmix_fit) predict_nmix else predict_flocker
  replicated_obs <- predict(fit, draw_ids = draw_ids,
                            history_condition = history_condition, new_data = new_data)
  if (!identical(dim(replicated_obs), c(dim(data$obs), length(draw_ids)))) {
    stop("Replicated observations do not match the observed layout. ",
         "This should not happen; please report a bug.", call. = FALSE)
  }
  size <- length(data$obs)
  mask <- as.vector(is.na(data$obs))
  replicated <- lapply(seq_along(draw_ids), function(i) {
    # Arrays store each simulated survey contiguously in draw order.
    values <- replicated_obs[(i - 1) * size + seq_len(size)]
    if (!identical(is.na(values), mask)) {
      stop("Replicated observations do not match the observed visit mask. ",
           "This should not happen; please report a bug.", call. = FALSE)
    }
    obs <- array(values, dim(data$obs), dimnames(data$obs))
    Map(function(item, evaluate) {
      sample <- if (is.null(item$sites)) obs else subset_ppc_obs(obs, item$sites, item$species)
      evaluate(sample)
    }, checks$checks, evaluators)
  })
  parts <- Map(function(item, value, i) {
    item$setup$align(value, lapply(replicated, "[[", i))
  }, checks$checks, observed, seq_along(observed))

  setup <- checks$checks[[1L]]$setup
  if (!is.null(checks$groups) && !is.null(setup$align_groups)) {
    parts <- setup$align_groups(parts, lapply(checks$checks, function(item) item$setup$details))
  }
  if (is.null(checks$groups)) {
    comparison <- parts[[1L]]
    groups <- setup$groups
    details <- setup$details
    plots <- NULL
  } else {
    groups <- do.call(rbind, Map(function(part, group) {
      data.frame(group = group, statistic = names(part$observed))
    }, parts, names(parts)))
    groups$column <- make.unique(paste(groups$group, groups$statistic, sep = ": "))
    rownames(groups) <- NULL
    comparison <- list(observed = unlist(lapply(parts, "[[", "observed"), use.names = FALSE),
                       replicated = do.call(cbind, lapply(parts, "[[", "replicated")))
    names(comparison$observed) <- colnames(comparison$replicated) <- groups$column
    details <- list(by_group = lapply(checks$checks, function(item) item$setup$details),
                    skipped_groups = checks$skipped)
    plots <- lapply(checks$checks, function(item) item$setup$plot)
  }
  rownames(comparison$replicated) <- paste0("draw_", draw_ids)
  structure(list(observed = comparison$observed, replicated = comparison$replicated,
                 draw_ids = draw_ids, check = setup$name, history_condition = history_condition,
                 details = details, groups = groups),
            class = "flocker_pp_check", ppc_plot = setup$plot, ppc_group_plots = plots,
            ppc_visible = if (is.null(checks$groups)) setup$visible)
}

evaluate_ppc_statistic <- function(statistic, obs, covariates, discrepancy_args) {
  value <- do.call(statistic, c(list(obs = obs), covariates, discrepancy_args))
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

prepare_ppc_groups <- function(check, data, by) {
  if (is.null(by) || (inherits(check, "flocker_ppc_config") &&
                      "by" %in% names(formals(check)))) {
    return(list(checks = list(list(setup = prepare_ppc_check(check, data, by), data = data))))
  }

  species <- data$type == "augmented" && identical(by, "species")
  if (species) {
    names <- dimnames(data$obs)[[3L]]
    slices <- which(!grepl("^pseudospecies[0-9]+$", names))
    names(slices) <- names[slices]
    site_groups <- stats::setNames(rep(list(seq_len(nrow(data$obs))), length(slices)), names(slices))
  } else {
    site_groups <- ppc_group_sites(data, by)
    slices <- rep(list(NULL), length(site_groups))
  }
  skipped <- character()
  checks <- Map(function(sites, slice, group) {
    subset <- subset_ppc_data(data, sites, slice)
    setup <- tryCatch(prepare_ppc_check(check, subset), flocker_no_history_cohort = function(e) {
      skipped[group] <<- conditionMessage(e)
      NULL
    })
    if (is.null(setup)) return(NULL)
    list(setup = setup, data = subset, sites = sites, species = slice)
  }, site_groups, as.list(slices), names(site_groups))
  checks <- Filter(Negate(is.null), checks)
  if (!length(checks)) {
    stop("No groups are available for this posterior predictive check.",
         if (length(skipped)) paste0(" ", names(skipped)[1L], ": ", skipped[[1L]]),
         call. = FALSE)
  }
  list(checks = checks, groups = names(checks), skipped = skipped)
}

ppc_group_sites <- function(data, by, coordinate_group = NULL) {
  obs <- data$obs
  n_site <- nrow(obs)
  name <- is.character(by) && length(by) == 1L
  if ((!name && (!is.atomic(by) || !is.null(dim(by)) || length(by) != n_site)) ||
      (name && (is.na(by) || !nzchar(by)))) {
    stop("by must name a unit covariate or supply one group label per site.", call. = FALSE)
  }
  surveyed <- if (length(dim(obs)) == 2L) matrix(rowSums(!is.na(obs)) > 0L, ncol = 1L) else
    apply(!is.na(obs), c(1L, 3L), any)
  covariates <- if (data$type == "multi" && length(data$unit_covs)) data$unit_covs else
    rep(list(data$unit_covs), ncol(surveyed))
  if (!name) return(split(which(rowSums(surveyed) > 0L),
                          ppc_group_labels(by, rowSums(surveyed) > 0L), drop = TRUE))

  labels <- rep(NA_character_, n_site)
  for (s in seq_len(ncol(surveyed))) {
    active <- surveyed[, s]
    if (!any(active)) next
    covariate <- covariates[[s]][[by]]
    if (is.null(covariate) && is.null(coordinate_group)) {
      stop("'", by, "' is unavailable for grouping.", call. = FALSE)
    }
    if (!is.null(covariate) && !is.null(coordinate_group) &&
        !identical(as.character(covariate[active]), as.character(coordinate_group[active]))) {
      stop("The unit covariate and sf column '", by, "' disagree at surveyed units.",
           call. = FALSE)
    }
    current <- ppc_group_labels(if (is.null(covariate)) coordinate_group else covariate, active)
    previous <- labels[active]
    if (any(!is.na(previous) & previous != current)) {
      stop("A site cannot change by groups between surveyed seasons.", call. = FALSE)
    }
    labels[active] <- current
  }
  split(which(!is.na(labels)), labels[!is.na(labels)], drop = TRUE)
}

ppc_group_labels <- function(by, active) {
  labels <- by[active]
  if (anyNA(labels)) {
    stop("The grouping variable has missing values at surveyed units.", call. = FALSE)
  }
  if (any(!nzchar(as.character(labels)))) {
    stop("The grouping variable has empty values at surveyed units.", call. = FALSE)
  }
  as.character(labels)
}

subset_ppc_obs <- function(obs, sites, species = NULL) {
  if (length(dim(obs)) == 2L) return(obs[sites, , drop = FALSE])
  if (is.null(species)) species <- seq_len(dim(obs)[3L])
  obs[sites, , species, drop = FALSE]
}

subset_ppc_data <- function(data, sites, species) {
  data$obs <- subset_ppc_obs(data$obs, sites, species)
  data$unit_covs <- if (data$type == "multi") {
    lapply(data$unit_covs, function(x) x[sites, , drop = FALSE])
  } else data$unit_covs[sites, , drop = FALSE]
  data$event_covs <- lapply(data$event_covs, subset_ppc_obs, sites = sites, species = species)
  if (!is.null(data$level2_covs)) {
    represented <- data$unit_covs[[data$level2_group]]
    data$level2_covs <- data$level2_covs[rownames(data$level2_covs) %in% represented, , drop = FALSE]
  }
  data
}

# A configuration prepares a discrepancy from the observed survey once.
# Setup can supply its own alignment and plot functions.
prepare_ppc_check <- function(check, data, by = NULL) {
  if (inherits(check, "flocker_ppc_config")) {
    setup <- if (is.null(by)) check(data) else check(data, by = by)
  } else {
    if (!is.function(check)) {
      stop("check must be a built-in check configuration, ",
           "a discrepancy function, or 'help'.", call. = FALSE)
    }
    if (!"obs" %in% names(formals(check))) {
      stop("A discrepancy function must declare an obs argument.", call. = FALSE)
    }
    setup <- list(statistic = check, name = "custom")
  }
  if (is.null(setup$align)) setup$align <- align_ppc_discrepancies
  setup
}

align_ppc_discrepancies <- function(observed, replicated) {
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
  list(observed = observed, replicated = replicated)
}

ppc_observed_data <- function(object) {
  metadata <- get_flocker_metadata(object)
  data <- object$data
  type <- metadata$type
  positions <- get_positions(object)
  unit_positions <- get_positions(object, unit_level = TRUE)
  unit_names <- metadata$original_dimnames[[1L]]

  if (type == "single_C") {
    obs <- metadata$original_obs
    if (is.null(obs)) stop("Posterior predictive checks do not support rep-constant single-season fits from flocker versions prior to 2.0.", call. = FALSE)
  } else {
    dimnames(positions) <- metadata$original_dimnames
    obs <- array(data$ff_y[positions], dim(positions), dimnames(positions))
  }
  level2_columns <- intersect(metadata$level2_covs, names(data))
  unit_columns <- union(intersect(metadata$unit_covs, names(data)), level2_columns)
  event_columns <- intersect(metadata$event_covs, names(data))

  if (type == "augmented") {
    # Species share the same survey mask and covariates.
    unit_positions <- unit_positions[, 1L]
    positions <- array(positions[, , 1L], dim(obs)[1:2], dimnames(obs)[1:2])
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
  list(obs = obs, unit_covs = unit_covs, event_covs = event_covs,
       level2_covs = level2_covs, type = type, level2_group = metadata$level2_group)
}

#### Generic PPC plotting ####

#' Plot a flocker posterior predictive check
#'
#' @param x A result from [pp_check_flocker()].
#' @param prob Probability covered by the central posterior predictive
#'   interval when `style = "interval"`.
#' @param ... Unused.
#' @param style For ordered detection histories, `"distribution"` (the
#'   default) shows a panel for each history, with rows grouped by the number
#'   of detections. Panels have their own count scales. `"interval"` shows
#'   observed counts, predictive medians, intervals, and shallow
#'   distributions on a shared count scale. Bar heights in both views are
#'   scaled within each history. For custom discrepancies, `"interval"` is
#'   the default. `"distribution"` shows a histogram of replicate values and
#'   a line at the observed value, with one facet per statistic for vectors.
#'   For grouped checks these views show each group separately. Use
#'   `"p_values"` to show the distribution of Bayesian p-values by statistic.
#' @param statistic,tail,ties Passed to [ppc_pvalues()] for `style = "p_values"`.
#' @return A grid grob for grouped checks and the ordered-history distribution
#'   view, or a ggplot object for the other views.
#' @md
#' @export
plot.flocker_pp_check <- function(x, prob = 0.9, ..., style = NULL,
                                  statistic = NULL, tail = c("upper", "lower", "two.sided"),
                                  ties = c("mid", "include", "exclude")) {
  if (!is.null(style) && match.arg(style, c("interval", "distribution", "p_values")) == "p_values") {
    p <- ppc_pvalues(x, statistic, match.arg(tail), match.arg(ties))
    if (!nrow(p)) return(plot_ppc_no_comparisons())
    out <- ggplot2::ggplot(p, ggplot2::aes(x = .data$p_value)) +
      ggplot2::geom_histogram(binwidth = 0.1, boundary = 0, fill = "#79A9C0", na.rm = TRUE) +
      ggplot2::scale_x_continuous(limits = c(0, 1)) +
      ggplot2::labs(x = "Bayesian p-value", y = "Number of comparisons") +
      ggplot2::theme_minimal()
    if (length(unique(p$statistic)) > 1L) {
      out <- out + ggplot2::facet_wrap(ggplot2::vars(.data$statistic))
    }
    return(out)
  }
  visible <- ppc_visible_columns(x)
  if (!length(visible)) return(plot_ppc_no_comparisons())
  columns <- match(visible, names(x$observed))
  x$observed <- x$observed[columns]
  x$replicated <- x$replicated[, columns, drop = FALSE]
  if (!is.null(x$groups)) {
    x$groups <- x$groups[x$groups$column %in% visible, , drop = FALSE]
    return(plot_ppc_groups(x, prob, style))
  }
  plot_ppc_comparison(x, prob, style)
}

plot_ppc_comparison <- function(x, prob, style) {
  plot_check <- attr(x, "ppc_plot", exact = TRUE)
  if (!is.null(plot_check)) return(plot_check(x, prob, style))
  if (!is.null(style) && match.arg(style, c("interval", "distribution")) == "distribution") {
    return(plot_ppc_distributions(x))
  }
  plot_ppc_intervals(ppc_interval_data(x, prob), names(x$observed), prob)
}

#' Tabulate Bayesian p-values for posterior predictive checks
#'
#' Compare observed discrepancies to their posterior predictive replicates,
#' separately for each statistic and group.
#' @param x A result from [pp_check_flocker()].
#' @param statistic Optional character vector of statistic names to include.
#'   NULL includes all statistics.
#' @param tail Use the upper tail (the default), lower tail, or twice the
#'   smaller tail probability, capped at one (`"two.sided"`).
#' @param ties Count tied replicates as half (`"mid"`, the default), one
#'   (`"include"`), or zero (`"exclude"`) for the selected tail.
#' @return A data frame with a group, statistic, observed value, number of
#'   nonmissing draws, and p-value for each comparison. Missing observations
#'   or comparisons without any usable draws have missing p-values. Spatial
#'   join comparisons that do not meet the observed support criterion are
#'   omitted.
#' @md
#' @export
ppc_pvalues <- function(x, statistic = NULL, tail = c("upper", "lower", "two.sided"),
                        ties = c("mid", "include", "exclude")) {
  if (!inherits(x, "flocker_pp_check")) {
    stop("x must be a result from pp_check_flocker().", call. = FALSE)
  }
  tail <- match.arg(tail)
  ties <- match.arg(ties)
  comparison <- x$groups
  if (is.null(comparison)) {
    comparison <- data.frame(group = NA_character_, statistic = names(x$observed),
                             column = names(x$observed))
  }
  if (!is.null(statistic)) {
    if (!is.character(statistic) || !length(statistic) ||
        !all(statistic %in% comparison$statistic)) {
      stop("statistic must name one or more available discrepancies.", call. = FALSE)
    }
    comparison <- comparison[comparison$statistic %in% statistic, , drop = FALSE]
  }
  comparison <- comparison[comparison$column %in% ppc_visible_columns(x), , drop = FALSE]
  if (!nrow(comparison)) {
    return(data.frame(group = character(), statistic = character(), observed = numeric(),
                      n_draws = integer(), p_value = numeric()))
  }
  columns <- match(comparison$column, names(x$observed))
  observed <- unname(x$observed[columns])
  draws <- x$replicated[, columns, drop = FALSE]
  n_draws <- colSums(!is.na(draws))
  tie_weight <- switch(ties, mid = 0.5, include = 1, exclude = 0)
  departures <- sweep(draws, 2L, observed)
  tied <- tie_weight * colSums(departures == 0, na.rm = TRUE)
  upper <- (colSums(departures > 0, na.rm = TRUE) + tied) / n_draws
  lower <- (colSums(departures < 0, na.rm = TRUE) + tied) / n_draws
  value <- switch(tail, upper = upper, lower = lower, two.sided = pmin(1, 2 * pmin(upper, lower)))
  value[is.na(observed) | n_draws == 0] <- NA_real_
  data.frame(group = comparison$group, statistic = comparison$statistic, observed = observed,
             n_draws = unname(n_draws), p_value = unname(value))
}

plot_ppc_groups <- function(x, prob, style) {
  groups <- unique(x$groups$group)
  plots <- attr(x, "ppc_group_plots", exact = TRUE)
  columns <- min(2L, length(groups))
  rows <- ceiling(length(groups) / columns)
  children <- lapply(seq_along(groups), function(i) {
    group <- groups[i]
    info <- x$groups[x$groups$group == group, , drop = FALSE]
    part <- x
    part$observed <- stats::setNames(x$observed[info$column], info$statistic)
    part$replicated <- x$replicated[, info$column, drop = FALSE]
    colnames(part$replicated) <- info$statistic
    if (!is.null(plots)) {
      part$details <- x$details$by_group[[group]]
      attr(part, "ppc_plot") <- plots[[group]]
    }
    panel <- plot_ppc_comparison(part, prob, style)
    if (inherits(panel, "ggplot")) panel <- ggplot2::ggplotGrob(panel)
    grid::grobTree(
      grid::textGrob(group, gp = grid::gpar(fontface = "bold"),
                     vp = grid::viewport(layout.pos.row = 1L)),
      grid::grobTree(panel, vp = grid::viewport(layout.pos.row = 2L)),
      vp = grid::viewport(
        layout.pos.row = (i - 1L) %/% columns + 1L,
        layout.pos.col = (i - 1L) %% columns + 1L,
        layout = grid::grid.layout(2L, 1L, heights = grid::unit(c(1, 9), "null"))
      )
    )
  })
  grid::gTree(children = do.call(grid::gList, children),
              vp = grid::viewport(layout = grid::grid.layout(rows, columns)),
              cl = "flocker_ppc_distribution")
}

ppc_visible_columns <- function(x) {
  visible <- attr(x, "ppc_visible", exact = TRUE)
  if (is.null(visible)) names(x$observed) else visible
}

plot_ppc_no_comparisons <- function() {
  ggplot2::ggplot() +
    ggplot2::labs(title = "No comparisons meet the support criterion",
                  subtitle = "See the check's details for the observed site counts.") +
    ggplot2::theme_void()
}

ppc_interval_data <- function(x, prob) {
  if (!is.numeric(prob) || length(prob) != 1L || !is.finite(prob) ||
      prob <= 0 || prob >= 1) {
    stop("prob must be a number between zero and one.", call. = FALSE)
  }
  probs <- c((1 - prob) / 2, 0.5, (1 + prob) / 2)
  intervals <- apply(x$replicated, 2L, stats::quantile, probs = probs,
                     names = FALSE, na.rm = TRUE)
  data.frame(position = rev(seq_along(x$observed)),
             observed = unname(x$observed), lower = intervals[1L, ],
             median = intervals[2L, ], upper = intervals[3L, ])
}

plot_ppc_intervals <- function(data, labels, prob, x_label = "Discrepancy",
                               y_label = NULL, caption = NULL, underlay = NULL) {
  ggplot2::ggplot(data, ggplot2::aes(y = .data$position)) +
    underlay +
    ggplot2::geom_segment(ggplot2::aes(x = .data$lower, xend = .data$upper,
                                      yend = .data$position), colour = "#47788D") +
    ggplot2::geom_point(ggplot2::aes(x = .data$median), colour = "#47788D", shape = 21) +
    ggplot2::geom_point(ggplot2::aes(x = .data$observed)) +
    ggplot2::scale_y_continuous(breaks = data$position, labels = labels,
                               expand = ggplot2::expansion(add = 0.4)) +
    ggplot2::labs(x = x_label, y = y_label,
                  caption = paste0("Black points: observed. Blue: predictive median and ",
                                   format(100 * prob), "% interval.", caption)) +
    ggplot2::theme_minimal()
}

plot_ppc_distributions <- function(x) {
  labels <- names(x$observed)
  replicated <- data.frame(value = as.vector(x$replicated),
    statistic = factor(rep(labels, each = nrow(x$replicated)), levels = labels))
  observed <- data.frame(value = unname(x$observed),
                         statistic = factor(labels, levels = labels))
  out <- ggplot2::ggplot(replicated, ggplot2::aes(x = .data$value)) +
    ggplot2::geom_histogram(bins = 30, fill = "#79A9C0", na.rm = TRUE) +
    ggplot2::geom_vline(data = observed, ggplot2::aes(xintercept = .data$value),
                        na.rm = TRUE) +
    ggplot2::labs(x = "Discrepancy", y = "Number of replicates",
                  caption = "Black lines mark the observed values.") +
    ggplot2::theme_minimal()
  if (length(labels) > 1L) {
    out <- out + ggplot2::facet_wrap(ggplot2::vars(.data$statistic), scales = "free_x")
  }
  out
}

utils::globalVariables(".data")

#### Ordered detection histories ####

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
#'   The check requires ordered histories from the fit or from `new_data`.
#'   For N-mixture models, positive counts are treated as detections and
#'   zero counts as nondetections in both observed and replicated histories.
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
  structure(function(data) {
    setup_detection_history(data$obs, data$type, max_visits, min_visits, min_cohort)
  }, class = "flocker_ppc_config")
}

setup_detection_history <- function(obs, type, max_visits, min_visits, min_cohort) {
  species <- if (type == "augmented") {
    which(!grepl("^pseudospecies[0-9]+$", dimnames(obs)[[3L]]))
  }
  histories <- history_matrix(obs, species)
  effort <- rowSums(!is.na(histories))
  eligible <- effort >= min_visits
  if (is.null(min_cohort)) min_cohort <- max(10, ceiling(sum(eligible) * .05))
  # Only effort values can add units as the candidate length decreases.
  longest <- min(max_visits, ncol(histories))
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
    stop(errorCondition(
      paste0("No detection-history cohort meets min_cohort = ", min_cohort,
             " for the requested range of visit lengths. Survey effort (units): ",
             effort_summary, "."),
      class = "flocker_no_history_cohort"
    ))
  }

  counts <- function(obs) {
    histories <- 1L * (history_matrix(obs, species) > 0L)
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
  align <- function(observed, replicated) {
    align_detection_histories(observed, replicated, details)
  }
  list(statistic = counts, name = "detection_history", details = details,
       align = align, align_groups = align_grouped_histories, plot = plot_detection_history)
}

history_matrix <- function(obs, species) {
  if (!is.null(species)) obs <- obs[, , species, drop = FALSE]
  if (length(dim(obs)) == 2L) return(obs)
  matrix(aperm(obs, c(1, 3, 2)), ncol = dim(obs)[2L])
}

align_detection_histories <- function(observed, replicated, details) {
  counts <- c(list(observed), replicated)
  # Show all possible histories at the default lengths. At larger lengths,
  # keep the union seen in observed or replicated data to avoid 2^k columns.
  short <- details$cohorts$visits[details$cohorts$visits <= 4L]
  possible <- lapply(short, function(k) {
    grid <- expand.grid(rep(list(c(0L, 1L)), k))
    paste0(k, ":", do.call(paste0, grid))
  })
  keys <- unique(c(unlist(possible, use.names = FALSE),
                   unlist(lapply(counts, names), use.names = FALSE)))
  keys <- order_history_keys(keys)
  out <- matrix(0, length(counts), length(keys), dimnames = list(NULL, keys))
  for (i in seq_along(counts)) out[i, names(counts[[i]])] <- counts[[i]]
  list(observed = out[1L, ], replicated = out[-1L, , drop = FALSE])
}

order_history_keys <- function(keys) {
  visits <- as.integer(sub(":.*$", "", keys))
  history <- sub("^[^:]+:", "", keys)
  keys[order(-visits, nchar(gsub("0", "", history)), history)]
}

align_grouped_histories <- function(parts, details) {
  keys <- order_history_keys(unique(unlist(lapply(parts, function(part) names(part$observed)))))
  visits <- as.integer(sub(":.*$", "", keys))
  Map(function(part, detail) {
    eligible <- keys[visits %in% detail$cohorts$visits]
    current <- names(part$observed)
    observed <- stats::setNames(numeric(length(eligible)), eligible)
    replicated <- matrix(0, nrow(part$replicated), length(eligible), dimnames = list(NULL, eligible))
    observed[current] <- part$observed
    replicated[, current] <- part$replicated
    list(observed = observed, replicated = replicated)
  }, parts, details)
}

plot_detection_history <- function(x, prob, style) {
  style <- if (is.null(style)) "distribution" else match.arg(style, c("distribution", "interval"))
  if (style == "distribution") return(plot_history_distributions(x))

  data <- ppc_interval_data(x, prob)
  labels <- sub("^[^:]+:", "", names(x$observed))
  visits <- nchar(labels)
  cohorts <- x$details$cohorts
  panels <- paste0(cohorts$visits, " visits (", cohorts$units, " units)")
  data$cohort <- factor(panels[match(visits, cohorts$visits)], levels = panels)
  bars <- do.call(rbind, lapply(seq_along(labels), function(i) {
    bins <- history_plot_bins(x$replicated[, i])
    bins$position <- data$position[i] + 0.06
    bins$cohort <- data$cohort[i]
    bins
  }))
  underlay <- ggplot2::geom_rect(data = bars, inherit.aes = FALSE,
    ggplot2::aes(xmin = .data$left, xmax = .data$right, ymin = .data$position,
                 ymax = .data$position + 0.19 * .data$height), fill = "#9CBFD0")
  plot_ppc_intervals(data, labels, prob, x_label = "Number of units",
    y_label = "Detection history", caption = " Light blue bars: replicated counts.",
    underlay = underlay) +
    ggplot2::facet_grid(rows = ggplot2::vars(.data$cohort), scales = "free_y", space = "free_y")
}

history_plot_bins <- function(counts) {
  # Keep small counts discrete and cap the number of bins for wide ranges.
  first <- min(counts)
  width <- max(1, ceiling((max(counts) - first + 1) / 30))
  frequencies <- table((counts - first) %/% width)
  left <- first + width * as.numeric(names(frequencies)) - 0.5
  data.frame(left = left, right = left + width,
             height = as.numeric(frequencies) / max(frequencies))
}

plot_history_distributions <- function(x) {
  # Building panel grobs needs a graphics device. Avoid opening a plot file.
  if (grDevices::dev.cur() == 1L) {
    grDevices::pdf(file = NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
  }
  histories <- sub("^[^:]+:", "", names(x$observed))
  visits <- nchar(histories)
  detections <- nchar(gsub("0", "", histories))
  cohorts <- x$details$cohorts
  # Keep histories with the same detection count together. Wrap wide rows.
  columns <- min(6L, max(table(visits, detections)))
  rows <- list()
  for (cohort in seq_len(nrow(cohorts))) {
    rows[[length(rows) + 1L]] <- list(
      label = paste0(cohorts$visits[cohort], " visits (", cohorts$units[cohort], " units)")
    )
    i <- which(visits == cohorts$visits[cohort])
    for (group in split(i, detections[i])) {
      k <- detections[group[1L]]
      label <- paste(k, if (k == 1L) "detection" else "detections")
      for (panels in split(group, (seq_along(group) - 1L) %/% columns)) {
        rows[[length(rows) + 1L]] <- list(label = label, panels = panels)
        label <- ""
      }
    }
  }

  header <- vapply(rows, function(row) is.null(row$panels), logical(1))
  layout <- grid::grid.layout(length(rows) + 1L, columns + 1L,
    widths = grid::unit(c(0.85, rep(1, columns)), "null"),
    heights = grid::unit(c(ifelse(header, 0.45, 1), 0.5), "null"))
  grobs <- list()
  for (i in seq_along(rows)) {
    row <- rows[[i]]
    grobs[[length(grobs) + 1L]] <- grid::textGrob(
      row$label, x = grid::unit(8, "pt"), just = "left",
      gp = grid::gpar(fontsize = if (header[i]) 11 else 9,
                      fontface = if (header[i]) "bold" else "plain"),
      vp = grid::viewport(layout.pos.row = i,
                          layout.pos.col = if (header[i]) seq_len(columns + 1L) else 1L)
    )
    for (j in seq_along(row$panels)) {
      k <- row$panels[j]
      panel <- history_distribution_panel(histories[k], x$observed[k], x$replicated[, k])
      grobs[[length(grobs) + 1L]] <- grid::grobTree(ggplot2::ggplotGrob(panel),
        vp = grid::viewport(layout.pos.row = i, layout.pos.col = j + 1L))
    }
  }
  grobs[[length(grobs) + 1L]] <- grid::textGrob(
    paste("Number of units with each history. Panels have separate count scales.",
          "Black lines mark the observed counts."),
    x = grid::unit(8, "pt"), just = "left", gp = grid::gpar(fontsize = 9),
    vp = grid::viewport(layout.pos.row = length(rows) + 1L)
  )
  grid::gTree(children = do.call(grid::gList, grobs),
              vp = grid::viewport(layout = layout), cl = "flocker_ppc_distribution")
}

history_distribution_panel <- function(history, observed, replicated) {
  bins <- history_plot_bins(replicated)
  ggplot2::ggplot(bins) +
    ggplot2::geom_rect(ggplot2::aes(xmin = .data$left, xmax = .data$right,
                                   ymax = .data$height), ymin = 0, fill = "#79A9C0") +
    ggplot2::geom_vline(xintercept = observed, linewidth = 0.4) +
    ggplot2::scale_x_continuous(breaks = function(limits) {
      ticks <- unique(round(pretty(limits, n = 3)))
      ticks[ticks >= 0]
    }) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.4))) +
    ggplot2::labs(title = history) +
    ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
                   axis.title = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_blank(),
                   axis.line.x = ggplot2::element_line(linewidth = 0.25),
                   panel.grid = ggplot2::element_blank())
}

#' @export
print.flocker_ppc_distribution <- function(x, ...) {
  grid::grid.newpage()
  grid::grid.draw(x)
  invisible(x)
}

#### Spatial join counts ####

#' Configure a spatial join-count check
#'
#' Compare spatial autocorrelation in binary detection data. Use the result
#' as the `check` in [pp_check_flocker()].
#' @param coordinates An `sf` object with POINT geometry or an `sfc_POINT`
#'   object with a known coordinate reference system. Supply one point per
#'   unit or site, in the same order as the rows of `obs`. Explicit row
#'   names on an `sf` object or names on an `sfc_POINT` object must match the
#'   unit or site names when those are available.
#' @param distance_breaks One or more strictly increasing, positive, finite
#'   upper boundaries in kilometers for unweighted join counts. The first
#'   band is a circle starting at zero, inclusive. Subsequent bands are
#'   annuli and exclude their lower boundary. Every band includes its upper
#'   boundary. NULL (the default) selects the boundaries automatically.
#'   Supply either explicit breaks or `weights`.
#' @param by Optional name of a unit covariate or a column in the `sf`
#'   coordinates. Count pairs within each group defined by this variable.
#'   If the name is present in both sources, their group labels must agree at
#'   surveyed sites. A site's group must be the same in every surveyed
#'   season. Grouping can also be supplied to [pp_check_flocker()].
#' @param statistic Use `"standardized"` (default) for the standardized
#'   positive join count or `"raw"` for the unstandardized count or weighted sum.
#' @param weights Optional Gaussian weights from [gaussian_weights()]. NULL
#'   (the default) uses unweighted distance bands.
#' @details Join counts measure spatial autocorrelation in binary data and
#'   are analogous to Moran's I. This check asks whether the model captures
#'   the spatial pattern of sites with at least one detection. A site counts
#'   as detected if any sampled visit has a detection or a positive count.
#'   Distances are measured along the ellipsoid of the supplied coordinate
#'   reference system. This check requires the `sf` and `geosphere` packages.
#'
#'   The check evaluates each recorded species separately for augmented
#'   models and each season separately for dynamic models. If `by` is
#'   supplied, comparisons are further separated by group within each species
#'   or season. A grouping covariate can also be supplied in `new_data`.
#'
#'   Automatic distances use the pooled median distance to the first, fourth,
#'   and 16th nearest neighbors among surveyed sites in the same group.
#'   Additional ranks double from 32 up to 25 percent of the largest group's
#'   surveyed site count. For rank `k`, only groups with at least `k + 1`
#'   surveyed sites contribute to the median. Each distinct positive median
#'   defines one shared distance. A survey layout shared by the species in
#'   an augmented model contributes once.
#'
#'   A group supports a band if at least five participating sites have
#'   detections and at least five have no detections. A site participates
#'   if it has a surveyed neighbor in the same group and within the band.
#'   If no group supports an automatic band, it is merged with the next
#'   band, or with the previous band if it is the last. Merging stops when
#'   every band has support or only one band remains. The check determines
#'   support from the observed detections and then uses the same boundaries
#'   for all predictive replicates. Explicit band boundaries and Gaussian
#'   scales are used as supplied or selected.
#'
#'   The standardized statistic subtracts the randomization mean and divides
#'   by the randomization standard deviation. The reference distribution
#'   assigns the same number of detected sites uniformly among all surveyed
#'   sites in the comparison. Standardization is performed separately for
#'   the observed data and each predictive replicate. The standardized value
#'   is missing when the randomization variance is zero.
#'
#'   The result's `details$joins` table labels each comparison and reports the
#'   number of eligible pairs, surveyed units, units with detections
#'   (`detected_units`), and observed positive joins (`raw_count`). A join is
#'   positive when both sites had a detection. The table also reports
#'   participating sites with and without detections, effective sites, and
#'   whether the comparison meets the support criterion. The plot includes
#'   only comparisons that meet the criterion. Gaussian comparisons report
#'   the half-weight distance, the maximum distance at which pairs contribute,
#'   and the observed weighted sum (`weighted_sum`).
#'   Excess raw joins can reflect clustering or more widespread detections
#'   overall. Spatial structure in either occupancy or detection can produce
#'   clustered detections.
#' @return A check specification for [pp_check_flocker()].
#' @md
#' @export
#' @examples
#' \dontrun{
#' locations <- sf::st_as_sf(sites, coords = c("longitude", "latitude"), crs = 4326)
#' result <- pp_check_flocker(fit, spatial_join_counts(locations, by = "species"))
#' plot(result, style = "distribution")
#'
#' check <- spatial_join_counts(locations, weights = gaussian_weights(c(2, 5, 10)))
#' pp_check_flocker(fit, check)
#' }
spatial_join_counts <- function(coordinates, distance_breaks = NULL, by = NULL,
                                statistic = c("standardized", "raw"), weights = NULL) {
  statistic <- match.arg(statistic)
  if (!is.null(distance_breaks)) {
    validate_spatial_distances(distance_breaks, "distance_breaks")
    if (!is.null(weights)) stop("Supply either distance_breaks or weights.", call. = FALSE)
  }
  if (!is.null(weights) && !inherits(weights, "flocker_gaussian_weights")) {
    stop("weights must be supplied by gaussian_weights().", call. = FALSE)
  }
  if (!is.null(by) && (!is.character(by) || length(by) != 1L || is.na(by) || !nzchar(by))) {
    stop("by must name one unit covariate or sf column.", call. = FALSE)
  }
  locations <- spatial_join_geometry(coordinates)
  configured_by <- by
  structure(function(data, by = NULL) {
    if (!is.null(configured_by) && !is.null(by) && !identical(configured_by, by)) {
      stop("Supply the same by value to pp_check_flocker() and spatial_join_counts(), or choose one.",
           call. = FALSE)
    }
    species_requested <- data$type == "augmented" && identical(by, "species")
    if (is.null(by)) by <- configured_by
    coordinate_group <- if (!species_requested && is.character(by) && length(by) == 1L &&
                            inherits(coordinates, "sf")) coordinates[[by]]
    if (!is.null(coordinate_group) &&
        (!is.atomic(coordinate_group) || !is.null(dim(coordinate_group)))) {
      stop("The sf grouping column must contain one value per unit or site.", call. = FALSE)
    }
    setup_spatial_join_counts(data, locations, distance_breaks, by, statistic,
                              coordinate_group, weights, species_requested)
  }, class = "flocker_ppc_config")
}

#' Configure Gaussian weights for a spatial join-count check
#'
#' Each half-weight distance defines a comparison. A pair at distance `d`
#' receives weight `2^(-(d / h)^2)`, where `h` is its half-weight distance.
#' @param half_weight_km Strictly increasing, finite, positive half-weight
#'   distances in kilometers. NULL (the default) uses the automatic
#'   nearest-neighbor distances described in [spatial_join_counts()].
#' @param max_distance_km Optional finite, positive cutoff in kilometers,
#'   applied to every comparison. NULL uses three times each comparison's
#'   half-weight distance. Pairs at the cutoff are included.
#' @return A weights specification for [spatial_join_counts()].
#' @md
#' @export
gaussian_weights <- function(half_weight_km = NULL, max_distance_km = NULL) {
  if (!is.null(half_weight_km)) validate_spatial_distances(half_weight_km, "half_weight_km")
  if (!is.null(max_distance_km) &&
      (!is.numeric(max_distance_km) || !is.null(dim(max_distance_km)) ||
       length(max_distance_km) != 1L || !is.finite(max_distance_km) || max_distance_km <= 0)) {
    stop("max_distance_km must be a finite positive number.", call. = FALSE)
  }
  structure(list(half_weight_km = half_weight_km, max_distance_km = max_distance_km),
            class = "flocker_gaussian_weights")
}

validate_spatial_distances <- function(distances, name) {
  if (!is.numeric(distances) || !is.null(dim(distances)) || !length(distances) ||
      any(!is.finite(distances)) || distances[1L] <= 0 || any(diff(distances) <= 0)) {
    stop(name, " must be strictly increasing, finite, and positive.", call. = FALSE)
  }
}

spatial_join_geometry <- function(coordinates) {
  if (!inherits(coordinates, c("sf", "sfc_POINT"))) {
    stop("coordinates must be an sf object with POINT geometry or an sfc_POINT object.",
         call. = FALSE)
  }
  for (pkg in c("sf", "geosphere")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("spatial_join_counts() requires the '", pkg, "' package.", call. = FALSE)
    }
  }
  geometry <- sf::st_geometry(coordinates)
  if (!inherits(geometry, "sfc_POINT") || !length(geometry) || any(sf::st_is_empty(geometry))) {
    stop("coordinates must contain nonempty POINT geometries.", call. = FALSE)
  }
  crs <- sf::st_crs(geometry)
  if (is.na(crs)) {
    stop("coordinates must have a known coordinate reference system.", call. = FALSE)
  }
  geographic <- sf::st_crs(crs$gcs_crs)
  a <- as.numeric(geographic$SemiMajor)
  b <- as.numeric(geographic$SemiMinor)
  if (length(a) != 1L || length(b) != 1L || !all(is.finite(c(a, b))) || min(a, b) <= 0) {
    stop("The coordinate reference system must define an ellipsoid.", call. = FALSE)
  }
  xy <- sf::st_coordinates(geometry)[, 1:2, drop = FALSE]
  if (any(!is.finite(xy))) {
    stop("coordinates must contain finite horizontal coordinates.", call. = FALSE)
  }

  # Use the input ellipsoid and normalize to longitude/latitude in degrees.
  degrees <- sprintf("+proj=longlat +a=%.17g +b=%.17g +type=crs", a, b)
  lonlat <- sf::sf_project(crs$wkt, degrees, xy, keep = TRUE, authority_compliant = FALSE)
  if (any(!is.finite(lonlat)) || any(abs(lonlat[, 2L]) > 90)) {
    stop("Could not transform all coordinates to longitude and latitude.", call. = FALSE)
  }
  wrap <- abs(lonlat[, 1L]) > 180
  lonlat[wrap, 1L] <- (lonlat[wrap, 1L] + 180) %% 360 - 180

  # Cartesian coordinates on the ellipsoid give a lower bound on distance.
  radians <- lonlat * pi / 180
  lat <- radians[, 2L]
  lon <- radians[, 1L]
  eccentricity_sq <- 1 - (b / a)^2
  radius <- a / (1000 * sqrt(1 - eccentricity_sq * sin(lat)^2))
  xyz <- cbind(radius * cos(lat) * cos(lon), radius * cos(lat) * sin(lon),
               radius * (1 - eccentricity_sq) * sin(lat))
  site_names <- if (inherits(coordinates, "sf")) {
    if (.row_names_info(coordinates, 1L) > 0L) rownames(coordinates)
  } else {
    names(coordinates)
  }
  list(lonlat = lonlat, xyz = xyz, a = a, f = 1 - b / a, names = site_names)
}

setup_spatial_join_counts <- function(data, locations, distance_breaks, by, statistic,
                                      coordinate_group, weights, species_requested) {
  obs <- data$obs
  if (nrow(locations$lonlat) != nrow(obs)) {
    stop("coordinates must have one row per unit or site.", call. = FALSE)
  }
  coordinate_names <- locations$names
  site_names <- dimnames(obs)[[1L]]
  if (!is.null(coordinate_names) && !is.null(site_names) &&
      !identical(coordinate_names, site_names)) {
    stop("Coordinate row names must match the unit or site names in order.", call. = FALSE)
  }
  n_site <- nrow(obs)
  n_visit <- ncol(obs)
  nested <- length(dim(obs)) == 3L
  n_slice <- if (nested) dim(obs)[3L] else 1L
  slice_names <- if (nested) dimnames(obs)[[3L]]
  if (is.null(slice_names)) slice_names <- as.character(seq_len(n_slice))
  augmented <- data$type == "augmented"
  by_species <- species_requested || (augmented && identical(by, "species") &&
    is.null(coordinate_group) && !by %in% names(data$unit_covs))
  if (by_species) by <- NULL
  site_groups <- if (is.null(by)) list(all = seq_len(n_site)) else
    ppc_group_sites(data, by, coordinate_group)
  slices <- if (augmented) which(!grepl("^pseudospecies[0-9]+$", slice_names)) else
    seq_len(n_slice)
  dim(obs) <- c(n_site, n_visit, n_slice)
  observed_detected <- matrix(vapply(slices, function(s) {
    rowSums(obs[, , s, drop = FALSE] > 0L, na.rm = TRUE) > 0L
  }, logical(n_site)), nrow = n_site)
  layout_index <- if (augmented) rep.int(1L, length(slices)) else seq_along(slices)

  # Augmented species share the same survey mask and site covariates.
  layouts <- lapply(if (augmented) utils::head(slices, 1L) else slices, function(s) {
    surveyed <- rowSums(!is.na(obs[, , s, drop = FALSE])) > 0L
    Filter(length, lapply(site_groups, function(sites) sites[surveyed[sites]]))
  })
  gaussian <- !is.null(weights)
  distances <- if (gaussian) weights$half_weight_km else distance_breaks
  automatic <- is.null(distances)
  if (automatic) {
    distances <- spatial_auto_distances(unlist(layouts, recursive = FALSE), locations)
  }
  breaks <- c(0, distances)
  cutoffs <- if (is.null(weights$max_distance_km)) pmin(3 * distances, .Machine$double.xmax) else
    rep(weights$max_distance_km, length(distances))
  max_distance <- if (gaussian) max(cutoffs) else max(distances)
  edges <- lapply(layouts, function(sites) {
    lapply(sites, spatial_neighbor_pairs, locations = locations, max_distance = max_distance)
  })
  if (automatic && !gaussian) {
    breaks <- spatial_merge_bands(breaks, layouts, edges, observed_detected, layout_index)
  }

  standardized <- statistic == "standardized"
  bands <- lapply(seq_along(layouts), function(i) {
    Map(function(pairs, members) {
      if (gaussian) {
        parts <- lapply(seq_along(cutoffs), function(j) {
          included <- pairs[pairs$distance <= cutoffs[j], , drop = FALSE]
          included$weight <- 2^(-(included$distance / distances[j])^2)
          included
        })
      } else {
        band <- cut(pairs$distance, breaks, labels = FALSE, include.lowest = TRUE)
        parts <- split(pairs, factor(band, levels = seq_len(length(breaks) - 1L)))
      }
      lapply(parts, function(pairs) {
        pairs$distance <- NULL
        degree <- spatial_join_degrees(pairs, members)
        list(pairs = pairs, members = members, degree = degree,
             total_weight = if (gaussian) sum(pairs$weight) else nrow(pairs),
             variance_terms = if (standardized) spatial_join_variance_terms(pairs, members, degree))
      })
    }, edges[[i]], layouts[[i]])
  })
  rm(edges)

  comparisons <- list()
  groups <- list()
  for (i in seq_along(slices)) {
    s <- slices[i]
    layout_bands <- bands[[layout_index[i]]]
    detected <- observed_detected[, i]
    for (g in seq_along(layout_bands)) {
      for (j in seq_along(layout_bands[[g]])) {
        comparison <- layout_bands[[g]][[j]]
        pairs <- comparison$pairs
        degree <- comparison$degree
        participating <- degree > 0L
        n_detected <- sum(detected[comparison$members[participating]])
        n_nondetected <- sum(participating) - n_detected
        effective_sites <- if (any(participating)) {
          sum(degree)^2 / sum(as.double(degree)^2)
        } else 0
        k <- length(comparisons) + 1L
        comparisons[[k]] <- comparison
        positive <- detected[pairs$from] & detected[pairs$to]
        groups[[k]] <- data.frame(
          slice = s, species = if (augmented) slice_names[s] else NA_character_,
          season = if (data$type == "multi") slice_names[s] else NA_character_,
          group = names(layout_bands)[g], lower = if (gaussian) 0 else breaks[j],
          upper = if (gaussian) cutoffs[j] else breaks[j + 1L],
          pairs = nrow(pairs), surveyed_units = length(comparison$members),
          participating_sites = sum(participating), effective_sites = effective_sites,
          participating_detected_sites = n_detected,
          participating_nondetected_sites = n_nondetected,
          supported = spatial_join_supported(n_detected, n_nondetected),
          detected_units = sum(detected[comparison$members]), raw_count = sum(positive)
        )
        if (gaussian) {
          groups[[k]]$half_weight_km <- distances[j]
          groups[[k]]$max_distance_km <- cutoffs[j]
          groups[[k]]$weighted_sum <- sum(pairs$weight[positive])
        }
      }
    }
  }
  if (!length(comparisons)) {
    stop("No surveyed groups are available for the spatial join-count check.", call. = FALSE)
  }
  joins <- do.call(rbind, groups)
  labels <- if (gaussian) paste0("Half-weight ", joins$half_weight_km, " km") else
    paste0(joins$lower, " to ", joins$upper)
  group_table <- NULL
  if (by_species) {
    group_table <- data.frame(group = joins$species, statistic = labels)
  } else if (!is.null(by)) {
    group_table <- data.frame(group = joins$group,
                              statistic = if (nested) paste(slice_names[joins$slice], labels, sep = ": ") else labels)
    labels <- paste(joins$group, labels, sep = ": ")
  }
  if (nested) labels <- paste(slice_names[joins$slice], labels, sep = ": ")
  joins$statistic <- make.unique(labels)
  if (!is.null(group_table)) group_table$column <- joins$statistic
  slice_columns <- match(joins$slice, slices)
  joins$slice <- NULL

  evaluate_joins <- function(obs) {
    dim(obs) <- c(n_site, n_visit, n_slice)
    detected <- matrix(vapply(slices, function(s) {
      rowSums(obs[, , s, drop = FALSE] > 0L, na.rm = TRUE) > 0L
    }, logical(n_site)), nrow = n_site)
    counts <- vapply(seq_along(comparisons), function(i) {
      comparison <- comparisons[[i]]
      pairs <- comparison$pairs
      s <- slice_columns[i]
      positive <- detected[pairs$from, s] & detected[pairs$to, s]
      count <- if (gaussian) sum(pairs$weight[positive]) else sum(positive)
      if (!standardized) return(count)
      k <- sum(detected[comparison$members, s])
      spatial_join_z(count, k, length(comparison$members), comparison$total_weight,
                     comparison$variance_terms)
    }, numeric(1))
    stats::setNames(counts, joins$statistic)
  }
  list(statistic = evaluate_joins, name = "spatial_join_counts", groups = group_table,
       visible = joins$statistic[joins$supported],
       details = list(statistic = statistic, joins = joins,
                      distance_breaks = if (!gaussian) breaks[-1L],
                      half_weight_km = if (gaussian) distances))
}

spatial_join_degrees <- function(pairs, members) {
  tabulate(match(c(pairs$from, pairs$to), members), nbins = length(members))
}

spatial_join_supported <- function(detected, nondetected) {
  detected >= 5L & nondetected >= 5L
}

spatial_merge_bands <- function(breaks, layouts, edges, detected, layout_index) {
  groups <- unlist(layouts, recursive = FALSE)
  edges <- unlist(edges, recursive = FALSE)
  slices <- rep(lapply(seq_along(layouts), function(i) which(layout_index == i)), lengths(layouts))
  # Keep degree vectors so merging two bands only involves adding their degrees.
  n_band <- length(breaks) - 1L
  degrees <- Map(function(members, pairs) {
    band <- cut(pairs$distance, breaks, labels = FALSE, include.lowest = TRUE)
    lapply(split(pairs, factor(band, levels = seq_len(n_band))),
           spatial_join_degrees, members = members)
  }, groups, edges)
  while (length(breaks) > 2L) {
    supported <- Map(function(bands, members, columns) {
      vapply(bands, function(degree) {
        participating <- members[degree > 0L]
        n_detected <- colSums(detected[participating, columns, drop = FALSE])
        any(spatial_join_supported(n_detected, length(participating) - n_detected))
      }, logical(1))
    }, degrees, groups, slices)
    weak <- which(!Reduce("|", supported))
    if (!length(weak)) break
    left <- min(weak[1L], length(breaks) - 2L)
    degrees <- lapply(degrees, function(bands) {
      bands[[left]] <- bands[[left]] + bands[[left + 1L]]
      bands[-(left + 1L)]
    })
    breaks <- breaks[-(left + 1L)]
  }
  breaks
}

spatial_join_variance_terms <- function(pairs, members, degree = spatial_join_degrees(pairs, members)) {
  n <- length(members)
  if (n <= 2L || !nrow(pairs)) return(c(degree = 0, residual = 0))

  # Decompose the centered edge weights into additive site effects and a
  # residual with zero sum at every site. Their randomization variances add.
  possible <- choose(n, 2)
  weights <- pairs$weight
  if (is.null(weights)) {
    total <- nrow(pairs)
    total_ss <- total * (1 - total / possible)
  } else {
    total <- sum(weights)
    mean_weight <- total / possible
    total_ss <- sum((weights - mean_weight)^2) + (possible - length(weights)) * mean_weight^2
    endpoints <- match(c(pairs$from, pairs$to), members)
    sums <- rowsum(rep(weights, 2L), endpoints)
    degree <- numeric(n)
    degree[as.integer(rownames(sums))] <- sums[, 1L]
  }
  degree_ss <- sum((degree - 2 * total / n)^2) / (n - 2)
  residual_ss <- total_ss - degree_ss
  if (n == 3L || residual_ss <= 8 * .Machine$double.eps * total_ss) residual_ss <- 0
  c(degree = degree_ss, residual = residual_ss)
}

spatial_join_z <- function(count, k, n, m, variance_terms) {
  if (k < 2L || k == n) return(NA_real_)
  p2 <- (k / n) * ((k - 1) / (n - 1))
  remaining <- n - k
  # Sampling k sites without replacement selects both endpoints with
  # probability p2. These variance terms avoid cancellation for dense graphs.
  variance <- variance_terms[["degree"]] * p2 * (k - 1) * remaining / (n - 2)
  if (n > 3L) {
    variance <- variance + variance_terms[["residual"]] * p2 *
      (remaining / (n - 2)) * ((remaining - 1) / (n - 3))
  }
  if (variance == 0) return(NA_real_)
  (count - m * p2) / sqrt(variance)
}

spatial_auto_distances <- function(groups, locations) {
  largest <- max(c(0L, lengths(groups)))
  ranks <- c(1L, 4L, 16L)
  rank <- 32L
  while (rank <= largest / 4) {
    ranks <- c(ranks, rank)
    rank <- 2 * rank
  }
  ranks <- ranks[ranks < largest]
  pooled <- lapply(groups[lengths(groups) >= 2L], spatial_neighbor_distances,
                   locations = locations, ranks = ranks)
  distances <- if (length(pooled)) {
    apply(do.call(rbind, pooled), 2L, stats::median, na.rm = TRUE)
  }
  distances <- sort(unique(distances[distances > 0]))
  if (!length(distances)) {
    stop("No positive nearest-neighbor distances are available. Supply explicit distances.",
         call. = FALSE)
  }
  distances
}

spatial_neighbor_distances <- function(sites, locations, ranks) {
  n <- length(sites)
  eligible <- ranks < n
  needed <- ranks[eligible]
  k <- max(needed)
  xyz <- locations$xyz[sites, , drop = FALSE]
  axis <- which.max(apply(xyz, 2L, function(x) diff(range(x))))
  sorted <- order(xyz[, axis])
  sites <- sites[sorted]
  xyz <- xyz[sorted, , drop = FALSE]
  x <- xyz[, axis]
  distances <- matrix(NA_real_, nrow = n, ncol = length(ranks))
  for (i in seq_len(n)) {
    # Any k other sites give an upper bound via the largest of their distances.
    # Seed with nearby sites in the sorted axis, then use the chord to screen
    # candidates. Only the ellipsoidal distances determine the final ranks.
    start <- max(1L, min(i - k %/% 2L, n - k))
    end <- start + k
    seed <- seq.int(start, end)
    seed <- seed[seed != i]
    known <- spatial_geodesic(sites[i], sites[seed], locations)
    radius <- max(known) + 1e-9
    limits <- findInterval(x[i] + c(-radius, radius), x)
    candidates <- seq.int(limits[1L] + 1L, limits[2L])
    candidates <- candidates[candidates < start | candidates > end]
    if (length(candidates)) {
      offset <- sweep(xyz[candidates, , drop = FALSE], 2L, xyz[i, ])
      candidates <- candidates[rowSums(offset^2) <= radius^2]
      if (length(candidates)) {
        known <- c(known, spatial_geodesic(sites[i], sites[candidates], locations))
      }
    }
    distances[i, eligible] <- sort.int(known, partial = needed)[needed]
  }
  distances
}

spatial_neighbor_pairs <- function(sites, locations, max_distance) {
  empty <- data.frame(from = integer(), to = integer(), distance = numeric())
  if (length(sites) < 2L) return(empty)
  xyz <- locations$xyz[sites, , drop = FALSE]
  axis <- which.max(apply(xyz, 2L, function(x) diff(range(x))))
  sorted <- order(xyz[, axis])
  sites <- sites[sorted]
  xyz <- xyz[sorted, , drop = FALSE]
  x <- xyz[, axis]

  # Allow for rounding in the chord screen. Filter using the geodesic alone.
  radius <- max_distance + 1e-9
  end <- findInterval(x + radius, x)
  pairs <- lapply(which(end > seq_along(x)), function(i) {
    j <- seq.int(i + 1L, end[i])
    offset <- sweep(xyz[j, , drop = FALSE], 2L, xyz[i, ])
    neighbors <- sites[j[rowSums(offset^2) <= radius^2]]
    if (!length(neighbors)) return(NULL)
    distance <- spatial_geodesic(sites[i], neighbors, locations)
    keep <- distance <= max_distance
    data.frame(from = rep.int(sites[i], sum(keep)), to = neighbors[keep], distance = distance[keep])
  })
  do.call(rbind, c(list(empty), pairs))
}

spatial_geodesic <- function(from, to, locations) {
  geosphere::distGeo(locations$lonlat[from, ], locations$lonlat[to, , drop = FALSE],
                     a = locations$a, f = locations$f) / 1000
}
