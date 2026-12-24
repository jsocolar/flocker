# Priors defined by flocker. All other defaults come from brms.
flocker_probability_intercept_prior <- "logistic(0, 1)"
flocker_probability_sd_prior <- "student_t(3, 0, 2.5)"
flocker_autologistic_intercept_prior <- "student_t(3, 3, 2)"
flocker_gp_lscale_fallback_prior <- "normal(0, 0.5)"

nmix_dispersion_priors <- list(
  shape = list(
    prior = "flocker_log_inv_gamma(0.4, 0.3)",
    description = "inverse-gamma(0.4, 0.3) on baseline shape = exp(Intercept_shape)",
    # Simplify inv_gamma_lpdf(exp(eta) | a, b) + eta to avoid overflow at large eta.
    stan_file = "flocker_log_inv_gamma.stan"
  ),
  rho = list(
    prior = "flocker_logit_beta(1, 2)",
    description = "triangular(0, 1, 0) on the inverse-logit of the rho intercept",
    # Include the inverse-logit Jacobian in the logit-scale beta density.
    stan_file = "flocker_logit_beta.stan"
  )
)

# Give each closure unit equal weight in the abundance prior.
nmix_abundance_priors <- function(counts, unit_offsets) {
  visits <- diff(unit_offsets)
  unit <- rep.int(seq_along(visits), visits)
  unit_means <- rowsum(as.numeric(counts), unit, reorder = FALSE)[, 1L] / visits
  location <- log(max(0.7, 2 * mean(unit_means)))

  # Apply the brms log-link heuristic to one count summary per unit.
  log_means <- log(ifelse(unit_means == 0, 0.1, unit_means))
  scale <- max(2.5, round(stats::mad(log_means), 1))
  list(intercept = sprintf("normal(%.17g, 2)", location),
       sd = sprintf("student_t(3, 0, %.1f)", scale))
}

# Calibrate in the original GP's units. The auxiliary brms model just asks
# for its default on the supplied coordinates, with rescaling disabled.
brms_gp_distance_prior <- function(coords) {
  coords <- as.data.frame(unique(coords))
  # The two target quantiles cannot be calibrated from a single distance.
  if (nrow(coords) < 3L) return(flocker_gp_lscale_fallback_prior)
  names(coords) <- paste0("x", seq_len(ncol(coords)))
  gp <- as.call(c(list(quote(gp)), lapply(names(coords), as.name), scale = FALSE))
  formula <- stats::as.formula(call("~", quote(y), gp))
  coords$y <- 0
  tab <- withCallingHandlers(brms::get_prior(formula, data = coords), warning = function(w) {
    # brms's optimizer can try out-of-range parameters before it converges.
    if (identical(conditionMessage(w), "NaNs produced")) invokeRestart("muffleWarning")
  })
  tab$prior[tab$class == "lscale" & nzchar(tab$coef)]
}

occupancy_default_priors <- function(output, formula, data, family, metadata,
                                     multi_init, data2, prior, stanvars, threads, ...) {
  available <- flocker_fit_code_util("prior", formula, data = data,
    data2 = data2, family = family, stanvars = stanvars, threads = threads, ...)
  # Use brms' parameter table to find the modeled centered intercepts.
  intercepts <- available$class == "Intercept" & available$nlpar == "" &
    available$dpar %in% c("", "occ", "colo", "ex", "Omega", "autologistic")
  available$prior[intercepts] <- ifelse(
    available$dpar[intercepts] == "autologistic",
    flocker_autologistic_intercept_prior, flocker_probability_intercept_prior
  )
  # Retain the brms default when it already matches the fixed scale.
  sd_rows <- available$class %in% c("sd", "sds", "sdgp") &
    available$coef == "" & available$group == "" &
    available$prior != flocker_probability_sd_prior
  available$prior[sd_rows] <- flocker_probability_sd_prior
  lscale <- gp_lscale_priors(available, formula, data, family,
    rows = occupancy_gp_rows(metadata, nrow(data), multi_init), data2 = data2, ...)
  lscale_rows <- lscale != available$prior
  available$prior <- lscale
  if (output == "prior") return(list(table = available))

  defaults <- available[intercepts | sd_rows | lscale_rows, ]
  apply_flocker_prior_defaults(defaults, prior, stanvars)
}

nmix_default_priors <- function(formula, data, family, unit_offsets,
                                data2, prior, stanvars, ...) {
  available <- brms::get_prior(formula, data = data, data2 = data2,
                              family = family, ...)
  selected <- available$dpar %in% c("", "abund") & available$nlpar == "" &
    available$coef == "" & available$group == "" &
    available$class %in% c("Intercept", "sd", "sds", "sdgp")
  baseline <- available[selected, ]
  detection <- baseline$dpar == ""
  intercept <- baseline$class == "Intercept"
  # Match the brms logistic-regression scale for detection SDs.
  baseline$prior[detection & intercept] <- flocker_probability_intercept_prior
  baseline$prior[detection & !intercept] <- flocker_probability_sd_prior
  if (any(!detection)) {
    abundance_priors <- nmix_abundance_priors(data$ff_y, unit_offsets)
    baseline$prior[!detection & intercept] <- abundance_priors$intercept
    baseline$prior[!detection & !intercept] <- abundance_priors$sd
  }

  # Current N-mixtures have no placeholder rows. Use all packed GP inputs.
  lscale <- gp_lscale_priors(available, formula, data, family, data2 = data2, ...)
  lscale_rows <- lscale != available$prior
  available$prior <- lscale

  dispersion <- nmix_dispersion_priors
  centered <- available$class == "Intercept" & available$nlpar == "" &
    available$dpar %in% names(dispersion)
  dispersion_rows <- available[centered, ]
  dispersion_rows$prior <- vapply(dispersion[dispersion_rows$dpar],
                                 function(x) x$prior, character(1))

  # brms treats mu as an alias for the main parameter when specifying priors.
  if (!is.null(prior)) prior$dpar[prior$dpar == "mu"] <- ""
  apply_flocker_prior_defaults(rbind(baseline, available[lscale_rows, ], dispersion_rows),
                               prior, stanvars, dispersion)
}

# Drop only the package defaults that a user supplied. Leave duplicate user
# entries intact so brms handles them the same way as in a native model.
apply_flocker_prior_defaults <- function(defaults, prior, stanvars, custom = list()) {
  if (!nrow(defaults) || (!is.null(prior) && !inherits(prior, "brmsprior"))) {
    return(list(prior = prior, stanvars = stanvars, custom_prior = NULL))
  }

  defaults <- brms::set_prior(defaults$prior, class = defaults$class,
                             coef = defaults$coef, group = defaults$group,
                             resp = defaults$resp, dpar = defaults$dpar,
                             nlpar = defaults$nlpar)
  if (!is.null(prior)) {
    overridden <- utils::tail(duplicated(rbind(prior, defaults)), nrow(defaults))
    defaults <- defaults[!overridden, , drop = FALSE]
  }
  if (nrow(defaults)) {
    prior <- if (is.null(prior)) defaults else rbind(prior, defaults)
  }

  active <- intersect(defaults$dpar[defaults$class == "Intercept"], names(custom))
  for (dpar in active) {
    path <- system.file("stan", custom[[dpar]]$stan_file, package = "flocker",
                        mustWork = TRUE)
    code <- paste(c("", readLines(path)), collapse = "\n")
    stanvars <- stanvars + brms::stanvar(scode = code, block = "functions")
  }
  descriptions <- vapply(custom[names(custom) %in% active],
                         function(x) x$description, character(1), USE.NAMES = FALSE)
  list(prior = prior, stanvars = stanvars,
       custom_prior = if (length(descriptions)) descriptions)
}

# Packed rows at which each predictor enters the occupancy likelihood.
occupancy_gp_rows <- function(metadata, n, multi_init) {
  rows <- list(mu = seq_len(n), occ = metadata$unit_start)
  if (metadata$type == "single_C") rows$occ <- rows$mu
  if (metadata$type %in% c("twolevel_single", "augmented")) {
    rows$Omega <- metadata$group_start
  }
  if (metadata$type == "multi") {
    rows$mu <- which(!metadata$placeholder)
    rows$occ <- metadata$series_start
    transitions <- metadata$unit_start
    if (multi_init == "explicit") {
      transitions <- setdiff(transitions, metadata$series_start)
    }
    rows$colo <- rows$ex <- rows$autologistic <- transitions
  }
  rows
}

# A named row map restricts inputs for the listed distributional parameters.
# Unlisted parameters use every packed row.
gp_lscale_priors <- function(available, formula, data, family, rows = list(),
                             data2 = NULL, ..., knots = NULL, drop_unused_levels = TRUE,
                             autocor = NULL, sparse = NULL, cov_ranef = NULL) {
  candidates <- which(available$class == "lscale" & nzchar(available$coef))
  if (!length(candidates) || !length(rows)) return(available$prior)

  # Use the GP coordinates prepared by brms, including its scaling and
  # factor contrasts. brms 2.22 moved these from the terms to the frame.
  api <- asNamespace("brms")
  formula <- get("validate_formula", api)(formula, family = family, data = data,
    autocor = autocor, sparse = sparse, cov_ranef = cov_ranef)
  terms <- brms::brmsterms(formula)
  data2 <- get("validate_data2", api)(data2, terms,
    get("get_data2_autocor", api)(formula), get("get_data2_cov_ranef", api)(formula))
  packed_names <- rownames(data)
  data <- get("validate_data", api)(data, terms, data2 = data2,
    knots = knots, drop_unused_levels = drop_unused_levels)
  if (!identical(rownames(data), packed_names)) {
    stop("GP formula processing changed the packed model rows.")
  }
  has_frames <- exists("brmsframe", api, inherits = FALSE)
  predictors <- terms
  if (has_frames) predictors <- get("brmsframe", api)(terms, data)
  nlpar_uses <- lapply(terms$dpars, gp_nlpars, nlpars = terms$nlpars)
  adjusted <- available$prior

  for (component in c(predictors$dpars, predictors$nlpars)) {
    prefix <- get("check_prefix", api)(component)
    matches <- candidates[available$dpar[candidates] == prefix$dpar &
                            available$nlpar[candidates] == prefix$nlpar]
    if (!length(matches)) next
    if (nzchar(prefix$nlpar)) {
      uses <- vapply(nlpar_uses, function(pars) prefix$nlpar %in% pars, logical(1))
      dpars <- names(uses)[uses]
      if (any(!dpars %in% names(rows))) next
      active <- unique(as.integer(unlist(rows[dpars], use.names = FALSE)))
    } else {
      active <- rows[[if (nzchar(prefix$dpar)) prefix$dpar else "mu"]]
    }
    if (is.null(active) || length(active) == nrow(data)) next

    if (has_frames) {
      gp <- component$frame$gp
      gp_data <- component$sdata$gp
    } else {
      gp <- get("tidy_gpef", api)(component, data)
      gp_data <- get("data_gp", api)(component, data, internal = TRUE)
    }
    stem <- get("combine_prefix", api)(component)
    if (nzchar(stem)) stem <- paste0("_", stem)
    for (i in seq_len(nrow(gp))) {
      keys <- gp$sfx2[[i]]
      for (j in seq_len(nrow(keys))) {
        suffix <- paste0(stem, "_", i)
        if (length(gp$cons[[i]])) suffix <- paste0(suffix, "_", j)
        coords <- as.matrix(gp_data[[paste0("Xgp_prior", suffix)]])
        gp_rows <- gp_data[[paste0("Igp", suffix)]]
        if (is.null(gp_rows)) gp_rows <- seq_len(nrow(data))
        in_use <- gp_rows %in% active
        index <- gp_data[[paste0("Jgp", suffix)]]
        if (is.null(index)) index <- seq_along(gp_rows)
        active_coords <- unique(coords[index[in_use], , drop = FALSE])
        if (nrow(active_coords) == nrow(unique(coords))) next
        for (k in seq_len(ncol(keys))) {
          row <- matches[available$coef[matches] == keys[j, k]]
          if (!length(row)) next
          x <- if (gp$iso[i]) active_coords else active_coords[, k, drop = FALSE]
          adjusted[row] <- brms_gp_distance_prior(x)
        }
      }
    }
  }
  adjusted
}

# An auxiliary nonlinear predictor can be shared across components or can
# feed another nonlinear predictor. Use the union of their relevant rows.
gp_nlpars <- function(component, nlpars) {
  used <- component$used_nlpars
  unique(c(used, unlist(lapply(nlpars[used], gp_nlpars, nlpars = nlpars))))
}
