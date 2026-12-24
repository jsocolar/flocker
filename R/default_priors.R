flocker_probability_intercept_prior <- "logistic(0, 1)"
flocker_probability_sd_prior <- "student_t(3, 0, 2.5)"

occupancy_default_priors <- function(output, formula, data, family, metadata,
                                     multi_init, data2, prior, stanvars, threads, ...) {
  available <- flocker_fit_code_util("prior", formula, data = data,
    data2 = data2, family = family, stanvars = stanvars, threads = threads, ...)
  # Use brms' parameter table to find the modeled centered intercepts.
  intercepts <- available$class == "Intercept" & available$nlpar == "" &
    available$dpar %in% c("", "occ", "colo", "ex", "Omega", "autologistic")
  available$prior[intercepts] <- ifelse(
    available$dpar[intercepts] == "autologistic",
    "student_t(3, 3, 2)", flocker_probability_intercept_prior
  )
  # Retain the brms default when it already matches the fixed scale.
  sd_rows <- available$class %in% c("sd", "sds", "sdgp") &
    available$coef == "" & available$group == "" &
    available$prior != flocker_probability_sd_prior
  available$prior[sd_rows] <- flocker_probability_sd_prior
  lscale <- occupancy_lscale_priors(available, formula, data, family,
    metadata, multi_init, data2 = data2, ...)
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
    visits <- diff(unit_offsets)
    unit <- rep.int(seq_along(visits), visits)
    unit_means <- rowsum(as.numeric(data$ff_y), unit, reorder = FALSE)[, 1L] / visits
    location <- log(max(0.7, 2 * mean(unit_means)))
    baseline$prior[!detection & intercept] <- sprintf("normal(%.17g, 2)", location)

    # Apply the brms log-link heuristic to one count summary per unit.
    log_means <- log(ifelse(unit_means == 0, 0.1, unit_means))
    scale <- max(2.5, round(stats::mad(log_means), 1))
    baseline$prior[!detection & !intercept] <- sprintf("student_t(3, 0, %.1f)", scale)
  }

  dispersion <- nmix_dispersion_priors()
  centered <- available$class == "Intercept" & available$nlpar == "" &
    available$dpar %in% names(dispersion)
  dispersion_rows <- available[centered, ]
  dispersion_rows$prior <- vapply(dispersion[dispersion_rows$dpar],
                                 function(x) x$prior, character(1))

  # brms treats mu as an alias for the main parameter when specifying priors.
  if (!is.null(prior)) prior$dpar[prior$dpar == "mu"] <- ""
  apply_flocker_prior_defaults(rbind(baseline, dispersion_rows),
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
    stanvars <- stanvars + brms::stanvar(scode = custom[[dpar]]$code, block = "functions")
  }
  descriptions <- vapply(custom[names(custom) %in% active],
                         function(x) x$description, character(1), USE.NAMES = FALSE)
  list(prior = prior, stanvars = stanvars,
       custom_prior = if (length(descriptions)) descriptions)
}

nmix_dispersion_priors <- function() {
  list(
    shape = list(
      prior = "flocker_log_inv_gamma(0.4, 0.3)",
      description = "inverse-gamma(0.4, 0.3) on baseline shape = exp(Intercept_shape)",
      # Simplify inv_gamma_lpdf(exp(eta) | a, b) + eta to avoid overflow at large eta.
      code = "
real flocker_log_inv_gamma_lpdf(real eta, real a, real b) {
  return a * log(b) - lgamma(a) - a * eta - b * exp(-eta);
}
real flocker_log_inv_gamma_rng(real a, real b) {
  return -log(gamma_rng(a, b));
}"
    ),
    rho = list(
      prior = "flocker_logit_beta(1, 2)",
      description = "triangular(0, 1, 0) on the inverse-logit of the rho intercept",
      # Include the inverse-logit Jacobian in the logit-scale beta density.
      code = "
real flocker_logit_beta_lpdf(real eta, real a, real b) {
  return a * log_inv_logit(eta) + b * log1m_inv_logit(eta) - lbeta(a, b);
}
real flocker_logit_beta_rng(real a, real b) {
  return logit(beta_rng(a, b));
}"
    )
  )
}
