nmix_family_error <- function() {
  stop("nmix() supports 'poisson_binomial', 'poisson_betabinomial', and 'negbin2_binomial'.")
}

#' Fit a single-season N-mixture model
#'
#' Fit Poisson or negative-binomial abundance with binomial or beta-binomial detection.
#' @param f_abund A one-sided formula for log expected abundance. Covariates
#'   must be unit-level covariates supplied to \code{make_nmix_data()}.
#' @param f_det A one-sided formula for logit detection probability. Both unit
#'   and event covariates may be used. Combined \code{brmsformula} objects are
#'   not currently supported.
#' @param data A data object returned by \code{make_nmix_data()}.
#' @param data2 Additional data passed to brms, such as covariance matrices.
#' @param prior A \code{brmsprior} object. Detection uses the main brms
#'   parameter (omit \code{dpar}); abundance uses \code{dpar = "abund"};
#'   beta-binomial concentration uses \code{dpar = "kappa"}.
#'   The NB2 inverse shape uses \code{dpar = "alpha"}; user-supplied brms
#'   priors for this parameter act on its log-link scale.
#' @param threads Must be NULL; threading is not currently supported.
#' @param ... Additional arguments passed to \code{brms::brm()}, or the
#'   corresponding brms function for code, data, or prior inspection.
#' @param family The likelihood family: \code{"poisson_binomial"} (the
#'   default), \code{"poisson_betabinomial"}, or \code{"negbin2_binomial"}.
#'   The latter uses NB2 abundance mixing with binomial detection.
#' @param f_kappa A one-sided formula for log beta-binomial concentration
#'   (log \code{kappa}).
#'   It is used only with \code{family = "poisson_betabinomial"} and defaults
#'   to an intercept-only model. Concentration is parameterized as
#'   \code{kappa = exp(eta)} with detection shapes \code{alpha = p * kappa} and
#'   \code{beta = (1 - p) * kappa}, where \code{p = plogis(f_det)}.
#' @param f_alpha A one-sided formula for log NB2 inverse shape
#'   (\code{alpha = 1 / phi}). It is used only with
#'   \code{family = "negbin2_binomial"} and defaults to an intercept-only model.
#' @param max_terms Maximum number of abundance values summed per unit for the
#'   beta-binomial family. If the requested error bound is not met before this
#'   limit, the likelihood rejects the parameter state. By default this is
#'   100 times the largest observed count in the data, with a minimum of 100.
#' @details Autoregressive terms are not supported.
#'
#'   Detection and beta-binomial \code{kappa} intercepts and group/spline standard
#'   deviations default to \code{student_t(3, 0, 2.5)}, independently of
#'   observed counts. Standard deviations are positive.
#'   NB2 inverse shape \code{alpha} has a half-\emph{t}(3, 0, 1) prior on its
#'   baseline value, favoring the Poisson boundary \code{alpha = 0} while
#'   allowing substantial overdispersion. Its formula uses a log link; slopes
#'   default to \code{normal(0, 1)} and group/spline standard deviations to
#'   \code{student_t(3, 0, 1)}, unless overridden. The formula must
#'   include an intercept; the half-t applies to baseline alpha at centered
#'   covariate values.
#'   Other defaults come from brms; in particular, the abundance intercept has
#'   a flat prior. Supply \code{prior} to override brms priors and inspect them
#'   with \code{get_nmix_prior()}. That helper attaches the transformed alpha
#'   prior description as the \code{flocker_custom_prior} attribute.
#'
#'   The custom families use identity links internally for detection, kappa,
#'   and abundance predictors; NB2 alpha uses a log link. Native brms
#'   linear-predictor output therefore remains on those scales. Use
#'   \code{fitted_nmix()} for
#'   fitted parameters, \code{get_N()} for latent abundance, and
#'   \code{predict_nmix()} for replicated visit counts. Use
#'   \code{log_lik_nmix()} and \code{loo_nmix()} for marginal unit likelihoods
#'   and cross-validation with either family. The beta-binomial likelihood and
#'   its post-processing use adaptive truncation controlled by \code{max_terms}.
#' @return \code{nmix()} returns a \code{brmsfit} with additional class
#'   \code{nmix_fit} and flocker metadata.
#'   The inspection helpers return Stan code, Stan data, or a prior table.
#' @export
#' @examples
#' counts <- rbind(c(2, 3, 0), c(0, 1, NA))
#' nd <- make_nmix_data(counts, quiet = TRUE)
#' get_nmix_prior(~ 1, ~ 1, nd)
#' \dontrun{
#' nmix(~ 1, ~ 1, nd, chains = 4)
#' }
nmix <- function(f_abund, f_det, data, data2 = NULL, prior = NULL,
                 threads = NULL, ..., family = c("poisson_binomial",
                   "poisson_betabinomial", "negbin2_binomial"),
                 f_kappa = ~1, f_alpha = ~1, max_terms = NULL) {
  if (!is.character(family)) {
    nmix_family_error()
  }
  family <- match.arg(family)
  nmix_("model", f_abund, f_det, data, data2, prior, threads,
        family, f_kappa, f_alpha, max_terms, ...)
}

#' @rdname nmix
#' @export
nmix_stancode <- function(f_abund, f_det, data, data2 = NULL, prior = NULL,
                           threads = NULL, ..., family = c("poisson_binomial",
                             "poisson_betabinomial", "negbin2_binomial"),
                           f_kappa = ~1, f_alpha = ~1, max_terms = NULL) {
  if (!is.character(family)) {
    nmix_family_error()
  }
  family <- match.arg(family)
  nmix_("code", f_abund, f_det, data, data2, prior, threads,
        family, f_kappa, f_alpha, max_terms, ...)
}

#' @rdname nmix
#' @export
nmix_standata <- function(f_abund, f_det, data, data2 = NULL, prior = NULL,
                           threads = NULL, ..., family = c("poisson_binomial",
                             "poisson_betabinomial", "negbin2_binomial"),
                           f_kappa = ~1, f_alpha = ~1, max_terms = NULL) {
  if (!is.character(family)) {
    nmix_family_error()
  }
  family <- match.arg(family)
  nmix_("data", f_abund, f_det, data, data2, prior, threads,
        family, f_kappa, f_alpha, max_terms, ...)
}

#' @rdname nmix
#' @export
get_nmix_prior <- function(f_abund, f_det, data, data2 = NULL, prior = NULL,
                            threads = NULL, ..., family = c("poisson_binomial",
                              "poisson_betabinomial", "negbin2_binomial"),
                            f_kappa = ~1, f_alpha = ~1, max_terms = NULL) {
  if (!is.character(family)) {
    nmix_family_error()
  }
  family <- match.arg(family)
  nmix_("prior", f_abund, f_det, data, data2, prior, threads,
        family, f_kappa, f_alpha, max_terms, ...)
}

nmix_ <- function(output, f_abund, f_det, data, data2, prior, threads,
                  family, f_kappa, f_alpha, max_terms, ...) {
  dots <- list(...)
  if (!is.character(family) || length(family) != 1L ||
      !family %in% c("poisson_binomial", "poisson_betabinomial",
                     "negbin2_binomial")) {
    nmix_family_error()
  }
  beta_binomial <- identical(family, "poisson_betabinomial")
  negbin2_binomial <- identical(family, "negbin2_binomial")
  if (!is.null(max_terms) && (length(max_terms) != 1L || is.na(max_terms) ||
      !is.finite(max_terms) || max_terms < 1 || max_terms != floor(max_terms) ||
      max_terms > .Machine$integer.max)) {
    stop("max_terms must be NULL or a positive integer no larger than .Machine$integer.max.")
  }
  if (!beta_binomial && !is.null(max_terms)) {
    stop("max_terms is only used with family = 'poisson_betabinomial'.")
  }
  validate_no_time_series_terms(list(f_abund, f_det, f_kappa, f_alpha, dots$autocor))
  if (!is.null(threads)) {
    stop("Threading is not currently supported for N-mixture models.")
  }
  for (name in c("f_abund", "f_det")) {
    f <- get(name)
    if (!inherits(f, "formula") || length(f) != 2L) {
      stop(name, " must be a one-sided formula beginning with ~.")
    }
  }
  if (beta_binomial &&
      (!inherits(f_kappa, "formula") || length(f_kappa) != 2L)) {
    stop("f_kappa must be a one-sided formula beginning with ~.")
  }
  if (negbin2_binomial &&
      (!inherits(f_alpha, "formula") || length(f_alpha) != 2L)) {
    stop("f_alpha must be a one-sided formula beginning with ~.")
  }
  if (negbin2_binomial && inherits(f_alpha, "formula") &&
      attr(stats::terms(f_alpha), "intercept") != 1L) {
    stop("f_alpha must include an intercept so its default half-t prior is defined.")
  }
  if (!negbin2_binomial && !is.null(f_alpha) &&
      inherits(f_alpha, "formula") && length(all.vars(f_alpha)) > 0L) {
    stop("f_alpha is only used with family = 'negbin2_binomial'.")
  }
  if (!beta_binomial && !is.null(f_kappa) &&
      inherits(f_kappa, "formula") && length(all.vars(f_kappa)) > 0L) {
    stop("f_kappa is only used with family = 'poisson_betabinomial'.")
  }
  if (!is_nmix_data(data)) {
    stop("nmix() requires N-mixture data from make_nmix_data().")
  }
  metadata <- get_flocker_metadata(data)
  validate_packed_schema(data)
  if (!identical(metadata$data_role, "model_data")) {
    stop("Fitting requires model_data; new_data cannot be used for fitting.")
  }
  if (any(!all.vars(f_abund) %in% c("Intercept", metadata$unit_covs, names(data2)))) {
    stop("f_abund may use only unit covariates supplied to make_nmix_data().")
  }
  if (negbin2_binomial &&
      any(!all.vars(f_alpha) %in% c("Intercept", metadata$unit_covs, names(data2)))) {
    stop("f_alpha may use only unit covariates supplied to make_nmix_data().")
  }
  if (any(grepl("^ff_", all.vars(f_det)))) {
    stop("f_det cannot use reserved ff_ columns as predictors.")
  }
  if ("." %in% all.vars(f_det)) {
    stop("List detection covariates explicitly; ~ . would include auxiliary columns.")
  }
  if (beta_binomial && any(grepl("^ff_", all.vars(f_kappa)))) {
    stop("f_kappa cannot use reserved ff_ columns as predictors.")
  }
  if (beta_binomial && "." %in% all.vars(f_kappa)) {
    stop("List kappa covariates explicitly; ~ . would include auxiliary columns.")
  }
  if (negbin2_binomial && any(grepl("^ff_", all.vars(f_alpha)))) {
    stop("f_alpha cannot use reserved ff_ columns as predictors.")
  }
  if (negbin2_binomial && "." %in% all.vars(f_alpha)) {
    stop("List alpha covariates explicitly; ~ . would include auxiliary columns.")
  }
  if (any(c("formula", "family", "stanvars") %in% names(dots))) {
    stop("nmix() supplies formula, family, and stanvars internally.")
  }
  if (!is.null(prior) && !inherits(prior, "brmsprior")) {
    stop("prior must be a brmsprior object.")
  }
  auxiliary <- data$auxiliary
  required <- if (beta_binomial) {
    c("ff_nunit", "ff_unit_offsets", "ff_max_count", "ff_sum_count",
      "ff_log_factorial")
  } else {
    c("ff_nunit", "ff_ncoef", "ff_unit_offsets", "ff_coef_offsets",
      "ff_max_count", "ff_log_factorial", "ff_log_coef", "ff_coef_power")
  }
  if (!is.list(auxiliary) || !all(required %in% names(auxiliary))) {
    stop("Missing N-mixture auxiliary data; recreate data with make_nmix_data().")
  }
  expected_offsets <- c(metadata$unit_start, nrow(data$data) + 1L)
  if (!identical(auxiliary$ff_unit_offsets, expected_offsets)) {
    stop("N-mixture unit offsets do not match the packed rows.")
  }
  if (beta_binomial && is.null(max_terms)) {
    max_count <- max(auxiliary$ff_max_count)
    max_terms <- min(100 * max(1, max_count),
                     .Machine$integer.max - max_count + 1)
  }
  if (beta_binomial && max_terms - 1L >
      .Machine$integer.max - max(auxiliary$ff_max_count)) {
    stop("max_terms plus the largest observed count must fit in a Stan integer.")
  }

  # Construct calls rather than deparsing, preserving each formula's environment.
  det <- set_formula_response(f_det, quote(ff_y))
  abund <- set_formula_response(f_abund, quote(abund))
  stanvars <- NULL
  if (beta_binomial) {
    kappa <- set_formula_response(f_kappa, quote(kappa))
    formula <- brms::bf(det, kappa, abund)
    brms_family <- nmix_poisson_betabinomial()
    stanvars <- nmix_poisson_betabinomial_stanvars(auxiliary, max_terms)
  } else if (negbin2_binomial) {
    alpha <- set_formula_response(f_alpha, quote(alpha))
    formula <- brms::bf(det, alpha, abund)
    brms_family <- nmix_negbin2_binomial()
    stanvars <- nmix_negbin2_binomial_stanvars(auxiliary)
  } else {
    formula <- brms::bf(det, abund)
    brms_family <- nmix_poisson_binomial()
    stanvars <- nmix_poisson_binomial_stanvars(auxiliary)
  }
  available <- brms::get_prior(formula, data = data$data, data2 = data2,
                               family = brms_family, ...)
  # Provisional defaults pending a package-wide prior review. The identity
  # link is internal: count-derived locations/scales are wrong for detection.
  detection <- available[available$dpar == "" & available$nlpar == "" &
                           available$coef == "" & available$group == "" &
                           available$class %in% c("Intercept", "sd", "sds"), ]
  defaults <- NULL
  for (class in detection$class) {
    p <- brms::set_prior("student_t(3, 0, 2.5)", class = class)
    defaults <- if (is.null(defaults)) p else c(defaults, p)
  }
  if (beta_binomial) {
    kappa_priors <- available[available$dpar == "kappa" &
      available$nlpar == "" & available$coef == "" &
      available$group == "" &
      available$class %in% c("Intercept", "sd", "sds"), ]
    for (class in kappa_priors$class) {
      p <- brms::set_prior("student_t(3, 0, 2.5)", class = class,
                           dpar = "kappa")
      defaults <- if (is.null(defaults)) p else c(defaults, p)
    }
  }
  if (negbin2_binomial) {
    alpha_effects <- available[available$dpar == "alpha" &
      available$nlpar == "" & available$class %in% c("b", "sd", "sds"), ]
    if (any(alpha_effects$class == "b")) {
      defaults <- if (is.null(defaults)) {
        brms::set_prior("normal(0, 1)", class = "b", dpar = "alpha")
      } else c(defaults,
        brms::set_prior("normal(0, 1)", class = "b", dpar = "alpha"))
    }
    sd_effects <- alpha_effects[alpha_effects$class %in% c("sd", "sds"),
      c("class", "group"), drop = FALSE]
    class(sd_effects) <- "data.frame"
    sd_effects <- unique(sd_effects)
    for (i in seq_len(nrow(sd_effects))) {
      prior_args <- list(prior = "student_t(3, 0, 1)",
        class = sd_effects$class[i], dpar = "alpha")
      if (nzchar(sd_effects$group[i])) prior_args$group <- sd_effects$group[i]
      p <- do.call(brms::set_prior, prior_args)
      defaults <- if (is.null(defaults)) p else c(defaults, p)
    }
    # A half-t prior on alpha is specified on the response scale. Since alpha
    # has a log link, add the change-of-variables term for the baseline.
    alpha_prior <- if (is.null(prior)) prior else
      prior[prior$dpar == "alpha" & prior$class == "Intercept", , drop = FALSE]
    if (is.null(alpha_prior) || nrow(alpha_prior) == 0L) {
      defaults <- if (is.null(defaults)) {
        brms::set_prior("", class = "Intercept", dpar = "alpha")
      } else c(defaults,
        brms::set_prior("", class = "Intercept", dpar = "alpha"))
      stanvars <- stanvars + brms::stanvar(
        scode = "target += student_t_lpdf(exp(Intercept_alpha) | 3, 0, 1) + Intercept_alpha + log(2);",
        block = "model")
    }
  }
  # brms treats mu as an alias for the main parameter when specifying priors.
  if (!is.null(prior)) prior$dpar[prior$dpar == "mu"] <- ""
  prior <- if (is.null(defaults)) prior else if (is.null(prior)) defaults else
    c(defaults, prior, replace = TRUE)
  args <- c(list(f_use = formula, data = data$data, data2 = data2,
                 family = brms_family, stanvars = stanvars, prior = prior), dots)

  # Formula transformations can create missing values even in validated inputs.
  # brms must not silently remove visits and invalidate the auxiliary offsets.
  standata <- do.call(flocker_fit_code_util, c(list(output = "data"), args))
  if (standata$N != nrow(data$data) ||
      !identical(as.integer(standata$Y), data$data$ff_y)) {
    stop("Formula processing changed the packed visits. Check for missing or invalid predictor values.")
  }
  if (output == "data") return(standata)
  if (output == "prior") {
    out <- brms::validate_prior(prior, formula, data = data$data, data2 = data2,
                                family = brms_family, ...)
    if (negbin2_binomial && (is.null(alpha_prior) || nrow(alpha_prior) == 0L)) {
      attr(out, "flocker_custom_prior") <-
        "half-t(3, 0, 1) on baseline alpha = exp(Intercept_alpha)"
    }
    return(out)
  }
  out <- do.call(flocker_fit_code_util, c(list(output = output), args))
  if (output == "model") {
    class(out) <- c(class(out), "nmix_fit")
    attr(out, "flocker_metadata") <- metadata
    attr(out, "data_type") <- metadata$type
    attr(out, "flocker_version") <- flocker_version()
    attr(out, "flocker_nmix_family") <- family
  }
  out
}
