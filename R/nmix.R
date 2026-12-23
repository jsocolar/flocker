nmix_family_error <- function() {
  stop("nmix() supports 'poisson_binomial', 'poisson_betabinomial', 'negbin2_binomial', and 'negbin2_betabinomial'.")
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
#'   beta-binomial overdispersion uses \code{dpar = "rho"}. User-supplied
#'   priors for \code{rho} act on its logit predictor.
#'   The NB2 inverse shape uses \code{dpar = "alpha"}; user-supplied brms
#'   priors for this parameter act on its log-link scale.
#' @param threads Must be NULL; threading is not currently supported.
#' @param ... Additional arguments passed to \code{brms::brm()}, or the
#'   corresponding brms function for code, data, or prior inspection.
#' @param family The likelihood family: \code{"poisson_binomial"} (the
#'   default), \code{"poisson_betabinomial"}, \code{"negbin2_binomial"}, or
#'   \code{"negbin2_betabinomial"}.
#' @param f_rho An optional one-sided formula for the logit of beta-binomial
#'   overdispersion \code{rho = 1 / (1 + kappa)}. It is used only with
#'   a beta-binomial detection family and defaults to an intercept-only
#'   model. When omitted, baseline rho gets a triangular prior; when supplied,
#'   brms regression prior defaults apply. Detection shapes are
#'   \code{alpha = p * (1 - rho) / rho} and
#'   \code{beta = (1 - p) * (1 - rho) / rho}, where
#'   \code{p = plogis(f_det)}.
#' @param f_alpha A one-sided formula for log NB2 inverse shape
#'   (\code{alpha = 1 / phi}). It is used only with
#'   an NB2 abundance family and defaults to an intercept-only model.
#' @param max_terms Maximum number of abundance values summed per unit for the
#'   beta-binomial detection families. If the requested error bound is not met before this
#'   limit, the likelihood rejects the parameter state. By default this is
#'   100 times the largest observed count in the data, with a minimum of 100.
#'   For NB2 abundance the multiplier and minimum are 1000 to accommodate
#'   its longer tails.
#' @details Autoregressive terms are not supported.
#'
#'   The centered detection intercept defaults to \code{logistic(0, 1)}
#'   on the logit scale. Detection group, spline, and Gaussian-process
#'   standard deviations default to a half-Student-t with 3 degrees of
#'   freedom and scale 2.5, as in brms logistic regression. For the
#'   beta-binomial family, the omitted \code{f_rho} formula gives baseline
#'   \code{rho} a triangular prior on (0, 1), with mode at zero and density
#'   \code{2 * (1 - rho)}. If \code{f_rho} is supplied, its intercept,
#'   coefficients, and group/spline standard deviations use brms defaults.
#'   Standard deviations are positive.
#'   NB2 inverse shape \code{alpha} has a half-\emph{t}(3, 0, 1) prior on its
#'   baseline value, favoring the Poisson boundary \code{alpha = 0} while
#'   allowing substantial overdispersion. Its formula uses a log link. Slopes
#'   and group/spline standard deviations use brms defaults unless overridden.
#'   The formula must
#'   include an intercept; the half-t applies to baseline alpha at centered
#'   covariate values.
#'   The centered abundance intercept has a normal prior on the log scale
#'   with standard deviation 2 and location equal to the log of the larger
#'   of 0.7 and twice the mean observed count. The count mean weights each
#'   observed visit by the inverse of its unit's number of observed visits,
#'   so each closure unit contributes equally. This gives baseline mean
#'   abundance a lognormal prior at centered covariate values, with any
#'   offsets and group-level deviations set to zero.
#'   Abundance group, spline, and Gaussian-process standard deviations
#'   use the brms log-link scale rule on the mean observed count in each
#'   closure unit. Their prior is half-Student-t with 3 degrees of freedom
#'   and scale given by the median absolute deviation of the log unit means,
#'   rounded to one decimal place with a lower bound of 2.5. Zero means are
#'   replaced by 0.1 before taking the log for this calculation.
#'   Supply \code{prior} to override defaults and inspect them with
#'   \code{get_nmix_prior()}. That helper attaches descriptions of the
#'   custom rho and alpha baseline priors as the \code{flocker_custom_prior}
#'   attribute.
#'
#'   The custom families use identity links internally for detection, logit-rho,
#'   and abundance predictors. NB2 alpha uses a log link, with the combined
#'   beta-binomial family transforming it inside the likelihood. Native brms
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
                   "poisson_betabinomial", "negbin2_binomial", "negbin2_betabinomial"),
                 f_rho = ~1, f_alpha = ~1, max_terms = NULL) {
  if (!is.character(family)) {
    nmix_family_error()
  }
  family <- match.arg(family)
  default_rho_prior <- missing(f_rho)
  nmix_("model", f_abund, f_det, data, data2, prior, threads,
        family, f_rho, f_alpha, max_terms,
        default_rho_prior = default_rho_prior, ...)
}

#' @rdname nmix
#' @export
nmix_stancode <- function(f_abund, f_det, data, data2 = NULL, prior = NULL,
                           threads = NULL, ..., family = c("poisson_binomial",
                             "poisson_betabinomial", "negbin2_binomial", "negbin2_betabinomial"),
                           f_rho = ~1, f_alpha = ~1, max_terms = NULL) {
  if (!is.character(family)) {
    nmix_family_error()
  }
  family <- match.arg(family)
  default_rho_prior <- missing(f_rho)
  nmix_("code", f_abund, f_det, data, data2, prior, threads,
        family, f_rho, f_alpha, max_terms,
        default_rho_prior = default_rho_prior, ...)
}

#' @rdname nmix
#' @export
nmix_standata <- function(f_abund, f_det, data, data2 = NULL, prior = NULL,
                           threads = NULL, ..., family = c("poisson_binomial",
                             "poisson_betabinomial", "negbin2_binomial", "negbin2_betabinomial"),
                           f_rho = ~1, f_alpha = ~1, max_terms = NULL) {
  if (!is.character(family)) {
    nmix_family_error()
  }
  family <- match.arg(family)
  default_rho_prior <- missing(f_rho)
  nmix_("data", f_abund, f_det, data, data2, prior, threads,
        family, f_rho, f_alpha, max_terms,
        default_rho_prior = default_rho_prior, ...)
}

#' @rdname nmix
#' @export
get_nmix_prior <- function(f_abund, f_det, data, data2 = NULL, prior = NULL,
                            threads = NULL, ..., family = c("poisson_binomial",
                              "poisson_betabinomial", "negbin2_binomial", "negbin2_betabinomial"),
                            f_rho = ~1, f_alpha = ~1, max_terms = NULL) {
  if (!is.character(family)) {
    nmix_family_error()
  }
  family <- match.arg(family)
  default_rho_prior <- missing(f_rho)
  nmix_("prior", f_abund, f_det, data, data2, prior, threads,
        family, f_rho, f_alpha, max_terms,
        default_rho_prior = default_rho_prior, ...)
}

nmix_ <- function(output, f_abund, f_det, data, data2, prior, threads,
                  family, f_rho, f_alpha, max_terms,
                  default_rho_prior, ...) {
  dots <- list(...)
  if (!is.character(family) || length(family) != 1L ||
      !family %in% c("poisson_binomial", "poisson_betabinomial",
                     "negbin2_binomial", "negbin2_betabinomial")) {
    nmix_family_error()
  }
  beta_binomial <- family %in% c("poisson_betabinomial", "negbin2_betabinomial")
  negbin2_binomial <- family %in% c("negbin2_binomial", "negbin2_betabinomial")
  if (!is.null(max_terms) && (length(max_terms) != 1L || is.na(max_terms) ||
      !is.finite(max_terms) || max_terms < 1 || max_terms != floor(max_terms) ||
      max_terms > .Machine$integer.max)) {
    stop("max_terms must be NULL or a positive integer no larger than .Machine$integer.max.")
  }
  if (!beta_binomial && !is.null(max_terms)) {
    stop("max_terms is only used with beta-binomial detection families.")
  }
  validate_no_time_series_terms(list(f_abund, f_det, f_rho, f_alpha, dots$autocor))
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
      (!inherits(f_rho, "formula") || length(f_rho) != 2L)) {
    stop("f_rho must be a one-sided formula beginning with ~.")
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
    stop("f_alpha is only used with NB2 abundance families.")
  }
  if (!beta_binomial && !is.null(f_rho) &&
      inherits(f_rho, "formula") && length(all.vars(f_rho)) > 0L) {
    stop("f_rho is only used with beta-binomial detection families.")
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
  if (beta_binomial && any(grepl("^ff_", all.vars(f_rho)))) {
    stop("f_rho cannot use reserved ff_ columns as predictors.")
  }
  if (beta_binomial && "." %in% all.vars(f_rho)) {
    stop("List rho covariates explicitly; ~ . would include auxiliary columns.")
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
    multiplier <- if (negbin2_binomial) 1000 else 100
    max_terms <- min(multiplier * max(1, max_count),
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
    rho <- set_formula_response(f_rho, quote(rho))
    if (negbin2_binomial) {
      alpha <- set_formula_response(f_alpha, quote(alpha))
      formula <- brms::bf(det, rho, alpha, abund)
      brms_family <- nmix_negbin2_betabinomial()
    } else {
      formula <- brms::bf(det, rho, abund)
      brms_family <- nmix_poisson_betabinomial()
    }
    stanvars <- nmix_betabinomial_stanvars(auxiliary, max_terms,
      nb2 = negbin2_binomial)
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
  selected <- available$dpar %in% c("", "abund") & available$nlpar == "" &
    available$coef == "" & available$group == "" &
    available$class %in% c("Intercept", "sd", "sds", "sdgp")
  baseline <- available[selected, ]
  detection <- baseline$dpar == ""
  intercept <- baseline$class == "Intercept"
  # Match the brms logistic-regression scale for detection SDs.
  baseline$prior[detection & intercept] <- "logistic(0, 1)"
  baseline$prior[detection & !intercept] <- "student_t(3, 0, 2.5)"
  if (any(!detection)) {
    visits <- diff(auxiliary$ff_unit_offsets)
    unit <- rep.int(seq_along(visits), visits)
    unit_means <- rowsum(as.numeric(data$data$ff_y), unit, reorder = FALSE)[, 1L] / visits
    location <- log(max(0.7, 2 * mean(unit_means)))
    baseline$prior[!detection & intercept] <- sprintf("normal(%.17g, 2)", location)

    # Apply the brms log-link heuristic to one count summary per unit.
    log_means <- log(ifelse(unit_means == 0, 0.1, unit_means))
    scale <- max(2.5, round(stats::mad(log_means), 1))
    baseline$prior[!detection & !intercept] <- sprintf("student_t(3, 0, %.1f)", scale)
  }
  defaults <- NULL
  if (nrow(baseline)) {
    defaults <- brms::set_prior(baseline$prior, class = baseline$class,
                               dpar = baseline$dpar)
  }
  if (beta_binomial) {
    rho_intercept_prior <- if (is.null(prior)) prior else
      prior[prior$dpar == "rho" & prior$class == "Intercept", , drop = FALSE]
    if (default_rho_prior &&
        (is.null(rho_intercept_prior) || nrow(rho_intercept_prior) == 0L)) {
      empty_rho_prior <- brms::set_prior("", class = "Intercept", dpar = "rho")
      defaults <- if (is.null(defaults)) empty_rho_prior else
        c(defaults, empty_rho_prior)
      # Triangular(0, 1, 0) on rho = inv_logit(Intercept_rho), including
      # the change of variables from the unconstrained intercept.
      stanvars <- stanvars + brms::stanvar(
        scode = paste0(
          "target += log(2) + log_inv_logit(Intercept_rho) + ",
          "2 * log1m_inv_logit(Intercept_rho);"),
        block = "model")
    }
  }
  if (negbin2_binomial) {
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
    custom_priors <- character()
    if (negbin2_binomial && (is.null(alpha_prior) || nrow(alpha_prior) == 0L)) {
      custom_priors <- c(custom_priors,
        "half-t(3, 0, 1) on baseline alpha = exp(Intercept_alpha)")
    }
    if (beta_binomial && default_rho_prior &&
        (is.null(rho_intercept_prior) || nrow(rho_intercept_prior) == 0L)) {
      custom_priors <- c(custom_priors,
        "triangular(0, 1, 0) on baseline rho = inv_logit(Intercept_rho)")
    }
    if (length(custom_priors)) attr(out, "flocker_custom_prior") <- custom_priors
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
