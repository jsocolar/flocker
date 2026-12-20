#' Simulate single-season Poisson or NB2 N-mixture data
#'
#' Simulate independent closure units with Poisson or NB2 abundance and either binomial
#' or beta-binomial visit counts. One unit covariate affects abundance and
#' detection; one visit covariate affects detection and, for beta-binomial
#' simulation, overdispersion. Group effects are not included.
#' @param n_pt Positive integer number of closure units.
#' @param n_rep Positive integer maximum number of visits per unit.
#' @param params Named numeric vector with coefficients \code{abund_intercept},
#'   \code{abund_slope_unit}, \code{det_intercept}, \code{det_slope_unit}, and
#'   \code{det_slope_visit}. For beta-binomial detection, also
#'   supply \code{rho_intercept}, \code{rho_slope_unit}, and
#'   \code{rho_slope_visit}. These are coefficients for logit overdispersion
#'   \code{rho = 1 / (1 + kappa)}. For NB2 abundance, also supply \code{alpha_intercept}
#'   and \code{alpha_slope_unit}; these are coefficients for log inverse
#'   shape. Abundance uses a log link, detection mean and beta-binomial rho use
#'   logit links, and alpha uses a log link. Defaults are fixed coefficients, not draws from
#'   the fitting priors. If omitted, abundance intercept is \code{log(5)},
#'   abundance slope is 0.3, detection intercept is 0, detection slopes are 0.3,
#'   beta-binomial rho is \code{logit(1/11)} with zero slopes (equivalent to
#'   concentration 10), and NB2
#'   inverse shape is \code{log(0.2)} with zero slope.
#' @param covariates Optional list containing \code{uc1}, a numeric vector of
#'   length \code{n_pt}, and/or \code{ec1}, a numeric matrix with \code{n_pt} rows
#'   and \code{n_rep} columns. Omitted covariates are independent standard normals.
#' @param ragged_rep If TRUE, sample each unit's number of visits uniformly from
#'   1 through \code{n_rep}; trailing unvisited counts and event covariates are NA.
#' @param seed Random seed; NULL uses and updates the current RNG state. A supplied
#'   seed leaves the caller's RNG state unchanged.
#' @param family \code{"poisson_binomial"} (the default),
#'   \code{"poisson_betabinomial"}, \code{"negbin2_binomial"}, or
#'   \code{"negbin2_betabinomial"}. For the
#'   beta-binomial family, each visit's detection
#'   probability is independently drawn from a beta distribution with mean given
#'   by the detection formula and overdispersion \code{rho}. For NB2, abundance
#'   follows a negative-binomial distribution with mean \code{lambda} and
#'   inverse shape \code{alpha}.
#' @return A list with \code{obs}, \code{unit_covs}, and \code{event_covs} ready
#'   for \code{make_nmix_data()}, plus realized \code{abundance}, expected
#'   abundance \code{lambda}, visit detection probabilities \code{detection},
#'   detection means \code{detection_mean}, beta-binomial overdispersion
#'   \code{rho} (NULL for other families), NB2 inverse shapes
#'   \code{alpha} (NULL for other families), coefficients \code{params}, and
#'   complete generated \code{covariates}. For beta-binomial simulation,
#'   \code{detection} contains the realized visit-specific beta draws;
#'   \code{detection_mean} contains their formula-based means.
#' @export
#' @examples
#' sim <- simulate_nmix_data(n_pt = 20, ragged_rep = TRUE)
#' data <- make_nmix_data(sim$obs, sim$unit_covs, sim$event_covs, quiet = TRUE)
simulate_nmix_data <- function(n_pt = 200, n_rep = 3,
    params = NULL, covariates = NULL, ragged_rep = FALSE, seed = 1,
    family = c("poisson_binomial", "poisson_betabinomial", "negbin2_binomial",
               "negbin2_betabinomial")) {
  for (name in c("n_pt", "n_rep")) {
    value <- get(name)
    if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
        !is.finite(value) || value < 1 || value != floor(value) || value > .Machine$integer.max) {
      stop(name, " must be a positive integer.")
    }
  }
  family_choices <- c("poisson_binomial", "poisson_betabinomial", "negbin2_binomial",
                      "negbin2_betabinomial")
  if (!is.character(family)) {
    stop("family must be one of the supported N-mixture families.")
  }
  family <- tryCatch(match.arg(family, family_choices), error = function(e) {
    stop("family must be one of the supported N-mixture families.",
         call. = FALSE)
  })
  beta_binomial <- family %in% c("poisson_betabinomial", "negbin2_betabinomial")
  negbin2_binomial <- family %in% c("negbin2_binomial", "negbin2_betabinomial")
  required <- c("abund_intercept", "abund_slope_unit", "det_intercept",
                "det_slope_unit", "det_slope_visit",
                if (beta_binomial) c("rho_intercept", "rho_slope_unit",
                                     "rho_slope_visit"),
                if (negbin2_binomial) c("alpha_intercept", "alpha_slope_unit"))
  if (is.null(params)) {
    params <- c(abund_intercept = log(5), abund_slope_unit = .3,
                det_intercept = 0, det_slope_unit = .3, det_slope_visit = .3)
    if (beta_binomial) {
      params <- c(params, rho_intercept = stats::qlogis(1 / 11),
                  rho_slope_unit = 0, rho_slope_visit = 0)
    }
    if (negbin2_binomial) {
      params <- c(params, alpha_intercept = log(.2), alpha_slope_unit = 0)
    }
  }
  if (!is.numeric(params) || length(params) != length(required) ||
      anyDuplicated(names(params)) || !setequal(names(params), required) ||
      any(!is.finite(params))) {
    stop("params must supply the required named finite coefficients for family = '",
         family, "'.")
  }
  if (!is_one_logical(ragged_rep)) stop("ragged_rep must be TRUE or FALSE.")
  if (!is.null(covariates) && (!is.list(covariates) ||
      (length(covariates) && (is.null(names(covariates)) ||
       anyNA(names(covariates)) || anyDuplicated(names(covariates)) ||
       any(!names(covariates) %in% c("uc1", "ec1")))))) {
    stop("covariates must be a named list containing uc1 and/or ec1.")
  }
  if (!is.null(covariates$uc1) && (!is.numeric(covariates$uc1) ||
      !is.null(dim(covariates$uc1)) || length(covariates$uc1) != n_pt ||
      any(!is.finite(covariates$uc1)))) stop("uc1 must be a finite numeric vector of length n_pt.")
  if (!is.null(covariates$ec1) && (!is.numeric(covariates$ec1) ||
      !is.matrix(covariates$ec1) || !identical(dim(covariates$ec1), as.integer(c(n_pt, n_rep))) ||
      any(!is.finite(covariates$ec1)))) stop("ec1 must be a finite numeric n_pt by n_rep matrix.")
  simulate <- function() {
    uc1 <- covariates$uc1
    if (is.null(uc1)) uc1 <- stats::rnorm(n_pt)
    ec1 <- covariates$ec1
    if (is.null(ec1)) ec1 <- matrix(stats::rnorm(n_pt * n_rep), n_pt, n_rep)
    units <- paste0("unit_", seq_len(n_pt))
    visits <- paste0("visit_", seq_len(n_rep))
    dimnames(ec1) <- list(units, visits)
    lambda <- exp(params[["abund_intercept"]] + params[["abund_slope_unit"]] * uc1)
    if (any(!is.finite(lambda))) stop("Abundance means must be finite; reduce coefficients or covariate magnitudes.")
    alpha <- NULL
    if (negbin2_binomial) {
      alpha <- exp(params[["alpha_intercept"]] +
                     params[["alpha_slope_unit"]] * uc1)
      if (any(!is.finite(alpha) | alpha <= 0)) {
        stop("NB2 inverse shapes must be finite and positive; reduce coefficients or covariate magnitudes.")
      }
      abundance <- vapply(seq_len(n_pt), function(i) {
        if (alpha[i] < 1e-8) stats::rpois(1L, lambda[i]) else
          stats::rnbinom(1L, size = 1 / alpha[i], mu = lambda[i])
      }, numeric(1))
    } else {
      abundance <- stats::rpois(n_pt, lambda)
    }
    detection_mean <- stats::plogis(params[["det_intercept"]] +
      params[["det_slope_unit"]] * uc1 + params[["det_slope_visit"]] * ec1)
    rho <- NULL
    if (beta_binomial) {
      rho_lp <- params[["rho_intercept"]] +
        params[["rho_slope_unit"]] * uc1 +
        params[["rho_slope_visit"]] * ec1
      rho <- stats::plogis(rho_lp)
      if (any(!is.finite(rho) | rho <= 0 | rho >= 1)) {
        stop("Beta-binomial rho values must be finite and strictly between zero and one; reduce coefficients or covariate magnitudes.")
      }
      kappa <- exp(-rho_lp)
      shape_a <- detection_mean * kappa
      shape_b <- (1 - detection_mean) * kappa
      if (any(!is.finite(shape_a) | shape_a <= 0 |
              !is.finite(shape_b) | shape_b <= 0)) {
        stop("Beta-binomial shapes must be finite and positive; reduce coefficient or covariate magnitudes.")
      }
      detection <- matrix(stats::rbeta(n_pt * n_rep,
        shape1 = as.vector(shape_a), shape2 = as.vector(shape_b)), n_pt, n_rep,
        dimnames = list(units, visits))
    } else {
      detection <- detection_mean
    }
    obs <- matrix(stats::rbinom(n_pt * n_rep, rep(abundance, n_rep), detection),
                   n_pt, n_rep, dimnames = list(units, visits))
    event <- ec1
    alpha_matrix <- if (negbin2_binomial) matrix(rep(alpha, n_rep), n_pt, n_rep,
      dimnames = list(units, visits)) else NULL
    if (ragged_rep) {
      n_visit <- sample.int(n_rep, n_pt, replace = TRUE)
      missing <- col(obs) > n_visit
      obs[missing] <- event[missing] <- detection[missing] <-
        detection_mean[missing] <- NA_real_
      if (beta_binomial) rho[missing] <- NA_real_
      if (negbin2_binomial) alpha_matrix[missing] <- NA_real_
    }
    names(abundance) <- names(lambda) <- units
    list(obs = obs, unit_covs = data.frame(uc1 = uc1, row.names = units),
         event_covs = list(ec1 = event), abundance = abundance, lambda = lambda,
         detection = detection, detection_mean = detection_mean, rho = rho,
         alpha = alpha_matrix,
         params = params, family = family,
         covariates = list(uc1 = uc1, ec1 = ec1))
  }
  if (is.null(seed)) simulate() else withr::with_seed(seed, simulate())
}
