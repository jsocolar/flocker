#' Fitted abundance and detection parameters
#'
#' Extract abundance, detection, beta-binomial concentration, and NB2 inverse
#' shape parameters from a fitted N-mixture model.
#' @param nmix_fit A fitted model returned by \code{nmix()}.
#' @param components Components to return: \code{"abund"} and/or
#'   \code{"det"}; beta-binomial fits also support \code{"kappa"}, and
#'   NB2 fits support \code{"alpha"}.
#' @param new_data Optional formatted data from \code{make_nmix_data()}.
#'   Both model data and data made with \code{newdata_checks = TRUE} are accepted.
#'   If NULL, use the fitted data.
#' @param response Return abundance, detection probability, kappa, and alpha on
#'   their natural scales (TRUE), or their linear predictors (FALSE). For NB2,
#'   the natural-scale component is inverse shape \code{alpha}; its predictor
#'   is \code{log(alpha)}.
#' @param summarise Return posterior means and credible interval bounds instead
#'   of individual draws.
#' @param CI Two probabilities defining the credible interval.
#' @param draw_ids Optional indices of posterior draws to use.
#' @param re_formula Group-level effects to include; NULL includes all effects,
#'   and NA excludes them.
#' @param allow_new_levels Allow new group levels in \code{new_data}.
#' @param sample_new_levels How to sample effects for new group levels; passed
#'   to \code{brms::prepare_predictions()}.
#' @return A named list. \code{abund} is a unit-by-draw matrix; \code{det}
#'   and, for beta-binomial fits, \code{kappa} are unit-by-visit-by-draw
#'   arrays; for NB2 fits, \code{alpha} is unit-by-draw. Missing visits remain
#'   NA in visit-level components. With
#'   \code{summarise = TRUE}, the final dimension instead contains \code{mean} and
#'   the requested quantiles. Original unit and visit names are preserved, and
#'   singleton dimensions are retained. These are fitted parameters, not draws
#'   of latent abundance or predicted counts.
#' @export
fitted_nmix <- function(nmix_fit, components = c("abund", "det"),
                         new_data = NULL, response = TRUE, summarise = FALSE,
                         CI = c(0.05, 0.95), draw_ids = NULL,
                         re_formula = NULL, allow_new_levels = FALSE,
                         sample_new_levels = "uncertainty") {
  if (!is_nmix_fit(nmix_fit)) {
    stop("nmix_fit must be a fitted model returned by nmix().")
  }
  beta_binomial <- identical(attr(nmix_fit, "flocker_nmix_family"),
                             "poisson_betabinomial")
  negbin2 <- identical(attr(nmix_fit, "flocker_nmix_family"),
                       "negbin2_binomial")
  available_components <- c("abund", "det", if (beta_binomial) "kappa",
                            if (negbin2) "alpha")
  if (missing(components) && (beta_binomial || negbin2)) components <- available_components
  components <- match.arg(components, available_components, several.ok = TRUE)
  draw_ids <- validate_fitted_params(
    nmix_fit, new_data, response, summarise, CI, draw_ids
  )
  object <- if (is.null(new_data)) nmix_fit else new_data
  metadata <- get_flocker_metadata(object)
  prediction_data <- object$data
  if ("Intercept" %in% names(nmix_fit$data) &&
      !"Intercept" %in% names(prediction_data)) prediction_data$Intercept <- 1

  # Prepare once so correlated effects for new levels are sampled jointly
  # across both distributional parameters.
  prep <- brms::prepare_predictions(
    nmix_fit, newdata = prediction_data, draw_ids = draw_ids,
    re_formula = re_formula, allow_new_levels = allow_new_levels,
    sample_new_levels = sample_new_levels, check_response = FALSE
  )
  out <- lapply(components, function(component) {
    dpar <- switch(component, abund = "abund", det = "mu", kappa = "kappa",
                   alpha = "alpha")
    lp <- t(brms::posterior_epred(prep, dpar = dpar, nlpar = NULL,
                                  sort = FALSE, scale = "linear", summary = FALSE))
    format_nmix_fitted(lp, component, metadata, response, summarise, CI, draw_ids)
  })
  stats::setNames(out, components)
}

# Reconstruct each component at its intrinsic ecological level.
format_nmix_fitted <- function(lp, component, metadata, response, summarise, CI,
                                draw_ids) {
  if (response) {
    lp <- switch(component, abund = exp(lp), det = stats::plogis(lp),
                 kappa = exp(lp), alpha = exp(lp))
  }
  values <- if (summarise) as.matrix(summarise_fun(lp, CI)) else lp
  unit_names <- metadata$original_dimnames[[1L]]
  if (is.null(unit_names)) unit_names <- paste0("site_", seq_len(metadata$original_dim[1L]))
  dn <- list(unit_names)
  if (component %in% c("abund", "alpha")) {
    positions <- metadata$unit_start
  } else {
    positions <- metadata$original_to_packed
    visit_names <- metadata$original_dimnames[[2L]]
    if (is.null(visit_names)) visit_names <- paste0("visit_", seq_len(metadata$original_dim[2L]))
    dn <- c(dn, list(visit_names))
  }
  labels <- if (summarise) c("mean", paste0("Q", 100 * CI)) else paste0("draw_", draw_ids)
  out <- reshape_fun(values, positions)
  dimnames(out) <- c(dn, list(labels))
  out
}
