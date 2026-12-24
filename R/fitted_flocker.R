#' Posterior predictive distributions for modeled probabilities
#' 
#' Get expected values of the posterior predictive distribution for the modeled
#' probabilities (occupancy, detection, colonization, extinction, autologistic).
#' 
#' The probabilities returned are conditional probabilities (e.g. detection 
#' conditional on occupancy, colonization conditional on previous 
#' non-occupancy, etc). These probabilities are not conditioned on the 
#' observed histories (e.g. the occupancy probability is not fixed to one 
#' at sites with a detection; it is estimated only based on the covariates).
#' @param flocker_fit A flocker_fit object.
#' @param components a character vector specifying one or more of "occ",
#'     "det", "col", "ex", "auto", and "Omega" for which to obtain fitted values.
#' @param new_data Optional new data at which to evaluate occupancy predictions. 
#'     New data can be passed as a flocker_data object produced by 
#'     \code{make_flocker_data} or as a dataframe with one row per desired
#'     prediction. If `NULL` (the default) expected values are generated for the 
#'     original data as formatted by make_flocker_data.
#' @param summarise if TRUE, return the expected value and upper and lower bound 
#'     of the credible interval, otherwise return posterior draws. 
#' @param CI A vector of length 2 specifying the upper and lower bounds of the 
#'     credible interval.
#' @param draw_ids Vector of indices of the posterior draws to be 
#'     used. If `NULL` (the default) all draws are used in their native order. 
#' @param response Should results be returned on the response or logit scale? 
#'     Defaults to `TRUE`, i.e. response scale. However, the autologistic
#'     parameter is not interpretable as a probability and is always returned
#'     on the logit scale regardless of the value of `response`
#' @param re_formula formula containing group-level effects to be considered in 
#'     the prediction. If `NULL` (default), include all group-level effects; if 
#'     NA, include no group-level effects.
#' @param allow_new_levels allow new levels for random effect terms in `new_data`?
#'     Will error if set to `FALSE` and new levels are provided in `new_data`.
#' @param sample_new_levels If new_data is provided and contains random effect
#'     levels not present in the original data, how should predictions be
#'     handled? Passed directly to `brms::prepare_predictions`, which see.
#' @param unit_level Logical; defaults to FALSE. Relevant only when `new_data`
#'     is not a dataframe (i.e. it is `NULL` or a flocker_data object). If
#'     FALSE, returns in the shape of the observation matrix/array with NAs for
#'     missing visits. If TRUE, returns in the shape of the first visit, without
#'     repeating unit-level values across visits. For multiseason models, this
#'     also returns values for never-visited units that are not part of a
#'     trailing block of never-visited units.
#' @return A list of sets of expected values (one per component). If `new_data` 
#'     is a dataframe, each element contains one row per row of `new_data`.
#'     Otherwise, returns in the shape of the observation matrix/array used 
#'     to format the flocker_data (but see `unit_level` parameter for further
#'     details).
#' @export
#' @examples 
#' \dontrun{
#' fitted_flocker(
#'   example_flocker_model_single, 
#'   summarise = TRUE
#' )
#' }
fitted_flocker <- function(
    flocker_fit, 
    components = c("occ", "det", "col", "ex", "auto", "Omega"),
    new_data = NULL, unit_level = FALSE, 
    summarise = FALSE, CI = c(.05, .95), draw_ids = NULL, 
    response=TRUE, re_formula = NULL, allow_new_levels = FALSE, 
    sample_new_levels = "uncertainty") {
  
  assertthat::assert_that(
    is_flocker_fit(flocker_fit),
    msg = "flocker_fit is corrupt or is not a flocker fit."
  )
  assertthat::assert_that(
    is_one_logical(unit_level),
    msg = "unit_level must be a single logical value"
  )
  draw_ids <- validate_fitted_params(
    flocker_fit, new_data, response, summarise, CI, draw_ids,
    allow_dataframe = TRUE
  )

  predictors <- occupancy_linear_predictors(
    flocker_fit, type_flocker_fit(flocker_fit), new_data, draw_ids,
    allow_new_levels, sample_new_levels, components, re_formula
  )
  data_object <- if (is.null(new_data)) flocker_fit else new_data
  format_occupancy_predictors(
    predictors, data_object, draw_ids, unit_level, response, summarise, CI
  )
}

occupancy_linear_predictors <- function(
    flocker_fit, likelihood_type, new_data, draw_ids, allow_new_levels,
    sample_new_levels, components = params_by_type[[likelihood_type]],
    re_formula = NULL
    ) {
  if ("col" %in% components) components[components == "col"] <- "colo"
  dpars <- c(occ = "occ", colo = "colo", ex = "ex", auto = "autologistic",
             det = "mu", Omega = "Omega")
  dpars <- dpars[names(dpars) %in% intersect(components, params_by_type[[likelihood_type]])]
  assertthat::assert_that(
    length(dpars) > 0L,
    msg = "none of the requested components is relevant to the supplied model type"
  )

  prediction_data <- if (is.null(new_data)) {
    flocker_fit$data
  } else if (is_flocker_data(new_data)) {
    new_data$data
  } else {
    new_data
  }
  if ("Intercept" %in% names(flocker_fit$data) &&
      !"Intercept" %in% names(prediction_data)) prediction_data$Intercept <- 1

  formula <- flocker_fit$formula
  formulas <- c(list(mu = formula$formula), formula$pforms)
  # Preserve the ability to predict selected components with partial covariates.
  predictor_vars <- lapply(formulas[dpars], function(f) all.vars(f[[3L]]))
  req_vars <- unique(as.character(unlist(predictor_vars, use.names = FALSE)))

  # Each component uses the same simulated group-level effects for new levels.
  prep <- brms::prepare_predictions(
    flocker_fit, newdata = prediction_data, draw_ids = draw_ids,
    re_formula = re_formula, allow_new_levels = allow_new_levels,
    sample_new_levels = sample_new_levels, check_response = FALSE, req_vars = req_vars
  )
  predictors <- lapply(dpars, function(dpar) {
    t(brms::posterior_epred(prep, dpar = dpar, nlpar = NULL, sort = FALSE,
                           scale = "linear", summary = FALSE))
  })
  output_names <- names(dpars)
  output_names[output_names == "colo"] <- "col"
  stats::setNames(predictors, paste0("linpred_", output_names))
}

format_occupancy_predictors <- function(
    predictors, data_object, draw_ids, unit_level = FALSE, response = TRUE,
    summarise = FALSE, CI = c(.05, .95)
    ) {
  if (response) {
    probabilities <- names(predictors) != "linpred_auto"
    predictors[probabilities] <- lapply(predictors[probabilities], boot::inv.logit)
  }
  if (summarise) predictors <- lapply(predictors, summarise_fun, CI = CI)

  formatted_data <- !is.data.frame(data_object)
  if (formatted_data) {
    metadata <- get_flocker_metadata(data_object)
    dt <- metadata$type
    gp <- get_positions(data_object, unit_level = unit_level)
    out <- lapply(predictors, reshape_fun, gp = gp)
    dn <- list(
      paste0("site_", seq_len(dim(out[[1]])[1]))
    )
    if(!unit_level) {
      dn <- append(dn, list(paste0("visit_", seq_len(dim(out[[1]])[2]))))
      multi_ind <- 3
    } else {
      multi_ind <- 2
    }
    if(dt == "augmented"){
      dn <- append(dn, list(paste0("species_", seq_len(dim(out[[1]])[multi_ind]))))
    }
    if(dt == "multi"){
      dn <- append(dn, list(paste0("timestep_", seq_len(dim(out[[1]])[multi_ind]))))
    }
  } else {
    out <- predictors
    dn <- list(
      paste0("row_", seq_len(dim(out[[1]])[1]))
    )
  }
  
  if (formatted_data && dt %in% c("single", "multi", "augmented")) {
    original_names <- metadata$original_dimnames
    if (dt %in% c("multi", "augmented") && unit_level) original_names <- original_names[c(1, 3)]
    for (i in seq_along(dn)) {
      if (!is.null(original_names[[i]])) dn[[i]] <- original_names[[i]]
    }
  }

  if(summarise){
    dn <- append(dn, list(c("mean", paste0("Q", c(min(CI)*100, paste0(max(CI)*100))))))
  } else {
    dn <- append(dn, list(paste0("draw_", draw_ids)))
  }
  
  for(i in seq_along(out)){
    dimnames(out[[i]]) <- dn
  }
  attr(out, "unit_level") <- unit_level
  out
}

#' summarize matrix of linear predictors to its mean and CI
#' @param x linpreds
#' @param CI fractional bounds of credible interval between 0 and 1 inclusive
#' @return summary
#' @noRd
summarise_fun <- function(x, CI) {
  out <- data.frame(estimate = matrixStats::rowMeans2(x),
             lwr = matrixStats::rowQuantiles(x, probs = min(CI)), 
             upr = matrixStats::rowQuantiles(x, probs = max(CI)))
  names(out)[2:3] <- paste0("Q", c(min(CI)*100, paste0(max(CI)*100)))
  out
}

#' reshape a matrix of values into a stack of arrays via get_positions
#' @param x input_matrix
#' @param gp output of get_positions
#' @noRd
reshape_fun <- function(x, gp) {
  assertthat::assert_that(is.matrix(x) | is.data.frame(x))
  gp_dim <- dim(gp)
  if(is.null(gp_dim)) {
    gp_dim <- length(gp)
  }
  ai <- list()
  for(i in seq_len(ncol(x))) {
    ai[[i]] <- array(x[,i][gp], dim = gp_dim)
  }
  if(ncol(x) > 1) {
    arr_dim <- length(dim(ai[[1]]))
    return(abind::abind(ai, along = arr_dim + 1))
  } else {
    return(array(ai[[1]], dim = c(dim(ai[[1]]), 1)))
  }
}
