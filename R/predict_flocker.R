#' Get posterior predictions from a flocker model
#' @param flocker_fit A `flocker_fit` object
#' @param draw_ids Vector of indices of the posterior draws to be 
#'     used. If `NULL` (the default) all draws are used in their native order.
#' @param history_condition With `TRUE`, condition occupancy states directly
#'     on the observed detection histories. With `FALSE` (the default), draw
#'     states from the modeled probabilities. For two-level single-season and
#'     augmented models, `"level2"` conditions group presence on the full
#'     fitted histories and predicts fresh unit occupancy given group presence.
#'     The fitted `level2_group` column name is an alias for generic two-level
#'     models, and `"species"` is an alias for augmented models. See
#'     \code{\link{get_Z}()}.
#' @param new_data Optional new data at which to predict. If `NULL`, predictions
#'     are given at the data points used for model fitting. Otherwise, must
#'     be a flocker_data object produced by `make_flocker_data`.
#'     With `obs = NULL`, specify prediction visits via event covariates or
#'     `n_visits` and use `FALSE` or, for the supported models, `"level2"`.
#'     In `"level2"` mode, any observations in `new_data` determine the
#'     prediction layout only. Detections are simulated using the prediction
#'     detection covariates.
#' @param mixed With `FALSE` (the default), predictions for existing levels
#'     use their fitted posterior effects. Use `TRUE` for a mixed predictive
#'     check that draws fresh random effects for every grouping level from the
#'     fitted hyperparameters. This works with the original data or with
#'     `new_data`. Rows with the same grouping label still share an effect, so
#'     you can reuse the labels when replicating a survey design.
#'     Set `history_condition = FALSE`, `allow_new_levels = TRUE`, and
#'     `sample_new_levels = "gaussian"`. Mixed predictive checks are unavailable
#'     for grouping terms with specified covariance structures, such as
#'     phylogenetic random effects.
#' @param allow_new_levels Allow new levels for random effects? To draw fresh
#'     effects only for specific groups in `new_data`, give those groups new
#'     labels and set `allow_new_levels = TRUE`. Keep `mixed = FALSE` to use
#'     the fitted effects for any existing labels.
#' @param sample_new_levels How to sample effects for new levels.
#'     `"uncertainty"` (the default) uses posterior draws from randomly chosen
#'     existing levels. Use `"gaussian"` to draw fresh effects from the
#'     distribution given the fitted hyperparameters. Passed directly to
#'     code{brms::prepare_predictions()}.
#' @return An array of posterior predictions in the same shape as the
#'     observations passed to `make_flocker_data()` with posterior iterations
#'     stacked along the final dimension. For single-season rep-constant
#'     models, entries beyond each unit's number of visits are `NA`.
#' @export
#' @examples 
#' \dontrun{
#' unconditioned_preds <- predict_flocker(example_flocker_model_single)
#' conditioned_preds <- predict_flocker(
#'  example_flocker_model_single, 
#'  history_condition = TRUE
#' )
#' }
predict_flocker <- function(flocker_fit, draw_ids = NULL,  
                            history_condition = FALSE, 
                            new_data = NULL,
                            mixed = FALSE, 
                            allow_new_levels = FALSE,
                            sample_new_levels = "uncertainty") {
  validate_postprocessing_data(flocker_fit, new_data)
  assertthat::assert_that(
    is_one_logical(mixed),
    msg = "`mixed` must be a single logical"
  )
  
  assertthat::assert_that(is.null(new_data) | is_flocker_data(new_data))
  
  lik_type <- type_flocker_fit(flocker_fit)
  history_condition <- validate_occupancy_history(flocker_fit, lik_type, history_condition)
  if (mixed && !identical(history_condition, FALSE)) {
    stop("Mixed predictive checking requires history_condition = FALSE.", call. = FALSE)
  }
  condition_units <- isTRUE(history_condition)
  if (condition_units) require_observed_data(new_data, "History conditioning")
  require_prediction_visits(new_data)
  new_data <- resolve_prediction_data(flocker_fit, new_data)
  draw_ids <- validate_flocker_draw_ids(flocker_fit, draw_ids)
  n_iter <- length(draw_ids)
  level2_history <- if (history_condition == "level2") {
    prepare_level2_history(flocker_fit, new_data, lik_type, draw_ids)
  }
  if (!is.null(level2_history)) new_data <- level2_history$new_data

  # rename all random effect levels so they show up as new levels
  if (mixed) {
    if (is.null(new_data)) {
      new_data_metadata <- get_flocker_metadata(flocker_fit)
      new_data <- flocker_fit$data
    } else {
      new_data_metadata <- get_flocker_metadata(new_data)
      new_data <- new_data$data
    }
    
    random_effects <- unique(flocker_fit$ranef$group)
    if (length(random_effects) > 0) {
      potential_conflicts <- vector()
      for(i in 1:length(random_effects)) {
        potential_conflicts <- c(potential_conflicts, unique(paste0(random_effects[i], flocker_fit$data[, random_effects[i]])))
      }
      potential_conflicts <- c(potential_conflicts, paste0("occ_", potential_conflicts))
      fixed_effects <- rownames(brms::fixef(flocker_fit))
      if (any(potential_conflicts %in% fixed_effects)) {
        stop(paste0("Mixed predictions not implemented when some groups ",
                    "appear as both fixed and random groupings in different parts ",
                    "of the model. Posterior predictions with `mixed = FALSE` ",
                    "are enabled for this model."))
      }
      for (i in 1:length(random_effects)) {
        new_data[, random_effects[i]] <- paste0(new_data[, random_effects[i]], 
                                              "_resampled")
      }
    }
    new_data <- list(data = new_data, metadata = new_data_metadata)
    class(new_data) <- "flocker_data"
    assertthat::assert_that(
      identical(allow_new_levels, TRUE),
      msg = "set `allow_new_levels` to TRUE for mixed predictive checking"
    )
    assertthat::assert_that(
      identical(sample_new_levels, "gaussian"),
      msg = "set `sample_new_levels` to 'gaussian' for mixed predictive checking"
      )
  }
  
  
  data_object <- if (is.null(new_data)) flocker_fit else new_data
  components <- params_by_type[[lik_type]]
  if (!is.null(level2_history)) components <- setdiff(components, "Omega")
  predictors <- occupancy_linear_predictors(
    flocker_fit, lik_type, new_data, draw_ids, allow_new_levels, sample_new_levels,
    components
  )
  det_lp <- format_occupancy_predictors(
    predictors["linpred_det"], data_object, draw_ids, response = FALSE
  )$linpred_det
  Z_samp <- occupancy_states_from_predictors(
    predictors, if (condition_units) det_lp, data_object, lik_type, draw_ids,
    condition_units, sample = TRUE, level2_prob = level2_history$prob
  )
  if (is.list(Z_samp)) Z_samp <- Z_samp$unit

  theta_all <- inv_logit(det_lp)
  ndim <- length(dim(theta_all))
  
  assertthat::assert_that(
    ndim > 2,
    msg = "predict_flocker error 1. This shouldn't happen; please report a bug"
  )
  
  Z_samp_array <- abind::abind(rep(list(Z_samp), dim(theta_all)[2]), along = ndim) |>
    aperm(perm = c(1, ndim, (2:(ndim - 1))))
  
  assertthat::assert_that(
    identical(dim(theta_all), dim(Z_samp_array)),
    msg = "predict_flocker error 2. This shouldn't happen; please report a bug"
  )
  
  predictions <- new_array(theta_all, rbinom2(length(theta_all), 1, theta_all * Z_samp_array))
  
  if (identical(attr(flocker_fit, "data_type"), "single_C") &&
      !is_prediction_data(data_object)) {
    missing_visits <- outer(data_object$data$ff_n_trial, seq_len(dim(predictions)[2L]), "<")
    predictions[rep(missing_visits, n_iter)] <- NA
  }

  if (is_prediction_data(data_object) ||
      attr(flocker_fit, "data_type") %in% c("single", "multi", "augmented")) {
    dimnames(predictions) <- dimnames(theta_all)
  }
  predictions
}
