#' Get posterior distribution of the Z matrix
#' @param flocker_fit A flocker_fit object
#' @param draw_ids Vector of indices of the posterior draws to be 
#'     used. If `NULL` (the default) all draws are used in their native order. 
#' @param history_condition With `TRUE` (the default), condition the states
#'     directly on the observed detection histories. A detection fixes occupancy
#'     at that unit to one. With `FALSE`, use the modeled probabilities.
#'     For two-level single-season and augmented models,
#'     `"level2"` conditions group presence on the full fitted histories and
#'     predicts fresh unit occupancy given group presence. The fitted
#'     `level2_group` column name is an alias for generic two-level models,
#'     and `"species"` is an alias for augmented models.
#' @param sample Should the return be posterior probabilities of occupancy (FALSE),
#'     or bernoulli samples from those probabilities (TRUE)
#' @param new_data Optional new data at which to predict the Z matrix. Can be 
#'     the output of `make_flocker_data` or the `unit_covs` input to 
#'     `make_flocker_data` provided that `history_condition` is `FALSE` and the 
#'     occupancy model is a one-level single-season model. Two-level,
#'     augmented, and multiseason models require a `flocker_data` object.
#'     With data formatted using `obs = NULL`, use `FALSE` or, for the
#'     supported models, `"level2"`. Neither mode requires prediction visits.
#' @param allow_new_levels allow new levels for random effect terms in `new_data`?
#'     Will error if set to `FALSE` and new levels are provided in `new_data`.
#' @param sample_new_levels If `new_data` is provided and contains random effect
#'     levels not present in the original data, how should predictions be
#'     handled? Passed directly to `brms::prepare_predictions`, which see. 
#' @return For one-level and multiseason models, the posterior Z matrix in the
#'     shape of the first visit in `obs` as passed to make_flocker_data, with
#'     posterior iterations stacked along the final dimension. For
#'     `twolevel_single` and `augmented` models, a list with elements `unit` and
#'     `level2`. The `unit` element has that same unit-level shape, and the
#'     `level2` element is a matrix with one row per level-two group and
#'     posterior iterations in columns. Group dimensions are named using the
#'     level-two grouping factor, or species names for augmented models.
#' @details With `history_condition = "level2"`, group presence uses the
#'     original survey covariates and all fitted histories for each requested
#'     group, including fitted pseudospecies. Match groups by their fitted
#'     labels or species names. Unit occupancy uses the prediction covariates.
#'     Any observations in `new_data` determine the layout only.
#'     Within a draw, the marginal unit probability is the group presence
#'     probability times the unit occupancy probability given group presence.
#'     When sampling, all requested units in a group share one group state per
#'     draw.
#' @export
#' @examples
#' \dontrun{
#' get_Z(example_flocker_model_single)
#' }
get_Z <- function (flocker_fit, draw_ids = NULL, history_condition = TRUE, 
                   sample = FALSE,
                   new_data = NULL, allow_new_levels = FALSE, 
                   sample_new_levels = "uncertainty") {
  validate_postprocessing_data(flocker_fit, new_data)
  lik_type <- type_flocker_fit(flocker_fit)
  history_condition <- validate_occupancy_history(flocker_fit, lik_type, history_condition)
  condition_units <- isTRUE(history_condition)
  if (condition_units) require_observed_data(new_data, "History conditioning")
  assertthat::assert_that(
    !condition_units | is_flocker_data(new_data) | is.null(new_data),
    msg = "conditioning on observed detection histories while using the `new_data` argument requires passing a `flocker_data` object, not a dataframe"
  )
  is_multi <- fdtl()$data_output_type[fdtl()$model_type == lik_type] == "multi"
  is_aug <- fdtl()$data_output_type[fdtl()$model_type == lik_type] == "augmented"
  is_twolevel <- fdtl()$data_output_type[fdtl()$model_type == lik_type] == "twolevel_single"
  assertthat::assert_that(
    !is_multi | is_flocker_data(new_data) | is.null(new_data),
    msg = "using the `new_data` argument for a multiseason model requires passing a `flocker_data` object, not a dataframe"
  )
  assertthat::assert_that(
    !is_aug | is_flocker_data(new_data) | is.null(new_data),
    msg = "using the `new_data` argument for a data-augmented model requires passing a `flocker_data` object, not a dataframe"
  )
  assertthat::assert_that(
    !is_twolevel | is_flocker_data(new_data) | is.null(new_data),
    msg = "using the `new_data` argument for a two-level model requires passing a `flocker_data` object, not a dataframe"
  )
  validate_new_data_type(new_data, allow_dataframe = TRUE)
  new_data <- resolve_prediction_data(flocker_fit, new_data)

  draw_ids <- validate_flocker_draw_ids(flocker_fit, draw_ids)
  level2_history <- if (history_condition == "level2") {
    prepare_level2_history(flocker_fit, new_data, lik_type, draw_ids)
  }
  if (!is.null(level2_history)) new_data <- level2_history$new_data
  components <- params_by_type[[lik_type]]
  if (!condition_units) components <- setdiff(components, "det")
  if (!is.null(level2_history)) components <- setdiff(components, "Omega")
  predictors <- occupancy_linear_predictors(
    flocker_fit, lik_type, new_data, draw_ids, allow_new_levels,
    sample_new_levels, components
  )
  data_object <- if (is.null(new_data)) flocker_fit else new_data
  det_lp <- if (condition_units) {
    format_occupancy_predictors(
      predictors["linpred_det"], data_object, draw_ids, response = FALSE
    )$linpred_det
  }
  occupancy_states_from_predictors(
    predictors, det_lp, data_object, lik_type, draw_ids, condition_units, sample,
    level2_prob = level2_history$prob
  )
}

occupancy_states_from_predictors <- function(
    predictors, det_lp, data_object, lik_type, draw_ids, history_condition, sample,
    level2_prob = NULL
    ) {
  state_lps <- format_occupancy_predictors(
    predictors[names(predictors) != "linpred_det"], data_object, draw_ids,
    unit_level = !lik_type %in% c("single", "single_C"), response = FALSE
  )
  obs <- if (history_condition) occupancy_observations(data_object, lik_type)
  if (lik_type %in% c("single", "single_C")) {
    state_lps$linpred_det <- det_lp
    Z <- if (lik_type == "single") {
      get_Z_single(state_lps, sample, history_condition, obs)
    } else {
      get_Z_single_C(state_lps, sample, history_condition, obs)
    }
    if (lik_type == "single_C" && is_prediction_data(data_object)) {
      dimnames(Z) <- dimnames(state_lps$linpred_occ)[c(1, 3)]
    }
  } else if (lik_type %in% c("twolevel_single", "augmented")) {
    components <- format_twolevel_postprocessing(
      state_lps, det_lp, obs, lik_type, data_object$data,
      get_flocker_metadata(data_object)
    )
    Z <- get_twolevel_states(
      components, lik_type, data_object, history_condition, sample, level2_prob
    )
  } else {
    transitions <- occupancy_transitions(state_lps, lik_type)
    det <- if (history_condition) inv_logit(det_lp)
    Z <- get_Z_dynamic(
      transitions$init, transitions$colo, transitions$ex,
      history_condition, sample, obs, det
    )
    dimnames(Z) <- dimnames(transitions$colo)
  }
  class(Z) <- c("postZ", class(Z))
  Z
}

#' Get unit- and level-two occupancy states for a two-level model
#' @noRd
get_twolevel_states <- function(components, lik_type, data_object, history_condition,
                                sample, level2_prob) {
  psi <- inv_logit(components$occ_lp)
  states <- if (is.null(level2_prob)) {
    theta <- if (history_condition) inv_logit(components$det_lp)
    get_twolevel_states_from_components(
      psi, theta, inv_logit(components$Omega_lp),
      components$group_id, components$group_known_present,
      sample, history_condition, components$obs
    )
  } else {
    realize_twolevel_states(psi, level2_prob, components$group_id, sample)
  }

  if(lik_type == "augmented") {
    unit_rows <- seq_len(nrow(psi))
    unit_states <- array(
      NA_real_, dim = c(components$n_site, nrow(states$level2), ncol(psi))
    )
    for(i in unit_rows) {
      unit_states[
        components$unit_site[i], components$group_id[i],
      ] <- states$unit[i, ]
    }
    states$unit <- unit_states
  }

  rownames(states$level2) <- components$group_names
  if(lik_type == "augmented") {
    unit_dimnames <- dimnames(states$unit)
    if(is.null(unit_dimnames)) {
      unit_dimnames <- vector("list", length(dim(states$unit)))
    }
    metadata <- get_flocker_metadata(data_object)
    unit_dimnames[1] <- list(metadata$original_dimnames[[1]])
    unit_dimnames[[2]] <- components$group_names
    dimnames(states$unit) <- unit_dimnames
  }
  states
}

#' get Z matrix for single-season model
#' @param lps the linear predictors from the model
#' @param sample logical: return fitted probabilities or bernoulli samples
#' @param history_condition logical: condition on the observed history?
#' @param obs if history_condition is true, the observed histories
#' @return a matrix of fitted Z probabilities or sampled Z values. Rows are
#'   units and columns are posterior iterations.
#' @noRd
get_Z_single <- function(lps, sample, history_condition, obs = NULL){
  if(length(dim(lps$linpred_occ)) == 3) { # from flockerdata
    lpo <- first_column_draw_matrix(lps$linpred_occ)
  } else { # from data.frame
    assertthat::assert_that(length(dim(lps$linpred_occ)) == 2)
    lpo <- lps$linpred_occ
  }
  
  n_unit <- nrow(lpo)
  psi_all <- inv_logit(lpo)
  
  if (!history_condition){
    if(sample) {
      Z <- new_matrix(psi_all, stats::rbinom(length(psi_all), 1, psi_all))
    } else {
      Z <- psi_all
    }
  } else {
    theta_all <- inv_logit(lps$linpred_det) # lpo must be from flockerdata, since history_condition is TRUE
    
    # get emission likelihoods
    el_0 <- el_1 <- new_matrix(psi_all)
    
    for(i in seq_len(ncol(psi_all))){
      det <- matrix(theta_all[, , i, drop = FALSE],
                    nrow = nrow(obs), ncol = ncol(obs))
      el_0[ , i] <- emission_likelihood(0, obs, det)
      el_1[ , i] <- emission_likelihood(1, obs, det)
    }
    
    hc <- Z_from_emission(el_0, el_1, psi_all)
    
    if(sample) {
      Z <- new_matrix(psi_all, stats::rbinom(length(hc), 1, hc))
    } else {
      Z <- hc
    }
  }
  dn <- dimnames(lps$linpred_occ)
  dimnames(Z) <- if (length(dim(lps$linpred_occ)) == 3L) dn[c(1, 3)] else dn
  Z
}

#' get Z matrix for single-season rep-constant model
#' @param lps the linear predictors from the model
#' @param sample logical: return fitted probabilities or bernoulli samples
#' @param history_condition logical: condition on the observed history?
#' @param obs if history_condition is true, the observed histories
#' @return a matrix of fitted Z probabilities or sampled Z values. Rows are
#'   units and columns are posterior iterations.
#' @noRd
get_Z_single_C <- function(lps, sample, history_condition, obs = NULL){
  if(length(dim(lps$linpred_occ)) == 3) { # from flockerdata
    lpo <- first_column_draw_matrix(lps$linpred_occ)
  } else { # from data.frame
    assertthat::assert_that(length(dim(lps$linpred_occ)) == 2)
    lpo <- lps$linpred_occ
  }
  
  n_unit <- nrow(lpo)
  psi_all <- inv_logit(lpo)
  
  if (!history_condition){
    if(sample) {
      Z <- new_matrix(psi_all, stats::rbinom(length(psi_all), 1, psi_all))
    } else {
      Z <- psi_all
    }
  } else {
    theta_all <- inv_logit(first_column_draw_matrix(lps$linpred_det))
    
    # get emission likelihoods
    el_0 <- el_1 <- new_matrix(psi_all)
    
    theta_c_all <- 1 - theta_all
    n_fail <- obs$ff_n_trial - obs$ff_n_suc
    for(i in seq_len(ncol(psi_all))){
      el_0[ , i] <- as.numeric(obs$ff_n_suc == 0)
      # we don't need to worry about the binomial coefficient here, because
      # the only time we care about the actual emission likelihood for a 1 is
      # when the history is all zeros (otherwise we care only that the
      # likelihood is nonzero)
      el_1[ , i] <- theta_all[,i]^obs$ff_n_suc * theta_c_all[,i]^n_fail
    }
    
    hc <- Z_from_emission(el_0, el_1, psi_all)
    
    if(sample) {
      Z <- new_matrix(psi_all, stats::rbinom(length(hc), 1, hc))
    } else {
      Z <- hc
    }
  }
  Z
}

#' Get unit- and level-two Z for two-level models from probability components
#' @noRd
get_twolevel_states_from_components <- function(
    psi_all, theta_all, Omega, group_id, group_known_present,
    sample, history_condition, obs = NULL
    ) {
  if(!history_condition) {
    level2_prob <- Omega
    unit_given_level2_prob <- psi_all
  } else {
    emissions <- occupancy_emission_components(psi_all, theta_all, obs)
    unit_given_level2_prob <- Z_from_emission(
      emissions$unavailable, emissions$available, psi_all
    )
    level2_prob <- conditioned_level2_prob(
      Omega, group_id, group_known_present, emissions$unit_lik_available
    )
  }
  realize_twolevel_states(unit_given_level2_prob, level2_prob, group_id, sample)
}

conditioned_level2_prob <- function(Omega, group_id, group_known_present,
                                    unit_lik_available) {
  level2_prob <- Omega
  for (g in seq_len(nrow(Omega))) {
    level2_prob[g, ] <- if (group_known_present[g] == 1) {
      1
    } else {
      p_y_available <- apply(unit_lik_available[group_id == g, , drop = FALSE], 2, prod)
      Omega[g, ] * p_y_available / ((1 - Omega[g, ]) + Omega[g, ] * p_y_available)
    }
  }
  level2_prob
}

realize_twolevel_states <- function(unit_given_level2_prob, level2_prob, group_id, sample) {
  if(sample) {
    level2_Z <- matrix(
      stats::rbinom(length(level2_prob), 1, level2_prob),
      nrow = nrow(level2_prob)
    )
    unit_given_level2_Z <- matrix(
      stats::rbinom(
        length(unit_given_level2_prob), 1, unit_given_level2_prob
      ),
      nrow = nrow(unit_given_level2_prob)
    )
  } else {
    level2_Z <- level2_prob
    unit_given_level2_Z <- unit_given_level2_prob
  }

  unit_Z <- unit_given_level2_Z * level2_Z[group_id, , drop = FALSE]
  list(unit = unit_Z, level2 = level2_Z)
}

#' get Z matrix for dynamic model
#' @param init matrix of initial occupancy probabilities (rows are sites and 
#'   columns are draws)
#' @param colo array of colonization probabilities (rows are sites, columns are
#'  timesteps, slices are draws)
#' @param ex array of extinction probabilities (rows are sites, columns are
#'  timesteps, slices are draws)
#' @param history_condition should we condition on the observed history
#' @param sample Should the return be posterior probabilities of occupancy (FALSE),
#'  valid posterior predictive samples (TRUE). 
#' @param obs Array of observations. Must be NULL if history_condition
#'   is FALSE. Rows are sites, columns are visits, and slices are timesteps.
#' @param det Array of detection probabilities. Ignored (and defaults to NULL) if
#'   history_condition is FALSE. Rows are sites, columns are visits, slices
#'   are timesteps, and slice_2s are draws.
#' @return an array of occupancy probabilities or Z samples. Rows are sites, 
#'   columns are timesteps, and slices are draws.
#' @details History-conditioning is via the forward-backward algorithm (forward-
#'  filtering-backward-sampling when sample is TRUE)
#' @noRd
get_Z_dynamic <- function(
    init, colo, ex, history_condition, sample, obs = NULL, det = NULL
    ){
  assertthat::assert_that(is_one_logical(history_condition))
  assertthat::assert_that(is.matrix(init))
  assertthat::assert_that(is.array(colo))
  assertthat::assert_that(is.array(ex))
  
  nsite <- nrow(init)
  ntimestep <- ncol(colo)
  ndraw <- ncol(init)
  
  if(history_condition){
    assertthat::assert_that(identical(dim(obs), dim(det)[1:3]))
    assertthat::assert_that(isTRUE(dim(det)[4] == ndraw))
  } else {
    assertthat::assert_that(is.null(obs))
    det <- NULL
  }
  assertthat::assert_that(identical(dim(colo), dim(ex)))
  assertthat::assert_that(isTRUE(nrow(colo) == nsite))
  assertthat::assert_that(isTRUE(nslice(colo) == ndraw))
  
  out <- new_array(colo)
  
  if(history_condition){
    assertthat::assert_that(isTRUE(nrow(obs) == nrow(colo)))
    assertthat::assert_that(isTRUE(nslice(obs) == ncol(colo)))
    for(i in 1:nsite){
      for(j in 1:ndraw){
        obs_series <- t(matrix(obs[i, , , drop = FALSE], nrow = dim(obs)[2]))
        det_series <- t(matrix(det[i, , , j, drop = FALSE], nrow = dim(obs)[2]))
        el0 <- emission_likelihood(0, obs_series, det_series)
        el1 <- emission_likelihood(1, obs_series, det_series)
        if(sample){
          out[i,,j] <- forward_backward_sampling(el0, el1, init[i,j], colo[i,,j], ex[i,,j])
        } else {
          out[i,,j] <- forward_backward_algorithm(el0, el1, init[i,j], colo[i,,j], ex[i,,j])
        }
      }
    }
  } else {
    assertthat::assert_that(is.null(obs), msg = "obs should be NULL if history_condition is false")
    assertthat::assert_that(is.null(det), msg = "det should be NULL if history_condition is false")
    for(i in 1:nsite){
      for(j in 1:ndraw){
        out[i,,j] <- forward_sim(init[i,j], colo[i,,j], ex[i,,j], sample)
      }
    }
  }
  out
}

#' Forward simulation for a dynamic model
#' @param init initial occupancy probability
#' @param colo vector of colonization probabilities
#' @param ex vector of extinction probabilities
#' @param sample Should the return be posterior probabilities of occupancy (FALSE),
#'     valid posterior predictive samples (TRUE)
#' @return vector of occupancy probabilities or posterior predictive samples
#' @noRd
forward_sim <- function(init, colo, ex, sample = FALSE){
  assertthat::assert_that(identical(is.na(colo), is.na(ex)))
  assertthat::assert_that(identical(length(colo), length(ex)))
  length_out <- length(colo)
  if(!identical(colo, NA)){
    assertthat::assert_that(!all(is.na(colo)))
    colo <- colo[1:max(which(!is.na(colo)))]
    ex <- ex[1:max(which(!is.na(colo)))]
    assertthat::assert_that(!any(is.na(colo)))
  }
  assertthat::assert_that(is.numeric(init))
  assertthat::assert_that(length(init) == 1)
  assertthat::assert_that(init >= 0 & init <= 1)
  assertthat::assert_that(all(colo >= 0, na.rm = TRUE))
  assertthat::assert_that(all(colo <= 1, na.rm = TRUE))
  assertthat::assert_that(all(ex >= 0, na.rm = TRUE))
  assertthat::assert_that(all(ex <= 1, na.rm = TRUE))
  
  out <- rep(NA, length_out)
  if(sample){
    out[1] <- stats::rbinom(1, 1, init)
    if(length(colo) > 1){
      for(i in 2:length(colo)){
        if(out[i - 1] == 0){
          out[i] <- stats::rbinom(1, 1, colo[i])
        } else {
          out[i] <- stats::rbinom(1, 1, 1 - ex[i])
        }
      }
    }
  } else { # not sampling
    out[1] <- init
    if(length(colo) > 1){
      for(i in 2:length(colo)){
        out[i] <- (1 - out[i - 1]) * colo[i] +
          (out[i - 1]) * (1 - ex[i])
      }
    }
  }
  out
}

#' forward backward algorithm
#' @param el0 the emission probabilities given non-occupancy
#' @param el1 the emission probabilities given occupancy
#' @param init the initial occupancy probability
#' @param colo a vector giving the colonization probs
#' @param ex a vector giving the extinction probs
#' @return a vector of posterior Z probabilities
#' @noRd
forward_backward_algorithm <- function(el0, el1, init, colo, ex) {
  # Run the forward algorithm to get forward probabilities
  forward_probs <- forward_algorithm(el0, el1, init, colo, ex)
  
  # Run the backward algorithm to get backward probabilities
  backward_probs <- backward_algorithm(el0, el1, colo, ex)
  
  # Compute the smoothed state probabilities
  smoothed_probs <- forward_probs * backward_probs
  
  # Normalize the smoothed probabilities of occupancy
  normalized_probs <- apply(smoothed_probs, 1, function(x) x[2] / sum(x))
  
  normalized_probs
}

#' Forward filtering backward sampling algorithm
#' @inheritParams forward_backward_algorithm
#' @noRd
forward_backward_sampling <- function(el0, el1, init, colo, ex) {
  # Run the forward algorithm to get forward probabilities
  forward_probs <- forward_algorithm(el0, el1, init, colo, ex)
  
  # Initialize the sampled state sequence
  n_tot <- n <- length(el0)
  sampled_states <- rep(NA, n_tot)
  
  while(TRUE){
    probs <- forward_probs[n, ]
    if(any(is.na(probs))){
      assertthat::assert_that(all(is.na(probs)))
      n <- n - 1
    } else {
      break
    }
  }

  
  # Sample the last state based on the forward probabilities
  sampled_states[n] <- sample(c(0, 1), size = 1, prob = probs)
    # we use sample rather than stats::rbinom to avoid the need to normalize the probs
  
  if(n > 1){
    # get transition probabilities matrix
    trans <- matrix(c(1 - colo, colo, ex, 1 - ex), nrow = n_tot)[2:n, , drop = FALSE]
    
    # Iterate over the timesteps in reverse, starting from the second-to-last timestep
    for (t in (n - 1):1) {
      # Compute the conditional probabilities for the previous state, given the sampled state at t+1
      cond_probs <- trans[t, c(1, 3) + sampled_states[t + 1]] *
        forward_probs[t,]
      
      # Sample the current state based on the conditional probabilities
      sampled_states[t] <- sample(c(0, 1), size = 1, prob = cond_probs)
    }
  }
  sampled_states
}

#' Forward algorithm
#' @inheritParams forward_backward_algorithm
#' @return an n x 2 matrix giving the forward probabilities associated with 
#'   non-occupancy (first column) and occupancy (second column)
#' @noRd
forward_algorithm <- function(el0, el1, init, colo, ex) {
  n <- length(el0)
  assertthat::assert_that(length(el1) == n)
  assertthat::assert_that(length(colo) == n)
  assertthat::assert_that(length(ex) == n)
  assertthat::assert_that(length(init) == 1)
  init <- c(1-init, init)
  
  # Initialize the forward probabilities matrix
  forward_probs <- matrix(NA, nrow = n, ncol = 2)
  
  # Compute the forward probabilities for the first timestep
  forward_probs[1,] <- init * c(el0[1], el1[1])
  
  if(n > 1){
    # get transition probabilties matrix
    trans <- matrix(c(1 - colo, colo, ex, 1 - ex), nrow = n)[2:n, , drop = FALSE]
  
    # Iterate over the remaining timesteps
    for (t in 2:n) {
      # Extract the transition probabilities for the current timestep
      trans_t <- matrix(c(trans[t - 1, 1], trans[t - 1, 2], trans[t - 1, 3], trans[t - 1, 4]), nrow = 2, byrow = TRUE)
      
      # Compute the forward probabilities for the current timestep
      forward_probs[t,] <- (forward_probs[t - 1,] %*% trans_t) * c(el0[t], el1[t])
    }
  }
  forward_probs
}

#' Backward algorithm
#' @inheritParams forward_backward_algorithm
#' @return an n x 2 matrix giving the backward probabilities
#' @noRd
backward_algorithm <- function(el0, el1, colo, ex) {
  n <- length(el0)
  assertthat::assert_that(length(el1) == n)
  assertthat::assert_that(length(colo) == n)
  assertthat::assert_that(length(ex) == n)
  assertthat::assert_that(n >= 1)
  if (n == 1L) return(matrix(1, nrow = 1, ncol = 2))
  
  # get transition probabilties matrix
  trans <- matrix(c(1 - colo, colo, ex, 1 - ex), nrow = n)[2:n, , drop = FALSE]
  
  # Initialize the backward probabilities matrix
  backward_probs <- matrix(NA, nrow = n, ncol = 2)
  
  # Initialize the backward probabilities for the last timestep
  backward_probs[n,] <- c(1, 1)
  
  # Iterate over the timesteps in reverse
  for (t in (n - 1):1) {
    # Extract the transition probabilities for the current timestep
    trans_t <- matrix(c(trans[t, 1], trans[t, 2], trans[t, 3], trans[t, 4]), nrow = 2, byrow = TRUE)
    
    # Compute the backward probabilities for the current timestep
    if(any(is.na(trans_t))){
      assertthat::assert_that(all(is.na(trans_t)))
      backward_probs[t,] <- c(1,1)
    } else {
      backward_probs[t,] <- trans_t %*%
        (c(el0[t + 1], el1[t + 1]) * backward_probs[t + 1,])
    }
  }
  backward_probs
}
