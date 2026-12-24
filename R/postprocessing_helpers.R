prepare_occupancy_postprocessing <- function(
    flocker_fit, lik_type, new_data, draw_ids, allow_new_levels,
    sample_new_levels, include_detection = TRUE,
    include_observations = include_detection
    ) {
  components <- params_by_type[[lik_type]]
  if (!include_detection) components <- setdiff(components, "det")
  predictors <- occupancy_linear_predictors(
    flocker_fit, lik_type, new_data, draw_ids, allow_new_levels,
    sample_new_levels, components
  )

  data_object <- if (is.null(new_data)) flocker_fit else new_data
  state_lps <- format_occupancy_predictors(
    predictors[names(predictors) != "linpred_det"], data_object, draw_ids,
    unit_level = !lik_type %in% c("single", "single_C"), response = FALSE
  )
  det_lp <- if (include_detection) {
    format_occupancy_predictors(
      predictors["linpred_det"], data_object, draw_ids, response = FALSE
    )$linpred_det
  }
  obs <- if (include_observations) occupancy_observations(data_object, lik_type)

  list(data_object = data_object, state_lps = state_lps, det_lp = det_lp, obs = obs)
}

occupancy_observations <- function(data_object, lik_type) {
  data <- data_object$data
  if (lik_type == "single_C") return(data[c("ff_n_suc", "ff_n_trial")])
  positions <- get_positions(data_object)
  new_array(positions, data$ff_y[positions])
}

occupancy_transitions <- function(state_lps, lik_type) {
  colo <- inv_logit(state_lps$linpred_col)
  ex <- if (startsWith(lik_type, "multi_colex")) {
    inv_logit(state_lps$linpred_ex)
  } else {
    1 - inv_logit(logit(colo) + state_lps$linpred_auto)
  }
  init <- if (endsWith(lik_type, "_eq")) {
    first_colo <- first_column_draw_matrix(colo)
    first_ex <- first_column_draw_matrix(ex)
    first_colo / (first_colo + first_ex)
  } else {
    first_column_draw_matrix(inv_logit(state_lps$linpred_occ))
  }
  list(init = init, colo = colo, ex = ex)
}

#' Put two-level predictions in a common unit-by-draw representation
#' @noRd
format_twolevel_postprocessing <- function(
    unit_lps, det_lp, obs, lik_type, flocker_data_data, flocker_metadata
    ) {
  n_unit <- length(flocker_metadata$unit_order)
  unit_rows <- seq_len(n_unit)
  Omega_lp <- group_level_Omega(
    unit_lps, lik_type, flocker_data_data, flocker_metadata
  )
  n_group <- nrow(Omega_lp)
  n_draw <- ncol(Omega_lp)
  group_known_present <- flocker_data_data$ff_group_Q[flocker_metadata$group_start]

  if(lik_type == "twolevel_single") {
    occ_lp <- matrix(unit_lps$linpred_occ, nrow = n_unit)
    obs_use <- obs
    packed_group_id <- get_unit_group(flocker_data_data)
    group_id <- integer(n_unit)
    group_id[flocker_metadata$unit_order] <- packed_group_id
    unit_site <- NULL
    n_site <- NULL
  } else {
    assertthat::assert_that(lik_type == "augmented")
    unit_site <- flocker_metadata$unit_site
    group_id <- get_unit_group(flocker_data_data)
    n_site <- max(unit_site)
    occ_lp_array <- array(
      unit_lps$linpred_occ, dim = c(n_site, n_group, n_draw)
    )
    occ_lp <- matrix(NA_real_, nrow = n_unit, ncol = n_draw)
    for(i in unit_rows) {
      occ_lp[i, ] <- occ_lp_array[unit_site[i], group_id[i], ]
    }

    obs_use <- NULL
    if (!is.null(det_lp)) {
      n_visit <- dim(obs)[2]
      det_lp_array <- array(
        det_lp, dim = c(n_site, n_visit, n_group, n_draw)
      )
      det_lp <- array(NA_real_, dim = c(n_unit, n_visit, n_draw))
      obs_use <- matrix(NA_real_, nrow = n_unit, ncol = n_visit)
      for(i in unit_rows) {
        det_lp[i, , ] <- det_lp_array[unit_site[i], , group_id[i], ]
        obs_use[i, ] <- obs[unit_site[i], , group_id[i]]
      }
    }
  }

  list(
    occ_lp = occ_lp,
    det_lp = det_lp,
    Omega_lp = Omega_lp,
    group_id = group_id,
    group_known_present = group_known_present,
    obs = obs_use,
    group_names = get_level2_group_names(
      flocker_data_data, flocker_metadata, lik_type
    ),
    unit_site = unit_site,
    n_site = n_site
  )
}

#' Compute occupancy-model emission likelihoods by unit and draw
#' @noRd
occupancy_emission_components <- function(psi, theta, obs) {
  n_unit <- nrow(psi)
  n_draw <- ncol(psi)
  el_0 <- el_1 <- matrix(NA_real_, nrow = n_unit, ncol = n_draw)
  for(i in seq_len(n_draw)) {
    det <- matrix(theta[, , i, drop = FALSE], nrow = nrow(obs), ncol = ncol(obs))
    el_0[, i] <- emission_likelihood(0, obs, det)
    el_1[, i] <- emission_likelihood(1, obs, det)
  }
  list(
    unavailable = el_0,
    available = el_1,
    unit_lik_available = (1 - psi) * el_0 + psi * el_1
  )
}

#' Get level-two group names in internal group order
#' @noRd
get_level2_group_names <- function(flocker_data_data, flocker_metadata,
                                   data_type) {
  group_names <- flocker_metadata$level2_group_names
  n_group <- sum(flocker_data_data$ff_group_size > 0L)

  if (is.null(group_names)) {
    if (data_type == "twolevel_single") {
      group_names <- as.character(
        flocker_data_data[[flocker_metadata$level2_group]][flocker_data_data$ff_group_size > 0L]
      )
    } else {
      assertthat::assert_that(data_type == "augmented")
      group_names <- paste0("species", seq_len(n_group))
    }
  }

  assertthat::assert_that(length(group_names) == n_group)
  as.character(group_names)
}

#' Recover one Omega value per level-two group from fitted_flocker output
#' @noRd
group_level_Omega <- function(fitted_output, data_type, flocker_data_data,
                              flocker_metadata) {
  assertthat::assert_that("linpred_Omega" %in% names(fitted_output))
  unit_level <- attr(fitted_output, "unit_level")
  assertthat::assert_that(is_one_logical(unit_level))
  Omega <- fitted_output$linpred_Omega
  n_group <- sum(flocker_data_data$ff_group_size > 0L)
  if(data_type == "twolevel_single") {
    n_unit <- flocker_metadata$original_dim[1]
    if(unit_level) {
      unit_Omega <- matrix(Omega, nrow = n_unit)
    } else if(length(dim(Omega)) == 2) {
      unit_Omega <- matrix(Omega[, 1], ncol = 1)
    } else {
      unit_Omega <- matrix(Omega[, 1, , drop = FALSE], nrow = n_unit)
    }
    group_representatives <- flocker_metadata$group_representatives
    out <- unit_Omega[group_representatives, , drop = FALSE]
  } else {
    assertthat::assert_that(data_type == "augmented")
    if(unit_level) {
      if(length(dim(Omega)) == 2) {
        out <- matrix(Omega[1, ], ncol = 1)
      } else {
        out <- Omega[1, , , drop = FALSE]
      }
    } else {
      if(length(dim(Omega)) == 3) {
        out <- matrix(Omega[1, 1, ], ncol = 1)
      } else {
        out <- Omega[1, 1, , , drop = FALSE]
      }
    }
  }
  matrix(out, nrow = n_group)
}
