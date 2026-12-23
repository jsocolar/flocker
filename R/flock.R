#' Fit an occupancy model
#' @param f_occ A brms-type model formula for occupancy. If provided, must begin 
#'  with "~".
#' @param f_det A brms-type model formula for detection. Must begin with "~". 
#'  OR, a \code{brmsformula} object including formulas for all of the relevant
#'  distributional parameters in the desired model (det and at least one of occ, 
#'  colo, ex, autologistic, and Omega). The \code{$formula} element of the 
#'  \code{brmsformula} must be the detection formula, beginning with \code{det ~}.
#'  This latter option unadvisable except when necessary (e.g. when a nonlinear 
#'  formula is desired), as input checking is less thorough.
#' @param flocker_data data, generally the output of \code{make_flocker_data()}.
#' @param data2 additional data (e.g. a covariance matrix for a phylogenetic 
#'  effect)
#' @param multiseason Must be NULL (the default) or one of "colex" or 
#'  "autologistic". If NULL, data must be formatted for a single-season model.
#'  Otherwise, the data must be formatted for a multiseason model. If "colex", a 
#'  colonization-extinction model will be fit, and `f_col` and `f_ex` must be 
#'  specified. If "autologistic", an autologistic model will be fit, and `f_col`
#'  and `f_ex` must both be NULL.
#' @param f_col A brms-type model formula for colonization in 
#'  colonization-extinction dynamic models. If provided, must begin with "~".
#' @param f_ex A brms-type model formula for extinction probabilities in 
#'  colonization-extinction dynamic models. If provided, must begin with "~".
#' @param multi_init Must be NULL unless the model is a dynamic (multiseason)
#'  model, in which case must be either "explicit" or "equilibrium". 
#'  If "explicit", then `f_occ` must be provided to model occupancy
#'  probabilities in the first timestep. If "equilibrium", then `f_occ` must be
#'  `NULL` and the initial occupancy probabilities are assumed to be the 
#'  (possibly site-specific) equilibrium probabilities from the colonization-
#'  extinction dynamics.
#' @param f_auto Relevant only for autologistic models. A brms-type model 
#'   formula for the autologistic offset parameter (theta). If provided, must 
#'   begin with "~".
#' @param f_meta A brms-type model formula for level-two, or meta-occupancy.
#'   Required for \code{twolevel_single} models and must be \code{NULL} for all
#'   other model types. Must begin with "~".
#' @param augmented Logical. Must be TRUE if data are formatted for a 
#'  data-augmented multi-species model, and FALSE otherwise.
#' @param threads NULL or positive integer. If integer, the number of threads
#'  to use per chain in within chain parallelization. Currently available only
#'  with single-season rep-constant models, and must be set to NULL otherwise.
#' @param ... additional arguments passed to \code{brms::brm()}
#' @details Centered intercepts for detection, occupancy, colonization,
#'   extinction, and meta-occupancy (species inclusion in augmented models)
#'   default to \code{logistic(0, 1)} on the logit scale. This gives each
#'   baseline probability a uniform prior at the centered predictor values,
#'   with offsets and group-level deviations set to zero. Use
#'   \code{brms::set_prior()} with \code{class = "Intercept"} to override
#'   a default. Omit \code{dpar} for detection, or set it to \code{"occ"},
#'   \code{"colo"}, \code{"ex"}, or \code{"Omega"} for the other components.
#'   The centered autologistic intercept defaults to
#'   \code{student_t(3, 3, 2)} on the log odds-ratio scale relating
#'   persistence to colonization. Use \code{dpar = "autologistic"} to
#'   override it.
#'
#'   Group-level, spline, and Gaussian-process standard deviations
#'   (\code{sd}, \code{sds}, and \code{sdgp}) default to a half-Student-t
#'   prior with 3 degrees of freedom and scale 2.5 on the linear predictor
#'   scale for all occupancy model components, independently of the packed
#'   response.
#'
#'   Gaussian-process length-scale priors (\code{lscale}) use brms's
#'   distance calibration at the predictor rows used by each likelihood
#'   component. Unsurveyed seasons still contribute where their state
#'   transitions enter the likelihood.
#' @return a \code{brmsfit} containing the fitted occupancy model. 
#' @examples
#' \donttest{
#' sfd <- simulate_flocker_data()
#' fd <- make_flocker_data(
#'  sfd$obs, 
#'  sfd$unit_covs,
#'  sfd$event_covs
#' )
#' flock(
#'   f_occ = ~ s(uc1) + (1|species),
#'   f_det = ~ uc1 + ec1 + (1|species),
#'   flocker_data = fd,
#'   refresh = 50, chains = 1, warmup = 5, iter = 200,
#'   control = list(adapt_engaged = FALSE, stepsize = .05, max_treedepth = 5),
#'   seed = 123
#'   )
#' }
#' @export
flock <- function(f_occ = NULL, f_det, flocker_data, data2 = NULL, 
                  multiseason = NULL, f_col = NULL, f_ex = NULL, 
                  multi_init = NULL, f_auto = NULL,
                  augmented = FALSE, threads = NULL, f_meta = NULL,
                  ...) {
  flock_(output = "model", f_occ = f_occ, f_det = f_det, 
         flocker_data = flocker_data, data2 = data2,
         multiseason = multiseason, f_col = f_col, f_ex = f_ex, 
         multi_init = multi_init, f_auto = f_auto,
         augmented = augmented, threads = threads, f_meta = f_meta, ...)
}

#' Generate stan code for an occupancy model
#' @inheritParams flock
#' @return generated stancode
#' @export
#' @examples
#' sfd <- simulate_flocker_data()
#' fd <- make_flocker_data(
#'  sfd$obs, 
#'  sfd$unit_covs,
#'  sfd$event_covs
#' )
#' flocker_stancode(
#'   f_occ = ~ s(uc1) + (1|species),
#'   f_det = ~ uc1 + ec1 + (1|species),
#'   flocker_data = fd,
#'   refresh = 50, chains = 1, warmup = 5, iter = 200,
#'   control = list(adapt_engaged = FALSE, stepsize = .05, max_treedepth = 5),
#'   seed = 123
#'   )
flocker_stancode <- function(f_occ = NULL, f_det, flocker_data, data2 = NULL, 
                  multiseason = NULL, f_col = NULL, f_ex = NULL, multi_init = NULL, f_auto = NULL,
                  augmented = FALSE, threads = NULL, f_meta = NULL,
                  ...) {
  flock_(output = "code", f_occ = f_occ, f_det = f_det, 
         flocker_data = flocker_data, data2 = data2,
         multiseason = multiseason, f_col = f_col, f_ex = f_ex, 
         multi_init = multi_init, f_auto = f_auto,
         augmented = augmented, threads = threads, f_meta = f_meta, ...)
}

#' Generate stan data for an occupancy model
#' @inheritParams flock
#' @return generated stan data
#' @export
#' @examples
#' sfd <- simulate_flocker_data()
#' fd <- make_flocker_data(
#'  sfd$obs, 
#'  sfd$unit_covs,
#'  sfd$event_covs
#' )
#' flocker_standata(
#'   f_occ = ~ s(uc1) + (1|species),
#'   f_det = ~ uc1 + ec1 + (1|species),
#'   flocker_data = fd,
#'   refresh = 50, chains = 1, warmup = 5, iter = 200,
#'   control = list(adapt_engaged = FALSE, stepsize = .05, max_treedepth = 5),
#'   seed = 123
#'   )
flocker_standata <- function(f_occ=NULL, f_det, flocker_data, data2 = NULL, 
                             multiseason = NULL, f_col = NULL, f_ex = NULL, multi_init = NULL, f_auto = NULL,
                             augmented = FALSE, threads = NULL, f_meta = NULL,
                             ...) {
  flock_(output = "data", f_occ = f_occ, f_det = f_det, 
         flocker_data = flocker_data, data2 = data2,
         multiseason = multiseason, f_col = f_col, f_ex = f_ex, 
         multi_init = multi_init, f_auto = f_auto,
         augmented = augmented, threads = threads, f_meta = f_meta, ...)
}

#' Get prior for occupancy model
#' @inheritParams flock
#' @return A dataframe summarizing the parameters on which priors can
#'  be specified and giving the default priors for those parameters.
#'  See \code{?brms::get_prior} for further details.
#' @export
#' @examples
#' sfd <- simulate_flocker_data()
#' fd <- make_flocker_data(
#'  sfd$obs, 
#'  sfd$unit_covs,
#'  sfd$event_covs
#' )
#' get_flocker_prior(
#'  f_occ = ~ s(uc1) + + (1|species),
#'  f_det = ~ uc1 + ec1 + (1|species),
#'  flocker_data = fd
#' )
get_flocker_prior <- function(f_occ=NULL, f_det, flocker_data, data2 = NULL, 
                             multiseason = NULL, f_col = NULL, f_ex = NULL, multi_init = NULL, f_auto = NULL,
                             augmented = FALSE, threads = NULL, f_meta = NULL,
                             ...) {
  flock_(output = "prior", f_occ = f_occ, f_det = f_det, 
         flocker_data = flocker_data, data2 = data2,
         multiseason = multiseason, f_col = f_col, f_ex = f_ex, 
         multi_init = multi_init, f_auto = f_auto,
         augmented = augmented, threads = threads, f_meta = f_meta, ...)
}

#' Fit an occupancy model, or generate Stan code/data for a model, or get the prior
#' for a model
#' @param output "model" for model fitting, "code" for stancode, "data" for standata,
#'   "prior" for get_prior output
#' @param f_occ A brms-type model formula for occupancy. If provided, must begin 
#'  with "~".
#' @param f_det A brms-type model formula for detection. Must begin with "~".
#' @param flocker_data data, generally the output of \code{make_flocker_data()}.
#' @param data2 additional data (e.g. a covariance matrix for a phylogenetic 
#'  effect)
#' @param multiseason Must be NULL (the default) or one of "colex" or 
#'  "autologistic". If NULL, data must be formatted for a single-season model.
#'  Otherwise, the data must be formatted for a multiseason model. If "colex", a 
#'  colonization-extinction model will be fit, and `f_col` and `f_ex` must be 
#'  specified. If "autologistic", an autologistic model will be fit, and `f_col`
#'  and `f_ex` must both be NULL.
#' @param f_col A brms-type model formula for colonization in 
#'  colonization-extinction dynamic models. If provided, must begin with "~".
#' @param f_ex A brms-type model formula for extinction probabilities in 
#'  colonization-extinction dynamic models. If provided, must begin with "~".
#' @param multi_init Must be NULL unless the model is a dynamic (multiseason)
#'  model, in which case must be either "explicit" or "equilibrium". 
#'  If "explicit", then `f_occ` must be provided to model occupancy
#'  probabilities in the first timestep. If "equilibrium", then `f_occ` must be
#'  `NULL` and the initial occupancy probabilities are assumed to be the 
#'  (possibly site-specific) equilibrium probabilities from the colonization-
#'  extinction dynamics.
#' @param f_auto A brms-type model formula for the autologistic offset 
#'  parameter (theta). If provided, must begin with "~".
#' @param augmented Logical. Must be TRUE if data are formatted for a 
#'  data-augmented multi-species model, and FALSE otherwise.
#' @param threads NULL or positive integer. If integer, the number of threads
#'  to use per chain in within chain parallelization.
#' @param ... additional arguments passed to \code{brms::brm()}
#' @return stan code for brms model or a \code{brmsfit} containing the fitted occupancy model.
#' @noRd
flock_ <- function(output, f_occ, f_det, flocker_data, data2 = NULL, 
                  multiseason = NULL, f_col = NULL, f_ex = NULL, multi_init = NULL, f_auto = NULL,
                  augmented = FALSE, threads = NULL, f_meta = NULL,
                  ..., prior = NULL) {
  validate_no_time_series_terms(list(...)$autocor)
  metadata <- get_flocker_metadata(flocker_data)
  validate_packed_schema(flocker_data)
  if (!identical(metadata$data_role, "model_data")) {
    stop("Fitting requires model_data; new_data cannot be used for fitting.")
  }
  if (identical(metadata$type, "single")) {
    if (!is.null(threads)) {
      stop("Threading is not currently supported for rep-varying single-season models.")
    }
  }
  ### validate parameters
  validate_flock_params(f_occ, f_det, flocker_data, multiseason, f_col, 
                        f_ex, multi_init, f_auto, augmented, threads, f_meta)
  if (isTRUE(augmented)) {
    f_meta <- ~ 1
  }
  ### create final formulas
  if (!is.null(f_occ)) {
    f_occ_use <- set_formula_response(f_occ, quote(occ))
  }
  if (!is.null(f_col)) {
    f_col_use <- set_formula_response(f_col, quote(colo))
  }
  if (!is.null(f_ex)) {
    f_ex_use <- set_formula_response(f_ex, quote(ex))
  }
  if (!is.null(f_auto)) {
    f_auto_use <- set_formula_response(f_auto, quote(autologistic))
  }
  if (!is.null(f_meta)) {
    f_meta_use <- set_formula_response(f_meta, quote(Omega))
  }
  
  if (brms::is.brmsformula(f_det)) {
    detection_formula <- f_det$formula
    assertthat::assert_that(
      length(detection_formula) == 3L &&
        identical(detection_formula[[2L]], quote(det)),
      msg = paste0("When f_det is a brmsformula, the $formula element ",
                   "must be a detection formula beginning with `det ~`")
    )
  } else {
    detection_formula <- f_det
  }

  # f_det_use is type specific and is handled below
  
  if (metadata$type == "single") {
    f_det_use <- set_formula_response(
      detection_formula, quote(ff_y | vint(ff_unit_size, ff_Q)))
    if(brms::is.brmsformula(f_det)) {
      f_use <- f_det
      f_use$formula <- f_det_use
    } else {
      f_use <- brms::bf(f_det_use, f_occ_use)
    }
    family <- occupancy_single()
    code <- make_occupancy_single_lpmf()

  } else if (metadata$type == "single_C") {
    f_det_use <- set_formula_response(
      detection_formula, quote(ff_n_suc | vint(ff_n_trial)))
    if(brms::is.brmsformula(f_det)){
      f_use <- f_det
      f_use$formula <- f_det_use
    } else {
      f_use <- brms::bf(f_det_use, f_occ_use)
    }
    family <- occupancy_single_C()
    code <- make_occupancy_single_C_lpmf()
  } else if (metadata$type %in% c("twolevel_single", "augmented")) {
    f_det_use <- set_formula_response(
      detection_formula,
      quote(ff_y | vint(ff_group_size, ff_unit_size, ff_Q, ff_group_Q)))
    if (brms::is.brmsformula(f_det)) {
      f_use <- f_det
      f_use$formula <- f_det_use
      if (metadata$type == "augmented") f_use <- f_use + brms::lf(Omega ~ 1)
    } else {
      f_use <- brms::bf(f_det_use, f_occ_use, f_meta_use)
    }
    family <- if (metadata$type == "augmented") occupancy_augmented() else occupancy_twolevel_single()
    code <- if (metadata$type == "augmented") make_occupancy_augmented_lpmf() else
      make_occupancy_twolevel_single_lpmf()
  } else if (metadata$type == "multi") {
    f_det_use <- set_formula_response(
      detection_formula,
      quote(ff_y | vint(ff_series_size, ff_unit_size, ff_Q)))
    if (brms::is.brmsformula(f_det)) {
      f_use <- f_det
      f_use$formula <- f_det_use
    } else if (multiseason == "colex") {
      f_use <- if (multi_init == "explicit") brms::bf(f_det_use, f_occ_use, f_col_use, f_ex_use) else
        brms::bf(f_det_use, f_col_use, f_ex_use)
    } else {
      f_use <- if (multi_init == "explicit") brms::bf(f_det_use, f_occ_use, f_col_use, f_auto_use) else
        brms::bf(f_det_use, f_col_use, f_auto_use)
    }
    family <- if (multiseason == "colex") {
      if (multi_init == "explicit") occupancy_multi_colex() else occupancy_multi_colex_eq()
    } else {
      if (multi_init == "explicit") occupancy_multi_autologistic() else occupancy_multi_autologistic_eq()
    }
    code <- make_occupancy_multi_lpmf()
  } else {
    stop("Error: unhandled type. This should not happen; please report a bug.")
  }

  stanvars <- brms::stanvar(scode = code, block = "functions")
  if (output == "data") {
    return(flocker_fit_code_util(output, f_use, data = flocker_data$data,
      data2 = data2, family = family, stanvars = stanvars, threads = threads,
      prior = prior, ...))
  }

  available <- flocker_fit_code_util("prior", f_use, data = flocker_data$data,
    data2 = data2, family = family, stanvars = stanvars, threads = threads, ...)
  # Use brms' parameter table to find the modeled centered intercepts.
  intercepts <- available$class == "Intercept" & available$nlpar == "" &
    available$dpar %in% c("", "occ", "colo", "ex", "Omega", "autologistic")
  available$prior[intercepts] <- ifelse(available$dpar[intercepts] == "autologistic",
                                        "student_t(3, 3, 2)", "logistic(0, 1)")
  # Retain the brms default when it already matches the fixed scale.
  sd_prior <- "student_t(3, 0, 2.5)"
  sd_rows <- available$class %in% c("sd", "sds", "sdgp") &
    available$coef == "" & available$group == "" & available$prior != sd_prior
  available$prior[sd_rows] <- sd_prior
  lscale <- occupancy_lscale_priors(available, f_use, flocker_data$data, family,
    metadata, multi_init, data2 = data2, ...)
  lscale_rows <- lscale != available$prior
  available$prior <- lscale
  if (output == "prior") return(available)

  defaults <- available[intercepts | sd_rows | lscale_rows, ]
  if (nrow(defaults)) {
    defaults <- brms::set_prior(defaults$prior, class = defaults$class,
                               coef = defaults$coef,
                               resp = defaults$resp, dpar = defaults$dpar,
                               nlpar = defaults$nlpar)
    if (is.null(prior)) {
      prior <- defaults
    } else if (inherits(prior, "brmsprior")) {
      # Use brms' prior keys to detect an override and leave any duplicate
      # user specifications for brms to validate.
      overridden <- utils::tail(duplicated(rbind(prior, defaults)), nrow(defaults))
      prior <- rbind(prior, defaults[!overridden, , drop = FALSE])
    }
  }
  out <- flocker_fit_code_util(output, f_use, data = flocker_data$data,
    data2 = data2, family = family, stanvars = stanvars, threads = threads,
    prior = prior, ...)
  if (output == "model") {
    attr(out, "class") <- c(attr(out, "class"), "flocker_fit")
    attr(out, "data_type") <- metadata$type
    attr(out, "multiseason") <- multiseason
    attr(out, "multi_init") <- multi_init
    attr(out, "flocker_version") <- flocker_version()
    attr(out, "flocker_metadata") <- get_flocker_metadata(flocker_data)
  }
  out
}

#' Either fit a flocker model or output stancode or output standata
#' @param output one of "model", "code", "data", or "prior"
#' @param f_use brms formula
#' @param data brms data
#' @param data2 brms data2
#' @param family brms family
#' @param stanvars brms stanvars
#' @param threads brms threads
#' @param ... brms ...
#' @return output of brms::brm or brms::make_stancode or brms::make_standata
#' @noRd
flocker_fit_code_util <- function (
  output, f_use, data, data2, family, stanvars, threads = NULL, ...
 ) {
  if (!is.null(threads)){ # this covers the rep-constant case where
    # native brms threading is available
    if (output == "code") {
      out <- brms::make_stancode(f_use, 
                                 data = data,
                                 data2 = data2,
                                 family = family, 
                                 stanvars = stanvars,
                                 threads = threads,
                                 ...)
    } else if (output == "data") {
      out <- brms::make_standata(f_use, 
                                 data = data,
                                 data2 = data2,
                                 family = family, 
                                 stanvars = stanvars,
                                 threads = threads,
                                 ...)
    } else if (output == "model") {
      out <- brms::brm(
        f_use,
        data = data,
        data2 = data2,
        family = family,
        stanvars = stanvars,
        threads = threads,
        ...
      )
    } else if (output == "prior") {
      out <- brms::get_prior(
        f_use, 
        data = data,
        data2 = data2,
        family = family,
        stanvars = stanvars,
        threads = threads,
        ...
      )
    }
  } else {
    if (output == "code") {
      out <- brms::make_stancode(
        f_use,
        data = data,
        data2 = data2,
        family = family, 
        stanvars = stanvars,
        ...
      )
    } else if (output == "data") {
      out <- brms::make_standata(
        f_use,
        data = data,
        data2 = data2,
        family = family, 
        stanvars = stanvars,
        ...
      )
    } else if (output == "model") {
      out <- brms::brm(
        f_use,
        data = data,
        data2 = data2,
        family = family,
        stanvars = stanvars,
        ...
      )
    } else if (output == "prior") {
      out <- brms::get_prior(
        f_use,
        data = data,
        data2 = data2,
        family = family,
        stanvars = stanvars,
        ...
      )
    }
  }
  out
}
