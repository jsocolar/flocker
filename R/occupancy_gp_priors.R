# Packed rows at which each predictor enters the occupancy likelihood.
occupancy_gp_rows <- function(metadata, n, multi_init) {
  rows <- list(mu = seq_len(n), occ = metadata$unit_start)
  if (metadata$type == "single_C") rows$occ <- rows$mu
  if (metadata$type %in% c("twolevel_single", "augmented")) {
    rows$Omega <- metadata$group_start
  }
  if (metadata$type == "multi") {
    rows$mu <- which(!metadata$placeholder)
    rows$occ <- metadata$series_start
    transitions <- metadata$unit_start
    if (multi_init == "explicit") {
      transitions <- setdiff(transitions, metadata$series_start)
    }
    rows$colo <- rows$ex <- rows$autologistic <- transitions
  }
  rows
}

occupancy_lscale_priors <- function(available, formula, data, family, metadata,
                                    multi_init, data2 = NULL, ..., knots = NULL,
                                    drop_unused_levels = TRUE, autocor = NULL,
                                    sparse = NULL, cov_ranef = NULL) {
  candidates <- which(available$class == "lscale" & nzchar(available$coef))
  if (!length(candidates)) return(available$prior)

  # Use the GP coordinates prepared by brms, including its scaling and
  # factor contrasts. brms 2.22 moved these from the terms to the frame.
  api <- asNamespace("brms")
  formula <- get("validate_formula", api)(formula, family = family, data = data,
    autocor = autocor, sparse = sparse, cov_ranef = cov_ranef)
  terms <- brms::brmsterms(formula)
  data2 <- get("validate_data2", api)(data2, terms,
    get("get_data2_autocor", api)(formula), get("get_data2_cov_ranef", api)(formula))
  packed_names <- rownames(data)
  data <- get("validate_data", api)(data, terms, data2 = data2,
    knots = knots, drop_unused_levels = drop_unused_levels)
  if (!identical(rownames(data), packed_names)) {
    stop("GP formula processing changed the packed occupancy rows.")
  }
  rows <- occupancy_gp_rows(metadata, nrow(data), multi_init)
  has_frames <- exists("brmsframe", api, inherits = FALSE)
  predictors <- terms
  if (has_frames) predictors <- get("brmsframe", api)(terms, data)
  nlpar_uses <- lapply(terms$dpars, occupancy_gp_nlpars, nlpars = terms$nlpars)
  adjusted <- available$prior

  for (component in c(predictors$dpars, predictors$nlpars)) {
    prefix <- get("check_prefix", api)(component)
    matches <- candidates[available$dpar[candidates] == prefix$dpar &
                            available$nlpar[candidates] == prefix$nlpar]
    if (!length(matches)) next
    if (nzchar(prefix$nlpar)) {
      uses <- vapply(nlpar_uses, function(pars) prefix$nlpar %in% pars, logical(1))
      active <- unique(unlist(rows[names(uses)[uses]], use.names = FALSE))
    } else {
      active <- rows[[if (nzchar(prefix$dpar)) prefix$dpar else "mu"]]
    }
    if (length(active) == nrow(data)) next

    if (has_frames) {
      gp <- component$frame$gp
      gp_data <- component$sdata$gp
    } else {
      gp <- get("tidy_gpef", api)(component, data)
      gp_data <- get("data_gp", api)(component, data, internal = TRUE)
    }
    stem <- get("combine_prefix", api)(component)
    if (nzchar(stem)) stem <- paste0("_", stem)
    for (i in seq_len(nrow(gp))) {
      keys <- gp$sfx2[[i]]
      for (j in seq_len(nrow(keys))) {
        suffix <- paste0(stem, "_", i)
        if (length(gp$cons[[i]])) suffix <- paste0(suffix, "_", j)
        coords <- as.matrix(gp_data[[paste0("Xgp_prior", suffix)]])
        gp_rows <- gp_data[[paste0("Igp", suffix)]]
        if (is.null(gp_rows)) gp_rows <- seq_len(nrow(data))
        in_use <- gp_rows %in% active
        index <- gp_data[[paste0("Jgp", suffix)]]
        if (is.null(index)) index <- seq_along(gp_rows)
        active_coords <- unique(coords[index[in_use], , drop = FALSE])
        if (nrow(active_coords) == nrow(unique(coords))) next
        for (k in seq_len(ncol(keys))) {
          row <- matches[available$coef[matches] == keys[j, k]]
          if (!length(row)) next
          x <- if (gp$iso[i]) active_coords else active_coords[, k, drop = FALSE]
          adjusted[row] <- brms_gp_distance_prior(x)
        }
      }
    }
  }
  adjusted
}

# An auxiliary nonlinear predictor can be shared across components or can
# feed another nonlinear predictor. Use the union of their relevant rows.
occupancy_gp_nlpars <- function(component, nlpars) {
  used <- component$used_nlpars
  unique(c(used, unlist(lapply(nlpars[used], occupancy_gp_nlpars, nlpars = nlpars))))
}

# Calibrate in the original GP's units. The auxiliary brms model just asks
# for its default on the supplied coordinates, with rescaling disabled.
brms_gp_distance_prior <- function(coords) {
  coords <- as.data.frame(unique(coords))
  # The two target quantiles cannot be calibrated from a single distance.
  if (nrow(coords) < 3L) return("normal(0, 0.5)")
  names(coords) <- paste0("x", seq_len(ncol(coords)))
  gp <- as.call(c(list(quote(gp)), lapply(names(coords), as.name), scale = FALSE))
  formula <- stats::as.formula(call("~", quote(y), gp))
  coords$y <- 0
  tab <- withCallingHandlers(brms::get_prior(formula, data = coords), warning = function(w) {
    # brms's optimizer can try out-of-range parameters before it converges.
    if (identical(conditionMessage(w), "NaNs produced")) invokeRestart("muffleWarning")
  })
  tab$prior[tab$class == "lscale" & nzchar(tab$coef)]
}
