# Build the same visit and unit indices used by post-processing. The temporary
# grid describes which rows to pack. Its values are discarded after packing.
make_flocker_prediction_data_ <- function(unit_covs, event_covs, type,
                                          level2_group, level2_covs, model,
                                          n_visits, species) {
  if (!is.character(type) || length(type) != 1L ||
      !type %in% flocker_data_input_types()) {
    stop("Invalid type for prediction data.")
  }
  if (!is.null(species) &&
      (type != "augmented" || !is.character(species) || !length(species) ||
       anyNA(species) || any(!nzchar(species)) || anyDuplicated(species))) {
    stop("species must contain unique, nonempty species names for augmented predictions.")
  }
  multi <- type == "multi"
  unit_tables <- if (multi) unit_covs else list(unit_covs)
  if (!is.null(unit_covs)) {
    if (!is.list(unit_tables) || is.data.frame(unit_tables) || !length(unit_tables) ||
        !all(vapply(unit_tables, is.data.frame, logical(1)))) {
      stop(if (multi) "unit_covs must be a list of data frames, one per season."
           else "unit_covs must be a data frame.")
    }
    unit_columns <- lapply(unit_tables[[1L]], class)
    for (table in unit_tables) {
      if (!identical(dim(table), dim(unit_tables[[1L]])) ||
          !identical(lapply(table, class), unit_columns)) {
        stop("Seasonal unit_covs must have the same dimensions, column names and types.")
      }
      if (anyNA(table)) stop("A unit covariate contains missing values.")
    }
  }
  if (!is.null(event_covs)) {
    if (!is.null(n_visits)) {
      stop("Omit n_visits when supplying event_covs. The nonmissing entries in event_covs define the visits.",
           call. = FALSE)
    }
    if (!is_named_list(event_covs) || anyNA(names(event_covs))) {
      stop("event_covs must be a named list or NULL.")
    }
    event_covs <- lapply(event_covs, function(x) if (is.data.frame(x)) as.matrix(x) else x)
    event_dim <- dim(event_covs[[1L]])
    expected_rank <- if (multi) 3L else 2L
    if (length(event_dim) != expected_rank) {
      stop(if (multi) "event_covs must contain site-by-visit-by-season arrays."
           else "event_covs must contain unit-by-visit matrices.")
    }
    if (!all(vapply(event_covs, function(x) identical(dim(x), event_dim), logical(1)))) {
      stop("All event_covs must have the same dimensions.")
    }
  }
  unit_names <- if (is.null(unit_covs)) NULL else names(unit_tables[[1L]])
  covariate_names <- c(unit_names, names(event_covs))
  if (anyDuplicated(covariate_names) || anyNA(covariate_names) ||
      any(!nzchar(covariate_names))) {
    stop("Unit and event covariate names must be unique and nonempty.")
  }
  if (any(grepl(paste(flocker_reserved(), collapse = "|"), covariate_names))) {
    stop("Unit or event covariates use reserved flocker names.")
  }
  if (type == "twolevel_single") {
    validate_twolevel_covariates(
      unit_covs, event_covs, level2_group, level2_covs, newdata_checks = TRUE
    )
  }
  if (is.null(unit_covs) && is.null(event_covs)) {
    stop("With obs = NULL, supply unit_covs or event_covs to define the prediction units.")
  }

  n_unit <- if (is.null(unit_covs)) event_dim[1L] else nrow(unit_tables[[1L]])
  n_season <- if (!multi) 1L else if (is.null(unit_covs)) event_dim[3L] else length(unit_tables)
  has_visits <- !is.null(n_visits) || !is.null(event_covs)
  if (n_unit < 1L || n_season < 1L) stop("Prediction data need at least one unit and season.")
  if (!is.null(event_covs) &&
      (event_dim[1L] != n_unit || (multi && event_dim[3L] != n_season))) {
    stop("unit_covs and event_covs must describe the same units and seasons.")
  }

  if (is.null(event_covs)) {
    # Without visits, pack one row per state for occupancy/abundance predictors.
    if (is.null(n_visits)) n_visits <- 1L
    if (!is.numeric(n_visits) || !length(n_visits) || anyNA(n_visits) ||
        any(!is.finite(n_visits) | n_visits < 1 | n_visits > .Machine$integer.max |
            n_visits != floor(n_visits))) {
      stop("n_visits must contain positive integers.")
    }
    if (is.null(dim(n_visits)) && length(n_visits) %in% c(1L, n_unit)) {
      n_visits <- matrix(n_visits, n_unit, n_season)
    } else if (!multi || !identical(dim(n_visits), c(n_unit, n_season))) {
      stop("n_visits must be a scalar, one count per unit, or a unit-by-season matrix for multiseason data.")
    }
    n_rep <- max(n_visits)
    visited <- array(FALSE, c(n_unit, n_rep, n_season))
    for (season in seq_len(n_season)) {
      visited[, , season] <- outer(n_visits[, season], seq_len(n_rep), `>=`)
    }
  } else {
    n_rep <- event_dim[2L]
    visit_mask <- !is.na(as.vector(event_covs[[1L]]))
    if (any(vapply(event_covs, function(x) !identical(!is.na(as.vector(x)), visit_mask),
                   logical(1)))) {
      stop("If any event covariate has an `NA` at a visit, all event covariates must have an `NA` at that visit.")
    }
    if (!any(visit_mask)) stop("`event_covs`, if supplied, must provide covariate values for at least one visit in the data.")
    visited <- array(visit_mask, c(n_unit, n_rep, n_season))
    if (any(!visited[, -n_rep, , drop = FALSE] & visited[, -1L, , drop = FALSE])) {
      stop("Unsampled visits in event_covs must be trailing within each unit and season.")
    }
    if (!multi && any(!visited[, 1L, ])) {
      stop("In single-season data, `event_covs` must provide covariate values for at least one visit per unit.")
    }
  }
  event_dimnames <- dimnames(event_covs[[1L]])
  site_names <- event_dimnames[[1L]]
  if (is.null(site_names) && !is.null(unit_covs) && .row_names_info(unit_tables[[1L]], 1L) > 0L) {
    site_names <- rownames(unit_tables[[1L]])
  }
  season_names <- if (multi) event_dimnames[[3L]]
  if (multi && is.null(season_names)) season_names <- names(unit_tables)
  grid <- array(ifelse(visited, 0L, NA_integer_), c(n_unit, n_rep, n_season),
                list(site_names, event_dimnames[[2L]], season_names))
  if (!multi) grid <- matrix(grid, n_unit, n_rep, dimnames = dimnames(grid)[1:2])

  out <- switch(type,
    multi = make_flocker_data_dynamic_(grid, unit_covs, event_covs, newdata_checks = TRUE,
                                       retain_all_seasons = TRUE),
    twolevel_single = make_flocker_data_twolevel_single_(
      grid, unit_covs, event_covs, level2_group, level2_covs, newdata_checks = TRUE
    ),
    make_flocker_data_static_(grid, unit_covs, event_covs, newdata_checks = TRUE,
                              model = model, has_obs = FALSE)
  )
  if (type == "augmented") {
    # Expand the site layout once the fitted species pool is available.
    out$metadata$type <- "augmented"
    out$metadata$prediction_species <- species
  }
  mark_prediction_data(out, has_visits)
}

mark_prediction_data <- function(out, has_visits) {
  out$data[c("ff_y", "ff_Q", "ff_group_Q")] <- NULL
  out$metadata$data_role <- "prediction_data"
  out$metadata$has_visits <- has_visits
  out
}

resolve_prediction_data <- function(fit, new_data) {
  if (!is_prediction_data(new_data) || new_data$metadata$type != "augmented") return(new_data)
  metadata <- new_data$metadata
  fit_metadata <- get_flocker_metadata(fit)
  group_names <- get_level2_group_names(fit$data, fit_metadata, "augmented")
  species <- metadata$prediction_species
  species_idx <- seq_along(group_names)
  if (!is.null(species)) {
    species_idx <- match(species, group_names)
    ambiguous <- group_names[duplicated(group_names)]
    unmatched <- species[is.na(species_idx) | species %in% ambiguous]
    if (length(unmatched)) {
      stop("Species must match unique fitted species names: ", paste(unmatched, collapse = ", "))
    }
  }
  species_ids <- as.character(fit$data$ff_species[fit_metadata$group_start])[species_idx]
  positions <- metadata$original_to_packed
  grid <- array(ifelse(is.na(positions), NA_integer_, 0L),
                c(dim(positions), length(species_idx)),
                c(dimnames(positions), list(group_names[species_idx])))
  site_covs <- new_data$data[metadata$unit_start, metadata$unit_covs, drop = FALSE]
  event_covs <- lapply(new_data$data[metadata$event_covs], function(x) {
    out <- x[positions]
    dim(out) <- dim(positions)
    out
  })
  out <- pack_augmented_data(grid, site_covs, event_covs, species_ids, newdata_checks = TRUE)
  mark_prediction_data(out, metadata$has_visits)
}
