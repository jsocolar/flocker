# Build the same visit and unit indices used by post-processing. The temporary
# grid describes which rows to pack. Its values are discarded after packing.
make_flocker_prediction_data_ <- function(unit_covs, layout, type,
                                          level2_group, level2_covs, model,
                                          n_visits, species) {
  multi <- type == "multi"
  unit_tables <- if (multi) unit_covs else list(unit_covs)
  n_unit <- layout$n_unit
  n_season <- layout$n_season
  event_covs <- layout$event_covs
  has_visits <- !is.null(n_visits) || !is.null(event_covs)
  visited <- layout$visited
  if (is.null(visited)) {
    # Without visits, pack one row per state for occupancy/abundance predictors.
    if (is.null(n_visits)) n_visits <- 1L
    n_visits <- matrix(n_visits, n_unit, n_season)
    visited <- array(FALSE, c(n_unit, max(n_visits), n_season))
    for (season in seq_len(n_season)) {
      visited[, , season] <- outer(n_visits[, season], seq_len(dim(visited)[2L]), `>=`)
    }
  }
  n_rep <- dim(visited)[2L]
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
