ppc_test_fit <- function(data) {
  structure(list(data = data$data),
            class = c("brmsfit", if (is_nmix_data(data)) "nmix_fit" else "flocker_fit"),
            flocker_metadata = data$metadata, data_type = data$metadata$type)
}

test_that("check help lists configured checks without a fitted model", {
  expect_output(pp_check_flocker(check = "help"), "detection_history()", fixed = TRUE)
})

test_that("custom discrepancies receive only the covariate arguments they declare", {
  obs <- rbind(c(1, 0), c(1, NA))
  fit <- ppc_test_fit(make_nmix_data(obs, unit_covs = data.frame(x = c(4, 6)),
                                     event_covs = list(effort = obs + 1), quiet = TRUE))
  local_mocked_bindings(
    validate_flocker_draw_ids = function(fit, draw_ids) draw_ids,
    predict_nmix = function(...) array(obs * 2, c(dim(obs), 1L))
  )
  response_only <- function(obs, column) sum(obs[, column], na.rm = TRUE)
  result <- pp_check_flocker(fit, response_only, draw_ids = 1,
                             discrepancy_args = list(column = 1))
  expect_equal(result$observed, c(statistic = 2))
  expect_equal(unname(result$replicated), matrix(4))

  event_only <- function(obs, event_covs) {
    c(sum(obs, na.rm = TRUE), sum(event_covs$effort, na.rm = TRUE))
  }
  result <- pp_check_flocker(fit, event_only, draw_ids = 1)
  expect_equal(result$observed, c(statistic_1 = 2, statistic_2 = 5))
  expect_equal(unname(result$replicated), matrix(c(4, 5), nrow = 1))
  expect_identical(result, pp_check_flocker(fit, event_only, draw_ids = 1,
                                              discrepancy_args = NULL))
  expect_identical(result, pp_check_flocker(fit, event_only, draw_ids = 1,
                                              discrepancy_args = list()))

  expect_error(pp_check_flocker(fit, function(unit_covs) 1, draw_ids = 1),
               "must declare an obs argument")
  changing_length <- function(obs) seq_len(sum(obs, na.rm = TRUE))
  expect_error(pp_check_flocker(fit, changing_length, draw_ids = 1),
               "same length and names")
  changing_names <- function(obs) stats::setNames(1, as.character(sum(obs, na.rm = TRUE)))
  expect_error(pp_check_flocker(fit, changing_names, draw_ids = 1),
               "same length and names")
})

test_that("custom distributions compare replicate histograms and observed values", {
  scalar <- structure(list(observed = c(total = 3),
                           replicated = matrix(c(1, 3, 6, NA), ncol = 1)),
                      class = "flocker_pp_check")
  default <- ggplot2::ggplot_build(plot(scalar))
  expect_length(default$data, 3)
  histogram <- ggplot2::ggplot_build(plot(scalar, style = "distribution"))
  expect_equal(nrow(histogram$layout$layout), 1)
  expect_equal(sum(histogram$data[[1L]]$count), 3)
  expect_equal(histogram$data[[2L]]$xintercept, 3)

  vector <- scalar
  vector$observed <- c(total = 3, maximum = 25)
  vector$replicated <- cbind(scalar$replicated, c(24, 25, 30, 35))
  histogram <- ggplot2::ggplot_build(plot(vector, style = "distribution"))
  expect_identical(as.character(histogram$layout$layout$statistic), c("total", "maximum"))
  expect_equal(histogram$data[[2L]]$xintercept, c(3, 25))
})

test_that("configured checks prepare once and share the discrepancy pipeline", {
  obs <- rbind(c(1, 0), c(1, NA))
  fit <- ppc_test_fit(make_nmix_data(obs, quiet = TRUE))
  prepared <- 0L
  config <- structure(function(data) {
    prepared <<- prepared + 1L
    sampled <- !is.na(data$obs)
    list(name = "sampled_total", details = list(visits = sum(sampled)),
         statistic = function(obs) sum(obs[sampled]))
  }, class = "flocker_ppc_config")
  local_mocked_bindings(
    validate_flocker_draw_ids = function(fit, draw_ids) draw_ids,
    predict_nmix = function(...) array(c(obs, obs * 2), c(dim(obs), 2L))
  )
  result <- pp_check_flocker(fit, config, draw_ids = 1:2)
  expect_identical(prepared, 1L)
  expect_identical(result$details$visits, 3L)
  expect_equal(result$observed, c(statistic = 2))
  expect_equal(result$replicated[, 1L], c(draw_1 = 2, draw_2 = 4))
})

test_that("ordered histories use disjoint cohorts and trim rare extra visits", {
  make_obs <- function(effort) {
    obs <- outer(effort, seq_len(max(effort)), function(x, y) ifelse(x >= y, 0, NA))
    obs[1:2, 1:4] <- rbind(c(1, 1, 0, 0), c(1, 0, 0, 1))
    obs
  }
  obs <- make_obs(c(rep(4, 100), rep(5, 3)))
  check <- detection_history()
  spec <- prepare_ppc_check(check, list(obs = obs, type = "single"))
  expect_equal(spec$details$cohorts, data.frame(visits = 4, units = 103, visits_trimmed = 3))
  expect_equal(spec$statistic(obs)[c("4:1100", "4:1001")], c("4:1100" = 1, "4:1001" = 1))
  obs <- make_obs(c(rep(4, 100), rep(3, 3)))
  spec <- prepare_ppc_check(check, list(obs = obs, type = "single"))
  expect_equal(spec$details$cohorts$units, 100)
  expect_equal(spec$details$n_excluded, 3)

  obs <- make_obs(c(rep(4, 6), rep(3, 30), rep(2, 80)))
  spec <- prepare_ppc_check(check, list(obs = obs, type = "single"))
  expect_equal(spec$details$cohorts$visits, c(3, 2))
  expect_equal(spec$details$cohorts$units, c(36, 80))
  expect_equal(spec$details$cohorts$visits_trimmed, c(6, 0))
  expect_error(prepare_ppc_check(detection_history(4, 4), list(obs = obs, type = "single")),
               "No detection-history cohort")
  expect_equal(prepare_ppc_check(detection_history(4, 4, 1), list(obs = obs, type = "single"))$
                 details$cohorts$units, 6)
})

test_that("the built-in history check compares observed and predictive counts", {
  obs <- rbind(c(1, 1, 0, 0), c(1, 0, 0, 1), c(0, 0, 0, NA))
  fit <- ppc_test_fit(make_flocker_data(obs, event_covs = list(x = obs), quiet = TRUE))
  draws <- c(3, 1)
  simulated <- array(rep(obs, 2), c(dim(obs), 2))
  simulated[2, , 1] <- c(1, 1, 0, 0)
  local_mocked_bindings(
    validate_flocker_draw_ids = function(fit, draw_ids) draw_ids,
    predict_flocker = function(flocker_fit, draw_ids, history_condition, new_data) {
      expect_identical(draw_ids, draws)
      expect_false(history_condition)
      simulated
    }
  )
  result <- pp_check_flocker(fit, detection_history(min_cohort = 1),
                            draw_ids = draws, ndraws = 999)
  expect_equal(result$observed[c("4:1100", "4:1001", "4:1111", "3:000")],
               c("4:1100" = 1, "4:1001" = 1, "4:1111" = 0, "3:000" = 1))
  expect_equal(result$replicated[, "4:1100"], c(draw_3 = 2, draw_1 = 1))
  expect_equal(rowSums(result$replicated), c(draw_3 = 3, draw_1 = 3))
  expect_s3_class(plot(result), "flocker_ppc_distribution")
  intervals <- plot(result, style = "interval")
  expect_s3_class(intervals, "ggplot")
  bars <- ggplot2::ggplot_build(intervals)$data[[1L]]
  expect_true(all(bars$ymax - bars$ymin <= 0.2))
  expect_equal(length(unique(bars$PANEL)), 2)

  # Omitting the check is equivalent to configuring it with default settings.
  full_obs <- obs[rep(1, 10), ]
  full_fit <- ppc_test_fit(make_flocker_data(
    full_obs, event_covs = list(x = full_obs), quiet = TRUE
  ))
  simulated <- array(rep(full_obs, 2), c(dim(full_obs), 2))
  expect_identical(pp_check_flocker(full_fit, draw_ids = draws),
                   pp_check_flocker(full_fit, detection_history(), draw_ids = draws))
  expect_error(pp_check_flocker(full_fit, check = "detection_history", draw_ids = draws),
               "check must be a built-in check configuration")
})

test_that("a custom N-mixture discrepancy receives original covariates and extra inputs", {
  obs <- matrix(c(1, 3, 0, NA), 2,
                dimnames = list(c("oak", "ash"), c("early", "late")))
  units <- data.frame(habitat = c("wood", "grass"), row.names = rownames(obs))
  events <- list(effort = obs + 1)
  new_data <- make_nmix_data(obs, units, events, quiet = TRUE)
  expected_data <- new_data
  fit <- ppc_test_fit(new_data)
  calls <- 0L
  discrepancy <- function(obs, unit_covs, event_covs, sites) {
    calls <<- calls + 1L
    expect_identical(dimnames(obs), dimnames(events$effort))
    expect_equal(unit_covs, units)
    expect_equal(event_covs, events)
    c(total = sum(obs[sites, ], na.rm = TRUE), maximum = max(obs[sites, ], na.rm = TRUE))
  }
  local_mocked_bindings(
    validate_flocker_draw_ids = function(fit, draw_ids) if (is.null(draw_ids)) 1:3 else draw_ids,
    predict_nmix = function(nmix_fit, draw_ids, history_condition, new_data) {
      expect_true(history_condition)
      expect_identical(new_data, expected_data)
      array(obs * 2, c(dim(obs), length(draw_ids)))
    }
  )
  result <- pp_check_flocker(fit, discrepancy, ndraws = 1,
                            new_data = new_data, history_condition = TRUE,
                            discrepancy_args = list(sites = "ash"))
  expect_equal(calls, 2L)
  expect_equal(result$observed, c(total = 3, maximum = 3))
  expect_equal(unname(result$replicated), matrix(c(6, 6), nrow = 1))
  expect_error(pp_check_flocker(fit, discrepancy, discrepancy_args = list(obs = obs)),
               "named list")
  scheduled <- make_nmix_data(unit_covs = units, n_visits = 2)
  expect_error(pp_check_flocker(fit, discrepancy, new_data = scheduled),
               "requires observed histories")
})

test_that("ordered histories reduce observed and predicted N-mixture counts to detections", {
  obs <- rbind(c(2, 0, 8), c(0, 7, 1), c(4, 0, NA))
  fit <- ppc_test_fit(make_nmix_data(obs, quiet = TRUE))
  simulated <- rbind(c(9, 0, 3), c(0, 2, 0), c(0, 6, NA))
  local_mocked_bindings(
    validate_flocker_draw_ids = function(fit, draw_ids) draw_ids,
    predict_nmix = function(...) array(simulated, c(dim(obs), 1L))
  )
  result <- pp_check_flocker(fit, detection_history(min_cohort = 1), draw_ids = 1)
  expect_equal(result$observed[c("3:101", "3:011", "2:10")],
               c("3:101" = 1, "3:011" = 1, "2:10" = 1))
  expect_equal(unname(result$replicated[1, c("3:101", "3:010", "2:01")]), rep(1, 3))
  expect_identical(result$details$cohorts$units, c(2L, 1L))
})

test_that("rep-constant checks require compatible metadata and ordered visits", {
  obs <- rbind(c(0, 1), c(1, NA))
  fit <- ppc_test_fit(make_flocker_data(obs, quiet = TRUE))
  attr(fit, "flocker_metadata")$original_obs <- NULL
  expect_error(pp_check_flocker(fit), "rep-constant single-season fits from flocker versions prior to 2\\.0")
  expect_error(pp_check_flocker(fit, function(obs) sum(obs)), "rep-constant single-season fits from flocker versions prior to 2\\.0")

  attr(fit, "flocker_metadata")$schema_version <- NULL
  expect_error(pp_check_flocker(fit), "Incompatible rep-constant single-season")
})

test_that("rep-constant checks use retained histories from fits and new data", {
  obs <- rbind(oak = c(1L, 1L, 0L, 0L), ash = c(1L, 0L, 0L, 1L),
               elm = c(0L, 1L, 0L, NA_integer_))
  colnames(obs) <- paste0("visit", 1:4)
  new_data <- make_flocker_data(obs, newdata_checks = TRUE, quiet = TRUE)
  fit <- ppc_test_fit(make_flocker_data(obs, quiet = TRUE))
  local_mocked_bindings(
    validate_flocker_draw_ids = function(fit, draw_ids) draw_ids,
    predict_flocker = function(...) array(obs, c(dim(obs), 1L))
  )
  check <- detection_history(min_cohort = 1)
  expected <- pp_check_flocker(fit, check, draw_ids = 1)
  expect_equal(expected$observed[c("4:1100", "4:1001", "3:010")],
               c("4:1100" = 1, "4:1001" = 1, "3:010" = 1))
  expect_equal(expected$observed, expected$replicated[1, ])

  attr(fit, "flocker_metadata")$original_obs <- NULL
  expect_identical(pp_check_flocker(fit, check, draw_ids = 1, new_data = new_data), expected)
  first_visit <- function(obs, unit_covs, event_covs) {
    expect_identical(dimnames(obs), dimnames(new_data$metadata$original_obs))
    sum(obs[, "visit1"])
  }
  expect_equal(pp_check_flocker(fit, first_visit, draw_ids = 1, new_data = new_data)$observed,
               c(statistic = 2))
})

test_that("large cohorts keep histories seen in either dataset", {
  obs <- rbind(c(1, 1, rep(0, 28)), c(1, rep(0, 28), 1))
  spec <- prepare_ppc_check(detection_history(30, 30, 1), list(obs = obs, type = "single"))
  counts <- spec$statistic(obs)
  simulated <- spec$statistic(obs[c(1, 1), ])
  out <- spec$align(counts, list(simulated))
  expect_equal(out$observed[names(counts)], counts)
  expect_equal(unname(out$replicated[, names(counts), drop = FALSE]),
               matrix(c(0, 2), nrow = 1))
})

test_that("augmented histories ignore pseudospecies and retain site-level covariates", {
  obs <- array(rep(c(1, 0, 0, 1, 0, 0), 2), c(2, 3, 2),
               dimnames = list(c("a", "b"), c("early", "mid", "late"), c("owl", "hawk")))
  obs[1, 3, ] <- NA
  events <- factor(rep(c("day", "night"), 3))
  dim(events) <- c(2, 3)
  events[1, 3] <- NA
  units <- data.frame(x = c(4, 7), row.names = c("a", "b"))
  data <- make_flocker_data(obs, units, type = "augmented", n_aug = 2, quiet = TRUE,
                            event_covs = list(time = events))
  out <- ppc_observed_data(data)
  expect_identical(dimnames(out$obs)[[3]],
                   c("owl", "hawk", "pseudospecies1", "pseudospecies2"))
  expect_identical(as.vector(out$event_covs$time), as.vector(events))
  expect_true(is.factor(out$event_covs$time))
  expect_identical(out$unit_covs, units)
  spec <- prepare_ppc_check(detection_history(min_cohort = 1), out)
  expect_equal(spec$details$cohorts$units, c(2, 2))
  expect_equal(spec$statistic(out$obs), c("3:010" = 2, "2:10" = 2))
})

test_that("a two-level discrepancy can receive group covariates in group order", {
  obs <- rbind(c(1, 0), c(1, 1), c(0, 1), c(0, 0))
  units <- data.frame(region = factor(c("north", "south", "north", "south"),
                                      levels = c("south", "north")))
  groups <- data.frame(region = units$region[1:2], area = c(10, 20))
  formatted <- make_flocker_data(obs, units, type = "twolevel_single",
                                 level2_group = "region", level2_covs = groups, quiet = TRUE)
  # The fitted model frame can drop the grouping column when formulas omit it.
  fit <- ppc_test_fit(formatted)
  fit$data$region <- NULL
  local_mocked_bindings(
    validate_flocker_draw_ids = function(fit, draw_ids) draw_ids,
    predict_flocker = function(...) array(obs, c(dim(obs), 1L))
  )
  discrepancy <- function(obs, unit_covs, event_covs, level2_covs) {
    expect_identical(unit_covs$region, units$region)
    expect_identical(as.character(level2_covs$region), c("south", "north"))
    expect_identical(level2_covs$area, c(20, 10))
    c(weighted = sum(rowSums(obs) * level2_covs$area[match(unit_covs$region,
                                                         level2_covs$region)]))
  }
  result <- pp_check_flocker(fit, discrepancy, draw_ids = 1)
  expect_equal(result$observed, c(weighted = 60))
  expect_equal(result$replicated, matrix(60, 1, 1,
                                         dimnames = list("draw_1", "weighted")))

  legacy <- function(obs, unit_covs, event_covs) sum(unit_covs$area)
  expect_equal(pp_check_flocker(fit, legacy, draw_ids = 1)$observed, c(statistic = 60))

  groups$area <- c(100, 200)
  new_data <- make_flocker_data(obs, units, type = "twolevel_single",
                               level2_group = "region", level2_covs = groups,
                               newdata_checks = TRUE, quiet = TRUE)
  group_total <- function(obs, unit_covs, event_covs, level2_covs) sum(level2_covs$area)
  expect_equal(pp_check_flocker(fit, group_total, draw_ids = 1, new_data = new_data)$observed,
               c(statistic = 300))
  grouped <- pp_check_flocker(fit, group_total, draw_ids = 1, new_data = new_data, by = "region")
  expect_equal(grouped$observed, c("north: statistic" = 100, "south: statistic" = 200))
  expect_error(pp_check_flocker(fit, group_total, draw_ids = 1,
                                discrepancy_args = list(level2_covs = groups)),
               "other than obs, unit_covs, event_covs, and level2_covs")
})

test_that("spatial join counts compare positive pairs within distance bands", {
  skip_if_not_installed("sf")
  skip_if_not_installed("geosphere")
  obs <- rbind(c(2, 0), c(0, 3), c(1, 0), c(0, NA))
  xy <- sf::st_as_sf(data.frame(lon = c(0, .008, .024, .032), lat = 0),
                     coords = c("lon", "lat"), crs = 4326)
  fit <- ppc_test_fit(make_nmix_data(obs, quiet = TRUE))
  simulated <- rbind(c(4, 0), c(0, 0), c(1, 0), c(1, NA))
  simulated_fewer <- simulated
  simulated_fewer[4, 1] <- 0
  local_mocked_bindings(
    validate_flocker_draw_ids = function(fit, draw_ids) draw_ids,
    predict_nmix = function(...) array(c(simulated, simulated_fewer), c(dim(obs), 2L))
  )
  result <- pp_check_flocker(fit, spatial_join_counts(xy, c(1, 3)), draw_ids = 1:2)
  expect_equal(result$observed, c("0 to 1" = NA_real_, "1 to 3" = 1))
  expect_equal(unname(result$replicated),
               rbind(c(NA_real_, -1), c(-1 / sqrt(2), 1)))
  expect_identical(result$details$statistic, "standardized")
  expect_equal(result$details$joins$raw_count, c(1, 2))

  raw <- pp_check_flocker(fit, spatial_join_counts(xy, c(1, 3), statistic = "raw"),
                          draw_ids = 1:2)
  expect_equal(raw$observed, c("0 to 1" = 1, "1 to 3" = 2))
  expect_equal(unname(raw$replicated), rbind(c(1, 1), c(0, 1)))
  expect_equal(raw$details$joins, result$details$joins)
  expect_equal(result$details$joins$pairs, c(2, 3))
  expect_equal(result$details$joins$detected_units, c(3, 3))
  expect_identical(result$details$joins$statistic, names(result$observed))
  expect_equal(result$details$joins$lower, c(0, 1))
  expect_equal(result$details$joins$upper, c(1, 3))
  expect_error(spatial_join_counts(xy, c(0, 1)), "strictly increasing, finite, and positive")
  expect_output(pp_check_flocker(check = "help"), "spatial_join_counts()", fixed = TRUE)
})

test_that("spatial joins group units without counting cross-group neighbors", {
  skip_if_not_installed("sf")
  skip_if_not_installed("geosphere")
  obs <- rbind(c(1, 0), c(1, 1), c(0, 0), c(0, 1))
  xy <- sf::st_as_sf(data.frame(lon = c(0, .008, 0, .008), lat = 0),
                     coords = c("lon", "lat"), crs = 4326)
  unit_covs <- data.frame(species = c("owl", "owl", "hawk", "hawk"))
  data <- list(obs = obs, unit_covs = unit_covs, type = "single_C")
  check <- spatial_join_counts(xy, 1, by = "species", statistic = "raw")
  setup <- prepare_ppc_check(check, data)
  expect_equal(setup$statistic(obs), c("hawk: 0 to 1" = 0, "owl: 0 to 1" = 1))
  expect_equal(setup$details$joins$pairs, c(1, 1))
  empty <- prepare_ppc_check(spatial_join_counts(xy, 0.5, by = "species"), data)
  expect_equal(empty$details$joins$pairs, c(0, 0))
  expect_false(any(empty$details$joins$supported))
  expect_error(prepare_ppc_check(spatial_join_counts(xy, 1, by = "missing"), data),
               "unavailable for grouping")
})

test_that("spatial joins use sf columns and check agreement with unit covariates", {
  skip_if_not_installed("sf")
  skip_if_not_installed("geosphere")
  obs <- matrix(c(1, 1, 0, 1, NA), ncol = 1)
  habitat <- c("woodland", "woodland", "grassland", "grassland", NA)
  locations <- sf::st_as_sf(data.frame(lon = c(0, .008, 0, .008, 0), lat = 0, habitat),
                            coords = c("lon", "lat"), crs = 4326)
  data <- list(obs = obs, type = "single_C")
  check <- spatial_join_counts(locations, 1, by = "habitat", statistic = "raw")
  setup <- prepare_ppc_check(check, data)
  expected <- c("grassland: 0 to 1" = 0, "woodland: 0 to 1" = 1)
  expect_equal(setup$statistic(obs), expected)
  expect_equal(setup$details$joins$pairs, c(1, 1))

  data$unit_covs <- data.frame(habitat = factor(c(habitat[1:4], "unused")))
  expect_equal(prepare_ppc_check(check, data)$statistic(obs), expected)
  data$unit_covs$habitat[1L] <- "grassland"
  expect_error(prepare_ppc_check(check, data),
               "unit covariate and sf column 'habitat' disagree at surveyed units")

  locations$habitat[1L] <- NA_character_
  check_missing <- spatial_join_counts(locations, 1, by = "habitat")
  expect_error(prepare_ppc_check(check_missing, list(obs = obs, type = "single_C")),
               "grouping variable has missing values at surveyed units")
})

test_that("spatial joins use recorded species and count dynamic seasons separately", {
  skip_if_not_installed("sf")
  skip_if_not_installed("geosphere")
  obs <- array(c(1, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0), c(2, 2, 3),
               dimnames = list(c("one", "two"), NULL, c("owl", "hawk", "pseudospecies1")))
  xy <- sf::st_sfc(sf::st_point(c(0, 0)), sf::st_point(c(.008, 0)), crs = 4326)
  check <- spatial_join_counts(xy, 1, statistic = "raw")
  setup <- prepare_ppc_check(check, list(obs = obs, type = "augmented"))
  expect_equal(setup$statistic(obs), c("owl: 0 to 1" = 1, "hawk: 0 to 1" = 0))
  expect_identical(setup$details$joins$species, c("owl", "hawk"))
  by_species <- prepare_ppc_check(spatial_join_counts(xy, 1, by = "species", statistic = "raw"),
                                  list(obs = obs, type = "augmented"))
  expect_identical(by_species$statistic(obs), setup$statistic(obs))

  obs[1, , 2] <- NA
  setup <- prepare_ppc_check(check, list(obs = obs, type = "multi"))
  expect_equal(setup$statistic(obs), c("owl: 0 to 1" = 1, "hawk: 0 to 1" = 0,
                                     "pseudospecies1: 0 to 1" = 0))
  expect_identical(setup$details$joins$season, c("owl", "hawk", "pseudospecies1"))
  expect_equal(setup$details$joins$pairs, c(1, 0, 1))

  # A coordinate group is evaluated independently within each species or season.
  sites <- sf::st_sf(region = rep(c("north", "south"), each = 2),
                     geometry = xy[c(1L, 2L, 1L, 2L)])
  grouped_obs <- array(1, c(4, 1, 2),
                       dimnames = list(NULL, NULL, c("first", "second")))
  grouped_check <- spatial_join_counts(sites, 1, by = "region", statistic = "raw")
  for (type in c("augmented", "multi")) {
    grouped <- prepare_ppc_check(grouped_check, list(obs = grouped_obs, type = type))
    expect_identical(grouped$details$joins$group, rep(c("north", "south"), 2))
    expect_equal(grouped$details$joins$pairs, rep(1, 4))
    expect_equal(unname(grouped$statistic(grouped_obs)), rep(1, 4))
  }
})

test_that("spatial join counts use the ellipsoid of a known CRS", {
  skip_if_not_installed("sf")
  skip_if_not_installed("geosphere")
  obs <- matrix(1, 2, 2, dimnames = list(c("one", "two"), NULL))
  data <- list(obs = obs, type = "single_C")
  band <- function(points, breaks) {
    setup <- prepare_ppc_check(spatial_join_counts(points, breaks), data)
    joins <- setup$details$joins
    joins$upper[joins$pairs > 0]
  }

  equator <- sf::st_sfc(sf::st_point(c(0, 0)), sf::st_point(c(1, 0)), crs = 4326)
  # One degree of longitude at the equator spans about 111.3195 km on WGS84.
  expect_equal(band(equator, c(111.31, 111.32)), 111.32)
  custom <- sf::st_set_crs(sf::st_set_crs(equator, NA),
                         "+proj=longlat +a=6000000 +b=5900000")
  expect_equal(band(custom, c(104.71, 104.72)), 104.72)

  north <- sf::st_sfc(sf::st_point(c(0, 80)), sf::st_point(c(1, 80)), crs = 4326)
  expect_equal(band(north, c(19.38, 19.40)), 19.40)
  expect_equal(band(sf::st_transform(north, 3857), c(19.38, 19.40)), 19.40)

  dateline <- sf::st_sfc(sf::st_point(c(179.9, 0)), sf::st_point(c(-179.9, 0)), crs = 4326)
  expect_equal(band(dateline, c(22.25, 22.27)), 22.27)
  colocated <- equator[c(1L, 1L)]
  expect_equal(band(colocated, 1), 1)

  expect_error(spatial_join_counts(matrix(0, 2, 2), 1), "sf object")
  expect_error(spatial_join_counts(sf::st_set_crs(equator, NA), 1), "known coordinate reference system")
  expect_error(spatial_join_counts(sf::st_sf(geometry = sf::st_cast(dateline, "MULTIPOINT")), 1),
               "nonempty POINT geometries")

  named <- sf::st_sf(geometry = equator, row.names = c("one", "two"))
  expect_equal(band(named, 112), 112)
  expect_error(band(named[2:1, ], 112), "must match")
})

test_that("join standardization matches fixed-count permutations", {
  # Irregular graph with one isolate, so both variance components matter.
  pairs <- data.frame(from = c(1L, 1L, 1L, 2L, 4L), to = c(2L, 3L, 4L, 3L, 5L))
  sites <- 1:6
  terms <- spatial_join_variance_terms(pairs, sites)
  for (k in 2:5) {
    counts <- combn(sites, k, FUN = function(detected) {
      sum(pairs$from %in% detected & pairs$to %in% detected)
    }, simplify = FALSE)
    counts <- unlist(counts, use.names = FALSE)
    expected <- (counts - mean(counts)) / sqrt(mean((counts - mean(counts))^2))
    actual <- vapply(counts, spatial_join_z, numeric(1), k = k, n = length(sites),
                     m = nrow(pairs), variance_terms = terms)
    expect_equal(actual, expected)
  }

  star <- data.frame(from = 1L, to = 2:6)
  star_terms <- spatial_join_variance_terms(star, sites)
  expect_identical(spatial_join_z(0, 3, 6, nrow(star), star_terms), -1)
  complete <- as.data.frame(t(combn(sites, 2)))
  names(complete) <- c("from", "to")
  complete_terms <- spatial_join_variance_terms(complete, sites)
  expect_identical(spatial_join_z(3, 3, 6, nrow(complete), complete_terms), NA_real_)
  expect_identical(spatial_join_z(0, 1, 6, nrow(pairs), terms), NA_real_)
  expect_identical(spatial_join_z(5, 6, 6, nrow(pairs), terms), NA_real_)
})

test_that("Gaussian joins use analytic fixed-count standardization", {
  skip_if_not_installed("sf")
  skip_if_not_installed("geosphere")
  km_per_degree <- 6378137 * pi / 180 / 1000
  xy <- sf::st_as_sf(data.frame(lon = c(0, 1, 2, 4, 8) / km_per_degree, lat = 0),
                     coords = c("lon", "lat"), crs = 4326)
  obs <- matrix(c(1, 1, 0, 1, 0), ncol = 1)
  data <- list(obs = obs, type = "single_C")
  config <- gaussian_weights(half_weight_km = c(1, 2), max_distance_km = 3.1)
  setup <- prepare_ppc_check(spatial_join_counts(xy, weights = config), data)
  raw <- prepare_ppc_check(spatial_join_counts(xy, weights = config, statistic = "raw"), data)
  expect_equal(raw$details$joins$half_weight_km, c(1, 2))
  expect_equal(raw$details$joins$max_distance_km, rep(3.1, 2))
  expect_equal(raw$details$joins$raw_count, c(2, 2))
  expect_equal(raw$details$joins$detected_units, c(3, 3))
  expect_equal(raw$details$joins$weighted_sum, 2^(-(1 / c(1, 2))^2) + 2^(-(3 / c(1, 2))^2))
  expect_equal(unname(raw$statistic(obs)), raw$details$joins$weighted_sum)

  distances <- c(1, 2, 1, 3, 2)
  from <- c(1, 1, 2, 2, 3)
  to <- c(2, 3, 3, 4, 4)
  for (k in 2:4) {
    selections <- combn(nrow(obs), k, simplify = FALSE)
    for (j in 1:2) {
      weights <- 2^(-(distances / j)^2)
      sums <- vapply(selections, function(sites) {
        sum(weights[from %in% sites & to %in% sites])
      }, numeric(1))
      expected <- (sums - mean(sums)) / sqrt(mean((sums - mean(sums))^2))
      actual <- vapply(selections, function(sites) {
        y <- obs * 0
        y[sites, 1L] <- 1
        setup$statistic(y)[[j]]
      }, numeric(1))
      expect_equal(actual, expected)
    }
  }
  expect_error(spatial_join_counts(xy, 1, weights = config), "either distance_breaks or weights")
  expect_error(gaussian_weights(c(2, 1)), "strictly increasing")
  expect_error(gaussian_weights(max_distance_km = 0), "finite positive")
})

test_that("automatic distances pool within-group exact neighbor ranks", {
  skip_if_not_installed("sf")
  skip_if_not_installed("geosphere")
  # Overlapping groups: using cross-group neighbors would reduce the pooled ranks.
  n <- 128
  longitude <- c(seq_len(n), seq(1.01, 2.01, length.out = 6)) * 0.01
  region <- rep(c("large", "small"), c(n, 6))
  xy <- sf::st_as_sf(data.frame(lon = longitude, lat = 0, region),
                     coords = c("lon", "lat"), crs = 4326)
  locations <- spatial_join_geometry(xy)
  groups <- split(seq_along(region), region)
  km_per_degree <- 6378137 * pi / 180 / 1000
  expected <- vapply(c(1, 4, 16, 32), function(k) {
    stats::median(unlist(lapply(groups[lengths(groups) > k], function(sites) {
      vapply(sites, function(i) {
        sort(abs(longitude[i] - longitude[setdiff(sites, i)]))[k]
      }, numeric(1))
    }))) * km_per_degree
  }, numeric(1))
  expect_equal(spatial_auto_distances(groups, locations), expected)
  data <- list(obs = matrix(rep(c(1, 0), length(region) / 2), ncol = 1),
               type = "single_C")
  gaussian <- prepare_ppc_check(
    spatial_join_counts(xy, by = "region", weights = gaussian_weights()), data
  )
  expect_equal(gaussian$details$half_weight_km, expected)
  expect_equal(gaussian$details$joins$max_distance_km, 3 * gaussian$details$joins$half_weight_km)
  annuli <- prepare_ppc_check(spatial_join_counts(xy, by = "region"), data)
  expect_true(length(annuli$details$distance_breaks) >= 1L)
  expect_true(all(annuli$details$distance_breaks %in% gaussian$details$half_weight_km))
  expect_identical(tail(annuli$details$distance_breaks, 1L), tail(gaussian$details$half_weight_km, 1L))
  expect_true(all(annuli$details$joins$supported[annuli$details$joins$group == "large"]))
  expect_false(any(annuli$details$joins$supported[annuli$details$joins$group == "small"]))
})

test_that("a single group with five detected and five nondetected sites supports a band", {
  sites <- list(large = 1:12, small_a = 13:14, small_b = 15:16)
  strong <- data.frame(from = seq(1, 11, 2), to = seq(2, 12, 2), distance = 2)
  small_a <- data.frame(from = 13, to = 14, distance = 1)
  small_b <- data.frame(from = 15, to = 16, distance = 1)
  obs <- matrix(rep(c(TRUE, FALSE), 8), ncol = 1)
  weak <- data.frame(from = 1, to = 2, distance = 1)
  edges <- list(list(rbind(weak, strong), small_a, small_b))
  expect_equal(spatial_merge_bands(c(0, 1, 2), list(sites), edges, obs, 1L), c(0, 2))

  # The larger group supports both bands despite being outnumbered.
  edges[[1]][[1]] <- rbind(transform(strong, distance = 1), strong)
  expect_equal(spatial_merge_bands(c(0, 1, 2), list(sites), edges, obs, 1L), c(0, 1, 2))

  # Support uses unique endpoints, including hubs. With the same geometry,
  # a second species can support the band when the first has no detections.
  hub <- data.frame(from = 1, to = 2:12, distance = 1)
  edges <- list(list(rbind(hub, strong), small_a, small_b))
  expect_equal(spatial_merge_bands(c(0, 1, 2), list(sites), edges, cbind(FALSE, obs), c(1L, 1L)),
               c(0, 1, 2))
})

test_that("spatial support is based on observed sites and plots omit unsupported comparisons", {
  skip_if_not_installed("sf")
  skip_if_not_installed("geosphere")
  withr::local_pdf(file = tempfile(fileext = ".pdf"))
  km_per_degree <- 6378137 * pi / 180 / 1000
  xy <- sf::st_as_sf(data.frame(lon = c((0:9) / 10, 30 + (0:4) * 1.5) / km_per_degree, lat = 0),
                     coords = c("lon", "lat"), crs = 4326)
  obs <- cbind(c(rep(2, 10), rep(0, 5)), 0)
  fit <- ppc_test_fit(make_nmix_data(obs, quiet = TRUE))
  simulated <- obs
  simulated[, 1L] <- 1
  local_mocked_bindings(
    spatial_auto_distances = function(...) c(1, 2.1),
    validate_flocker_draw_ids = function(fit, draw_ids) draw_ids,
    predict_nmix = function(...) array(simulated, c(dim(obs), 1L))
  )
  automatic <- pp_check_flocker(fit, spatial_join_counts(xy, statistic = "raw"), draw_ids = 1)
  expect_equal(automatic$details$distance_breaks, 2.1)
  expect_equal(automatic$details$joins$participating_detected_sites, 10)
  expect_equal(automatic$details$joins$participating_nondetected_sites, 5)
  expect_equal(unname(automatic$replicated), matrix(49))
  expect_equal(sum(ggplot2::ggplot_build(plot(automatic, style = "distribution"))$data[[1]]$count), 1)

  explicit <- pp_check_flocker(fit, spatial_join_counts(xy, c(1, 2.1)), draw_ids = 1)
  expect_equal(explicit$details$distance_breaks, c(1, 2.1))
  expect_false(any(explicit$details$joins$supported))
  expect_length(ppc_visible_columns(explicit), 0)
  expect_equal(plot(explicit)$labels$title, "No comparisons meet the support criterion")

  gaussian <- pp_check_flocker(
    fit, spatial_join_counts(xy, weights = gaussian_weights(c(.25, .7))), draw_ids = 1
  )
  expect_equal(gaussian$details$half_weight_km, c(.25, .7))
  expect_identical(gaussian$details$joins$supported, c(FALSE, TRUE))
  expect_identical(ppc_visible_columns(gaussian), "Half-weight 0.7 km")
})

test_that("grouped custom PPCs subset responses and covariates and simulate once", {
  withr::local_pdf(file = tempfile(fileext = ".pdf"))
  obs <- matrix(c(1, 2, 3, 4, 0, 0, 0, 0), ncol = 2)
  units <- data.frame(region = c("east", "west", "east", "west"), area = 1:4)
  effort <- obs + 1
  fit <- ppc_test_fit(make_nmix_data(obs, unit_covs = units, event_covs = list(effort = effort),
                                    quiet = TRUE))
  predictions <- 0L
  local_mocked_bindings(
    validate_flocker_draw_ids = function(fit, draw_ids) draw_ids,
    predict_nmix = function(...) {
      predictions <<- predictions + 1L
      array(c(obs, obs * 2, obs * 0), c(dim(obs), 3L))
    }
  )
  discrepancy <- function(obs, unit_covs, event_covs, scale) {
    expect_equal(nrow(unit_covs), nrow(obs))
    expect_equal(dim(event_covs$effort), dim(obs))
    c(count = scale * sum(obs), effort = sum(event_covs$effort), area = sum(unit_covs$area))
  }
  check <- pp_check_flocker(fit, discrepancy, draw_ids = 1:3,
                            discrepancy_args = list(scale = 2), by = "region")
  expect_identical(predictions, 1L)
  expect_equal(unname(check$observed), c(8, 8, 4, 12, 10, 6))
  expect_identical(check$groups$group, rep(c("east", "west"), each = 3))
  expect_identical(check$groups$column, names(check$observed))
  expect_equal(ppc_pvalues(check, "count")$p_value, c(.5, .5))
  expect_equal(ppc_pvalues(check, "count", ties = "include")$p_value, rep(2 / 3, 2))
  expect_equal(ppc_pvalues(check, "count", tail = "lower", ties = "exclude")$p_value,
               rep(1 / 3, 2))
  expect_s3_class(plot(check), "grob")
  values <- ggplot2::ggplot_build(plot(check, style = "p_values", statistic = "count"))
  expect_equal(sum(values$data[[1]]$count), 2)
})

test_that("dynamic grouping keeps seasons together and rejects switching sites", {
  obs <- array(1, c(3, 2, 2))
  obs[3, , 2] <- NA
  covs <- list(data.frame(region = c("east", "west", "east")),
               data.frame(region = c("east", "west", NA)))
  data <- list(obs = obs, type = "multi", unit_covs = covs)
  check <- prepare_ppc_groups(function(obs) sum(obs, na.rm = TRUE), data, "region")
  expect_identical(dim(check$checks$east$data$obs), c(2L, 2L, 2L))
  expect_identical(dim(check$checks$west$data$obs), c(1L, 2L, 2L))
  data$unit_covs[[2]]$region[1] <- "west"
  expect_error(prepare_ppc_groups(detection_history(), data, "region"),
               "cannot change by groups")
  expect_identical(names(ppc_group_sites(data, c("east", "west", "east"))),
                   c("east", "west"))
})

test_that("grouped histories keep cohorts separate and skip insufficient groups", {
  withr::local_pdf(file = tempfile(fileext = ".pdf"))
  obs <- rbind(c(1, 1, 0), c(1, 0, 1), c(1, 1, NA), c(0, 0, NA), c(0, 0, 1))
  fit <- ppc_test_fit(make_flocker_data(obs, quiet = TRUE))
  local_mocked_bindings(
    validate_flocker_draw_ids = function(fit, draw_ids) draw_ids,
    predict_flocker = function(...) array(obs, c(dim(obs), 1L))
  )
  result <- pp_check_flocker(fit, detection_history(min_cohort = 2), draw_ids = 1,
                             by = c("three", "three", "two", "two", "small"))
  expect_identical(unique(result$groups$group), c("three", "two"))
  expect_identical(names(result$details$skipped_groups), "small")
  expect_equal(result$observed[["three: 3:110"]], 1)
  expect_equal(result$observed[["two: 2:11"]], 1)
  expect_s3_class(plot(result), "grob")
  expect_s3_class(plot(result, style = "interval"), "grob")
})

test_that("grouping by recorded species keeps augmented discrepancy inputs aligned", {
  obs <- array(c(1, 0, 0, 1, 0, 0, 1, 0, 1, 1, 0, 0), c(2, 3, 2),
               dimnames = list(NULL, NULL, c("owl", "hawk")))
  data <- ppc_observed_data(make_flocker_data(obs, type = "augmented", n_aug = 2, quiet = TRUE,
                                            event_covs = list(effort = matrix(1:6, 2, 3))))
  grouped <- prepare_ppc_groups(detection_history(min_cohort = 1), data, "species")
  expect_identical(grouped$groups, c("owl", "hawk"))
  expect_identical(dimnames(grouped$checks$owl$data$obs)[[3L]], "owl")
  expect_identical(dim(grouped$checks$owl$data$event_covs$effort), c(2L, 3L))
  expect_equal(grouped$checks$owl$setup$details$cohorts$units, 2)
})

test_that("grouped spatial plots and p-values omit comparisons below observed support", {
  skip_if_not_installed("sf")
  skip_if_not_installed("geosphere")
  withr::local_pdf(file = tempfile(fileext = ".pdf"))
  obs <- cbind(c(rep(1, 5), rep(0, 5), rep(1, 10)), 0)
  fit <- ppc_test_fit(make_flocker_data(obs, quiet = TRUE))
  locations <- sf::st_as_sf(data.frame(lon = c(1:10, 41:50) * .0005, lat = 0,
                                      region = rep(c("east", "west"), each = 10)),
                             coords = c("lon", "lat"), crs = 4326)
  local_mocked_bindings(
    validate_flocker_draw_ids = function(fit, draw_ids) draw_ids,
    predict_flocker = function(...) array(obs, c(dim(obs), 1L))
  )
  result <- pp_check_flocker(fit, spatial_join_counts(locations, 1, statistic = "raw"),
                             draw_ids = 1, by = "region")
  expect_equal(unname(result$observed), c(10, 45))
  expect_identical(result$groups$statistic, rep("0 to 1", 2))
  expect_identical(result$groups$group, c("east", "west"))
  expect_identical(result$details$joins$supported, c(TRUE, FALSE))
  expect_identical(ppc_pvalues(result)$group, "east")
  panels <- plot(result, style = "distribution")
  expect_s3_class(panels, "grob")
  expect_length(panels$children, 1)

  empty <- pp_check_flocker(fit, spatial_join_counts(locations, 0.001),
                            draw_ids = 1, by = "region")
  expect_equal(nrow(ppc_pvalues(empty)), 0)
  expect_equal(plot(empty, style = "p_values")$labels$title,
               "No comparisons meet the support criterion")
})

test_that("long histories missing in a group contribute zeros for shared visit lengths", {
  obs <- rbind(c(1, 1, 0, 0, 0), c(0, 0, 0, 1, 1), c(1, 1, 0, 0, NA))
  fit <- ppc_test_fit(make_flocker_data(obs, quiet = TRUE))
  local_mocked_bindings(
    validate_flocker_draw_ids = function(fit, draw_ids) draw_ids,
    predict_flocker = function(...) array(obs, c(dim(obs), 1L))
  )
  result <- pp_check_flocker(fit, detection_history(5, min_cohort = 1), draw_ids = 1,
                             by = c("east", "west", "north"))
  east_history <- ppc_pvalues(result, statistic = "5:11000")
  expect_identical(east_history$group, c("east", "west"))
  expect_equal(east_history$observed, c(1, 0))
  expect_equal(east_history$p_value, c(.5, .5))
})

test_that("Bayesian p-values handle missing replicates and observations", {
  x <- structure(list(observed = c(total = 3, average = NA, maximum = 10),
                      replicated = matrix(c(NA, 3, 4, NA, NA, NA), nrow = 2,
                                          dimnames = list(NULL, c("total", "average", "maximum")))),
                 class = "flocker_pp_check")
  p <- ppc_pvalues(x, tail = "two.sided")
  expect_equal(p$n_draws, c(1, 1, 0))
  expect_equal(p$p_value, c(1, NA, NA))
})
