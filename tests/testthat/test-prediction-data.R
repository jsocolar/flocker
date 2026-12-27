test_that("formatter checks covariate overlaps and reserved names on both input paths", {
  sites <- data.frame(weather = c(1, 2))
  weather <- matrix(1, 2, 2)
  expect_error(make_flocker_data(obs = matrix(0, 2, 2), unit_covs = sites,
                                 event_covs = list(weather = weather)),
               "overlapping names")
  expect_error(make_flocker_data(unit_covs = sites, event_covs = list(weather = weather)),
               "names must be unique")
  expect_error(make_flocker_data(obs = matrix(0, 2, 2), unit_covs = data.frame(ff_site = 1:2)),
               "names of unit_covs include a reserved string")
  expect_error(make_flocker_data(event_covs = list(ff_weather = weather)),
               "use reserved flocker names")
})

test_that("covariate-only data distinguish state targets from requested visits", {
  sites <- data.frame(x = 1:2, row.names = c("oak", "ash"))
  states <- make_flocker_data(unit_covs = sites)
  expect_identical(states$metadata$data_role, "prediction_data")
  expect_false(states$metadata$has_visits)
  expect_false(any(c("ff_y", "ff_Q") %in% names(states$data)))
  expect_equal(unname(get_positions(states, unit_level = TRUE)), 1:2)
  expect_error(flocker_standata(~ 1, ~ x, states), "requires observed histories")
  expect_error(make_flocker_data(unit_covs = sites, type = "augmented", n_aug = 2),
               "n_aug requires observed data in obs.*Omit n_aug.*fitted species pool")
  expect_error(make_flocker_data(obs = array(1L, c(2, 2, 2)), type = "augmented",
                                 n_aug = 1, species = "wren"),
               "species selects fitted species.*third dimension of obs")
  expect_error(make_flocker_data(obs = matrix(0, 2, 2), n_visits = 2),
               "n_visits is only available when obs = NULL")
  expect_error(make_flocker_data(unit_covs = sites, type = "invalid"), "Invalid type argument")
  expect_error(make_flocker_data(obs = matrix(0, 2, 2), type = c("single", "multi")),
               "Invalid type argument")

  weather <- matrix(c(3, 4, 7, 8), 2, dimnames = list(NULL, c("am", "pm")))
  expect_error(make_flocker_data(unit_covs = sites, event_covs = list(weather)),
               "event_covs must be a named list or NULL")
  expect_error(make_flocker_data(obs = matrix(0, 2, 2),
                                 event_covs = setNames(list(weather), NA_character_)),
               "event_covs must be a named list or NULL")
  visits <- make_flocker_data(unit_covs = sites, event_covs = list(weather = weather))
  expect_equal(visits$data$weather, c(3, 7, 4, 8))
  expect_identical(dimnames(get_positions(visits)), list(c("oak", "ash"), c("am", "pm")))
  expect_false(anyNA(get_positions(visits)))
  expect_error(make_flocker_data(unit_covs = sites, event_covs = list(weather = weather),
                                 n_visits = 2), "Omit n_visits when supplying event_covs")
  expect_error(make_nmix_data(event_covs = list(weather = weather), n_visits = 2),
               "Omit n_visits when supplying event_covs")
  weather[1, 2] <- NA
  visits <- make_flocker_data(unit_covs = sites, event_covs = list(weather = weather))
  expect_equal(visits$data$weather, c(3, 4, 8))
  expect_identical(unname(is.na(get_positions(visits))), unname(is.na(weather)))
  expect_error(make_flocker_data(event_covs = list(weather = weather, wind = matrix(1, 2, 2))),
               "If any event covariate has an `NA` at a visit, all event covariates must have an `NA` at that visit.")
  expect_error(make_flocker_data(event_covs = list(weather = cbind(weather, 9))),
               "must be trailing")
  expect_error(make_flocker_data(event_covs = list(weather = rbind(weather, NA_real_))),
               "In single-season data, `event_covs` must provide covariate values for at least one visit per unit.")
  expect_error(make_flocker_data(event_covs = list(weather = matrix(NA_real_, 2, 2))),
               "`event_covs`, if supplied, must provide covariate values for at least one visit in the data.")
  expect_error(make_flocker_data(unit_covs = sites, n_visits = 0), "positive integers")

  counts <- make_nmix_data(event_covs = list(weather = weather))
  expect_equal(unname(is.na(get_positions(counts))), unname(is.na(weather)))
  expect_null(counts$auxiliary)
  expect_error(nmix_standata(~ 1, ~ 1, counts), "requires observed histories")
})

test_that("multiseason prediction data keep occupancy targets in unsampled seasons", {
  weather <- array(c(1, NA, NA, NA, NA, NA, NA, NA, 2, NA, 3, NA), c(2, 2, 3))
  seasons <- rep(list(data.frame(x = 1:2)), 3)
  visits <- make_flocker_data(unit_covs = seasons, event_covs = list(weather = weather),
                              type = "multi")
  expect_equal(unname(is.na(get_positions(visits))), is.na(weather))
  expect_false(anyNA(get_positions(visits, unit_level = TRUE)))
  expect_equal(sum(visits$metadata$placeholder), 4)
  expect_false(anyNA(visits$data$weather))
})

test_that("state-only predictions skip detection covariates and cannot condition", {
  fit <- fixture_fit("single")
  sites <- droplevels(fit$data[1:2, c("uc1", "species")])
  states <- make_flocker_data(unit_covs = sites)
  actual <- get_Z(fit, new_data = states, history_condition = FALSE, draw_ids = 1:2)
  expected <- get_Z(fit, new_data = sites, history_condition = FALSE, draw_ids = 1:2)
  expect_equal(unname(actual), unname(expected))
  expect_named(fitted_flocker(fit, new_data = states, draw_ids = 1), "linpred_occ")
  expect_error(get_Z(fit, new_data = states), "requires observed histories")
  expect_error(log_lik_flocker(fit, new_data = states),
               "requires observed histories.*Supply obs")
  expect_error(predict_flocker(fit, new_data = states), "require event_covs or n_visits")

  visits <- make_flocker_data(unit_covs = sites, n_visits = c(1, 2))
  expect_equal(get_Z(fit, new_data = visits, history_condition = FALSE, draw_ids = 1:2),
               actual)
  expect_error(predict_flocker(fit, new_data = visits), "ec1")
  ec1 <- matrix(c(1, 1, 1, 1, NA, 1), 2)
  scheduled <- make_flocker_data(unit_covs = sites, event_covs = list(ec1 = ec1))
  expect_error(predict_flocker(fit, new_data = scheduled, history_condition = TRUE),
               "requires observed histories")
  pred <- predict_flocker(fit, new_data = scheduled, draw_ids = 1)
  expect_identical(dim(pred), c(2L, 3L, 1L))
  expect_equal(unname(is.na(pred[, , 1])), is.na(ec1))

  constant_fit <- fixture_fit("single_C")
  constant_sites <- droplevels(constant_fit$data[1:2, c("uc1", "species")])
  visits <- make_flocker_data(unit_covs = constant_sites, n_visits = c(1, 2))
  pred <- predict_flocker(constant_fit, new_data = visits, draw_ids = 1)
  expect_identical(dim(pred), c(2L, 2L, 1L))
  expect_identical(is.na(pred[, , 1]), array(c(FALSE, FALSE, TRUE, FALSE),
                                             c(2, 2), dimnames(pred)[1:2]))
})

test_that("nested models predict new states and retain fitted species effects", {
  fit <- fixture_fit("aug")
  sites <- data.frame(uc1 = 0)
  pool <- make_flocker_data(unit_covs = sites, type = "augmented")
  subset <- make_flocker_data(unit_covs = sites, type = "augmented",
                              species = c("pseudospecies2", "observed_species1"))
  z <- get_Z(fit, new_data = pool, history_condition = FALSE, draw_ids = 1:2)
  subset_z <- get_Z(fit, new_data = subset, history_condition = FALSE, draw_ids = 1:2)
  species <- c("pseudospecies2", "observed_species1")
  expect_equal(subset_z$unit, z$unit[, species, , drop = FALSE])
  expect_equal(subset_z$level2, z$level2[species, , drop = FALSE])
  ec1 <- matrix(c(1, NA), 1)
  visits <- make_flocker_data(unit_covs = sites, type = "augmented",
                              species = "pseudospecies2", event_covs = list(ec1 = ec1))
  pred <- predict_flocker(fit, new_data = visits, draw_ids = 1)
  expect_identical(dim(pred), c(1L, 2L, 1L, 1L))
  expect_identical(is.na(as.vector(pred)), is.na(as.vector(ec1)))
  habitat <- factor(c("wood", "grass"))
  dim(habitat) <- c(1L, 2L)
  event_only <- make_flocker_data(type = "augmented", event_covs = list(habitat = habitat),
                                   species = species)
  expanded <- resolve_prediction_data(fit, event_only)
  expect_identical(expanded$data$habitat, rep(factor(c("wood", "grass")), 2L))

  groups <- make_flocker_data(unit_covs = data.frame(group = factor(c("b", "a"))),
                               type = "twolevel_single", level2_group = "group", n_visits = 2)
  fit <- fixture_fit("twolevel")
  expect_identical(dim(predict_flocker(fit, new_data = groups, draw_ids = 1)), c(2L, 2L, 1L))

  seasons <- list(data.frame(uc1 = 0), data.frame(uc1 = 1))
  states <- make_flocker_data(unit_covs = seasons, type = "multi")
  fit <- fixture_fit("multi_colex_ex")
  expect_identical(dim(get_Z(fit, new_data = states, history_condition = FALSE, draw_ids = 1)),
                   c(1L, 2L, 1L))
  ec1 <- array(c(1, NA, NA, NA), c(1, 2, 2))
  visits <- make_flocker_data(unit_covs = seasons, type = "multi", event_covs = list(ec1 = ec1))
  pred <- predict_flocker(fit, new_data = visits, draw_ids = 1)
  expect_identical(dim(pred), c(1L, 2L, 2L, 1L))
  expect_identical(is.na(as.vector(pred)), is.na(as.vector(ec1)))
  expect_false(anyNA(get_Z(fit, new_data = visits, history_condition = FALSE, draw_ids = 1)))
})
