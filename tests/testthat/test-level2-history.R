test_that("two-level predictions use fitted group histories and fresh unit states", {
  fit <- fixture_fit("twolevel")
  draws <- c(3, 1)
  sites <- data.frame(group = factor(c("b", "a", "b"), levels = c("b", "a")),
                      row.names = c("new1", "new2", "new3"))
  states <- make_flocker_data(unit_covs = sites, type = "twolevel_single",
                              level2_group = "group")
  full <- get_Z(fit, draw_ids = draws)
  fresh <- get_Z(fit, draw_ids = draws, history_condition = "level2")
  z <- get_Z(fit, draw_ids = draws, new_data = states, history_condition = "level2")
  expect_equal(z$level2, full$level2[c("b", "a"), , drop = FALSE])
  expect_true(all(z$level2["a", ] == 1))
  expect_true(all(z$level2["b", ] > 0 & z$level2["b", ] < 1))
  expect_true(all(fresh$unit[c(1, 6), ] < 1))
  expect_equal(fresh$level2, full$level2)

  psi <- fitted_flocker(fit, components = "occ", new_data = states, draw_ids = draws)
  expect_equal(z$unit, unname(psi$linpred_occ * z$level2[c(1, 2, 1), ]))
  expect_equal(z, get_Z(fit, draw_ids = draws, new_data = states,
                       history_condition = "group"))
  one_group <- make_flocker_data(unit_covs = sites[c(3, 1), , drop = FALSE],
                                 type = "twolevel_single", level2_group = "group")
  subset_z <- get_Z(fit, draw_ids = draws, new_data = one_group,
                    history_condition = "level2")
  expect_equal(subset_z$level2, z$level2["b", , drop = FALSE])
  expect_equal(subset_z$unit, z$unit[c(3, 1), , drop = FALSE])

  obs <- matrix(c(1, 0, 0), ncol = 1)
  surveyed <- make_flocker_data(obs, sites, type = "twolevel_single",
                                 level2_group = "group", newdata_checks = TRUE,
                                 quiet = TRUE)
  # The prediction data detect b but omit the fitted detection for a.
  expect_equal(get_Z(fit, draw_ids = draws, new_data = surveyed,
                     history_condition = "level2"), z)
  expect_true(all(get_Z(fit, draw_ids = draws, new_data = surveyed)$level2["b", ] == 1))
  expect_true(all(get_Z(fit, draw_ids = draws, new_data = states,
                        history_condition = FALSE)$level2["a", ] < 1))
  expect_error(get_Z(fit, new_data = states), "requires observed histories")
  expect_error(predict_flocker(fit, new_data = states, history_condition = "level2"),
               "require event_covs or n_visits")
  visits <- make_flocker_data(unit_covs = sites, type = "twolevel_single",
                              level2_group = "group", n_visits = 1)
  expect_error(predict_flocker(fit, new_data = visits, history_condition = TRUE),
               "requires observed histories")
  expect_error(predict_flocker(fit, new_data = visits, history_condition = "group",
                               mixed = TRUE), "requires history_condition = FALSE")
  pred <- withr::with_seed(3, predict_flocker(
    fit, draw_ids = draws, new_data = visits, history_condition = "level2"
  ))
  expect_identical(dim(pred), c(3L, 1L, 2L))
  expect_true(all(pred %in% 0:1))
  expect_equal(pred, withr::with_seed(3, predict_flocker(
    fit, draw_ids = draws, new_data = visits, history_condition = "group"
  )))
  expect_equal(unname(pred), unname(withr::with_seed(3, predict_flocker(
    fit, draw_ids = draws, new_data = surveyed, history_condition = "level2"
  ))))

  unknown <- make_flocker_data(unit_covs = data.frame(group = factor("unfitted")),
                               type = "twolevel_single", level2_group = "group")
  expect_error(get_Z(fit, new_data = unknown, history_condition = "group"),
               "unique fitted level2_group labels.*unfitted")
  expect_error(get_Z(fit, history_condition = "species"), "history_condition must be")
})

test_that("augmented predictions retain fitted species effects and pseudospecies histories", {
  fit <- fixture_fit("aug")
  draws <- c(3, 1)
  species <- c("pseudospecies2", "observed_species2", "observed_species1", "pseudospecies1")
  sites <- data.frame(uc1 = c(-1, 2), row.names = c("new1", "new2"))
  states <- make_flocker_data(unit_covs = sites, type = "augmented", species = species)
  z <- get_Z(fit, draw_ids = draws, new_data = states, history_condition = "level2")
  full <- get_Z(fit, draw_ids = draws)
  expect_equal(z$level2, full$level2[species, , drop = FALSE])
  expect_true(all(z$level2[species[2:3], ] == 1))
  expect_equal(z, get_Z(fit, draw_ids = draws, new_data = states,
                        history_condition = "species"))

  # Compute one pseudospecies posterior directly from the fitted surveys,
  # including the fitted detection covariates at every surveyed site.
  fitted <- fitted_flocker(fit, draw_ids = draws)
  pseudo <- species[1]
  psi_fit <- fitted$linpred_occ[, 1, pseudo, ]
  theta_fit <- fitted$linpred_det[, , pseudo, ]
  nondetection <- apply(1 - theta_fit, c(1, 3), prod, na.rm = TRUE)
  history_lik <- apply(1 - psi_fit + psi_fit * nondetection, 2, prod)
  omega <- fitted$linpred_Omega[1, 1, pseudo, ]
  expect_equal(unname(z$level2[pseudo, ]), unname(
    omega * history_lik / (1 - omega + omega * history_lik)
  ))
  expect_true(all(z$level2[pseudo, ] < omega))

  psi <- fitted_flocker(fit, components = "occ", new_data = states, draw_ids = draws)
  expect_equal(unname(z$unit), unname(sweep(psi$linpred_occ, c(2, 3), z$level2, "*")))
  pool <- make_flocker_data(unit_covs = sites, type = "augmented")
  pool_z <- get_Z(fit, draw_ids = draws, new_data = pool, history_condition = "level2")
  expect_equal(z$unit, pool_z$unit[, species, , drop = FALSE])

  # Observed augmented data assign local species IDs in this reshuffled order.
  obs_species <- species[c(2, 3, 4, 1)]
  obs <- array(0L, c(2, 2, 2), list(rownames(sites), NULL, obs_species[1:2]))
  obs[1, 1, ] <- 1L
  surveyed <- make_flocker_data(obs, sites, type = "augmented", n_aug = 2, quiet = TRUE)
  surveyed_z <- get_Z(fit, draw_ids = draws, new_data = surveyed,
                      history_condition = "species")
  expect_equal(surveyed_z$unit, z$unit[, obs_species, , drop = FALSE])
  expect_equal(surveyed_z$level2, z$level2[obs_species, , drop = FALSE])

  visit_covs <- matrix(c(0, 1, NA, -2), 2)
  visits <- make_flocker_data(unit_covs = sites, type = "augmented", species = species,
                              event_covs = list(ec1 = visit_covs))
  expect_error(predict_flocker(fit, new_data = visits, history_condition = TRUE),
               "requires observed histories")
  expect_error(predict_flocker(fit, new_data = visits, history_condition = "species",
                               mixed = TRUE), "requires history_condition = FALSE")
  theta <- fitted_flocker(fit, components = "det", new_data = visits, draw_ids = draws)
  expected <- withr::with_seed(8, {
    sampled <- get_Z(fit, draw_ids = draws, new_data = states,
                     history_condition = "level2", sample = TRUE)
    visit_prob <- sweep(theta$linpred_det, c(1, 3, 4), sampled$unit, "*")
    array(rbinom2(length(visit_prob), 1, visit_prob),
          dim(visit_prob), dimnames(visit_prob))
  })
  pred <- withr::with_seed(8, predict_flocker(
    fit, draw_ids = draws, new_data = visits, history_condition = "species"
  ))
  expect_identical(pred, expected)
  expect_equal(pred, withr::with_seed(8, predict_flocker(
    fit, draw_ids = draws, new_data = visits, history_condition = "level2"
  )))
  expect_true(all(is.na(pred[1, 2, , ])))

  unknown <- make_flocker_data(unit_covs = sites, type = "augmented", species = "unknown")
  expect_error(get_Z(fit, new_data = unknown, history_condition = "species"),
               "unique fitted species names.*unknown")
  dimnames(obs)[[3]] <- rep(obs_species[1L], 2)
  ambiguous <- make_flocker_data(obs, sites, type = "augmented", n_aug = 2, quiet = TRUE)
  expect_error(get_Z(fit, new_data = ambiguous, history_condition = "species"),
               "unique fitted species names.*observed_species2")
})

test_that("a single sampled group state controls all its prediction units", {
  fit <- fixture_fit("twolevel")
  units <- make_flocker_data(unit_covs = data.frame(group = factor(rep("b", 12))),
                             type = "twolevel_single", level2_group = "group")
  draws <- rep(1, 200)
  z <- withr::with_seed(5, get_Z(fit, draw_ids = draws, new_data = units,
                               history_condition = "level2", sample = TRUE))
  expect_setequal(as.vector(z$level2), 0:1)
  expect_true(all(z$unit[, z$level2 == 0, drop = FALSE] == 0))
  expect_true(any(z$unit[, z$level2 == 1, drop = FALSE] == 1))
})

test_that("level-2 history conditioning is limited to two-level occupancy models", {
  fit <- fixture_fit("single")
  expect_error(get_Z(fit, history_condition = "level2"), "requires a two-level")
  expect_error(predict_flocker(fit, history_condition = "level2"), "requires a two-level")
})
