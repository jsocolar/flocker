gp_length_rows <- function(priors) {
  priors[priors$class == "lscale" & nzchar(priors$coef), ]
}

test_that("dynamic GP priors use surveyed visits, initial states, and actual transitions", {
  obs <- array(NA_real_, c(3, 2, 3))
  obs[, , 1] <- obs[, , 3] <- matrix(c(0, 1, 1, 1, 0, 1), 3)
  w <- array(NA_real_, dim(obs))
  w[, , 1] <- w[, , 3] <- matrix(rep(c(0, 4, 10), 2), 3)
  units <- lapply(list(c(0, 0.1, 10), c(0, 4.5, 10), c(0, 4, 10)),
                  function(x) data.frame(x = x))
  fd <- make_flocker_data(obs, units, list(w = w), type = "multi", quiet = TRUE)
  expect_true(any(fd$metadata$placeholder))

  reference <- function(x) {
    priors <- brms::get_prior(y ~ gp(x, scale = FALSE), data.frame(y = 0, x = x))
    gp_length_rows(priors)$prior
  }
  expected <- c(mu = reference(c(0, .4, 1)), occ = reference(c(0, .01, 1)),
                transition = reference(c(0, .4, .45, 1)),
                equilibrium = reference(c(0, .01, .4, .45, 1)))
  expect_false(identical(expected[["transition"]], expected[["mu"]]))
  expect_false(identical(expected[["transition"]], expected[["equilibrium"]]))

  for (kind in c("colex", "autologistic")) for (init in c("explicit", "equilibrium")) {
    args <- list(f_det = ~ gp(w), f_col = ~ gp(x), flocker_data = fd,
                 multiseason = kind, multi_init = init)
    if (init == "explicit") args$f_occ <- ~ gp(x)
    companion <- if (kind == "colex") "ex" else "autologistic"
    args[[if (kind == "colex") "f_ex" else "f_auto"]] <- ~ gp(x)
    priors <- gp_length_rows(do.call(get_flocker_prior, args))
    expect_identical(priors$prior[priors$dpar == ""], expected[["mu"]])
    expect_identical(priors$prior[priors$dpar == "occ"],
                     if (init == "explicit") expected[["occ"]] else character())
    expect_identical(priors$prior[priors$dpar %in% c("colo", companion)],
                     rep(expected[[if (init == "explicit") "transition" else "equilibrium"]], 2L))

    args$prior <- brms::set_prior("normal(0.4, 0.2)", class = "lscale",
                                  coef = "gpx", dpar = companion)
    fit <- do.call(flock, c(args, list(empty = TRUE)))
    fit_priors <- gp_length_rows(brms::prior_summary(fit))
    expect_identical(fit_priors$prior[fit_priors$dpar == companion], "normal(0.4, 0.2)")
    expect_identical(fit_priors$prior[fit_priors$dpar == ""], expected[["mu"]])
  }

  # The unused extreme stays in brms's fitting scale, but only the surveyed
  # inputs calibrate the detection prior in those scaled units.
  w[1, 1, 2] <- 20
  args$flocker_data <- make_flocker_data(obs, units, list(w = w), type = "multi", quiet = TRUE)
  priors <- gp_length_rows(do.call(get_flocker_prior, args))
  expect_identical(priors$prior[priors$dpar == ""], reference(c(0, .2, .5)))
})

test_that("approximate anisotropic GP priors can use factor-by surveyed inputs", {
  obs <- array(NA_real_, c(4, 2, 3))
  obs[, , 1] <- obs[, , 3] <- matrix(rep(0:1, 4), 4)
  w <- z <- array(NA_real_, dim(obs))
  w[, , 1] <- w[, , 3] <- matrix(c(0, 1, 3, 10, 1, 2, 6, 10), 4)
  z[, , 1] <- z[, , 3] <- matrix(c(0, 2, 6, 10, 1, 3, 5, 10), 4)
  strata <- factor(rep(rep(c("a", "b"), each = 4), 3))
  dim(strata) <- dim(obs)
  fd <- make_flocker_data(obs, event_covs = list(w = w, z = z, strata = strata),
                          type = "multi", quiet = TRUE)
  det <- ~ gp(w, z, by = strata, iso = FALSE, gr = FALSE, k = 3, c = 5/4, scale = FALSE)
  p <- get_flocker_prior(f_det = det, f_col = ~ 1, f_ex = ~ 1, flocker_data = fd,
                          multiseason = "colex", multi_init = "equilibrium")
  surveyed <- fd$data[!fd$metadata$placeholder, ]
  reference <- brms::get_prior(update(det, ff_y ~ .), data = surveyed)
  expect_identical(gp_length_rows(p)$prior, gp_length_rows(reference)$prior)
})

test_that("nonlinear GP inputs follow the components that use them", {
  obs <- array(NA_real_, c(3, 2, 3))
  obs[, , 1] <- obs[, , 3] <- matrix(rep(0:1, 3), 3)
  units <- list(data.frame(x = c(0, 4, 10)), data.frame(x = c(0, 16, 20)),
                data.frame(x = c(0, 8, 10)))
  fd <- make_flocker_data(obs, units, list(w = array(0, dim(obs))),
                          type = "multi", quiet = TRUE)
  form <- brms::bf(det ~ a, occ ~ a + b, a ~ gp(x), b ~ gp(x),
                    colo ~ 1, ex ~ 1, nl = TRUE) +
    brms::set_nl(dpar = "occ") + brms::set_nl(FALSE, dpar = "colo") +
    brms::set_nl(FALSE, dpar = "ex")
  priors <- gp_length_rows(get_flocker_prior(f_det = form, flocker_data = fd,
                                             multiseason = "colex", multi_init = "explicit"))
  reference <- function(x) {
    gp_length_rows(brms::get_prior(y ~ gp(x, scale = FALSE), data.frame(y = 0, x = x)))$prior
  }
  expect_identical(priors$prior[priors$nlpar == "a"], reference(c(0, .2, .4, .5)))
  expect_identical(priors$prior[priors$nlpar == "b"], reference(c(0, .2, .5)))
})

test_that("single-season and two-level GP priors retain observed coordinate geometry", {
  obs <- matrix(rep(c(0, 1), 6), 6)
  units <- data.frame(x = rep(c(0, 4, 10), each = 2),
                      group = factor(rep(letters[1:3], each = 2)))
  groups <- data.frame(group = factor(letters[1:3]), z = c(0, 4, 10))
  event <- list(w = matrix(rep(c(0, 4, 10), 4), 6))
  reference <- gp_length_rows(brms::get_prior(y ~ gp(x),
    data.frame(y = 0, x = c(0, 4, 10))))$prior
  single_c <- make_flocker_data(obs, units, quiet = TRUE)
  single <- make_flocker_data(obs, units, event, quiet = TRUE)
  two <- make_flocker_data(obs, units, event, type = "twolevel_single",
    level2_group = "group", level2_covs = groups, quiet = TRUE)
  augmented <- make_flocker_data(array(rep(obs, 2), c(6, 2, 2)), units, event,
                                  type = "augmented", n_aug = 2, quiet = TRUE)
  for (fd in list(single_c, single, two, augmented)) {
    meta <- if (identical(fd$metadata$type, "twolevel_single")) ~ gp(z)
    det <- if (identical(fd$metadata$type, "single_C")) ~ gp(x) else ~ gp(w)
    priors <- get_flocker_prior(~ gp(x), det, fd, f_meta = meta,
                                augmented = identical(fd$metadata$type, "augmented"))
    scales <- gp_length_rows(priors)
    expect_setequal(scales$dpar, c("", "occ", if (!is.null(meta)) "Omega"))
    expect_identical(scales$prior, rep(reference, nrow(scales)))
  }
})

test_that("N-mixture GP length-scale priors match brms on packed visits", {
  counts <- rbind(c(2, 0, 1), c(0, NA, NA), c(3, 2, NA), c(1, 1, 0))
  units <- data.frame(x = c(0, 1, 4, 10))
  visits <- list(w = matrix(c(0, 1, 3, 6, 4, 80, 10, 12, 5, 90, 100, 20), 4))
  data <- make_nmix_data(counts, units, visits, quiet = TRUE)
  packed <- data$data
  site_prior <- gp_length_rows(brms::get_prior(ff_y ~ gp(x), data = packed))$prior
  visit_prior <- gp_length_rows(brms::get_prior(ff_y ~ gp(w), data = packed))$prior

  for (family in c("poisson_binomial", "poisson_betabinomial",
                   "negbin2_binomial", "negbin2_betabinomial")) {
    args <- list(f_abund = ~ gp(x), f_det = ~ gp(w), data = data, family = family)
    expected <- setNames(c(visit_prior, site_prior), c("", "abund"))
    if (grepl("betabinomial$", family)) {
      args$f_rho <- ~ gp(w)
      expected["rho"] <- visit_prior
    }
    if (grepl("^negbin2", family)) {
      args$f_shape <- ~ gp(x)
      expected["shape"] <- site_prior
    }
    scales <- gp_length_rows(do.call(get_nmix_prior, args))
    expect_setequal(scales$dpar, names(expected))
    expect_identical(scales$prior, unname(expected[match(scales$dpar, names(expected))]))
  }

  override <- brms::set_prior("normal(0.4, 0.2)", class = "lscale",
                              dpar = "abund", coef = "gpx")
  fit <- nmix(~ gp(x), ~ gp(w), data, prior = override, empty = TRUE)
  scales <- gp_length_rows(brms::prior_summary(fit))
  expect_identical(scales$prior[scales$dpar == "abund"], "normal(0.4, 0.2)")
  expect_identical(scales$prior[scales$dpar == ""], visit_prior)
})

test_that("GP calibration can restrict inputs for just one N-mixture parameter", {
  data <- data.frame(ff_y = c(0, 1, 2, 1), x = c(0, 1, 4, 10))
  formula <- brms::bf(ff_y ~ gp(x, scale = FALSE), abund ~ gp(x, scale = FALSE))
  family <- nmix_poisson_binomial()
  available <- brms::get_prior(formula, data = data, family = family)
  active <- 1:3
  adjusted <- gp_lscale_priors(available, formula, data, family, rows = list(mu = active))
  reference <- brms::get_prior(ff_y ~ gp(x, scale = FALSE), data = data[active, ])
  scales <- available$class == "lscale" & nzchar(available$coef)
  expect_identical(adjusted[scales & available$dpar == ""], gp_length_rows(reference)$prior)
  expect_identical(adjusted[scales & available$dpar == "abund"],
                   available$prior[scales & available$dpar == "abund"])
})
