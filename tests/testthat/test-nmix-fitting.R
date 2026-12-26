nmix_fitting_data <- function() {
  obs <- rbind(c(2, 0, 1), c(0, NA, NA), c(3, 2, NA), c(1, 1, 0))
  make_nmix_data(obs, data.frame(x = c(-1, 0, 1, 2),
                                  g = factor(c("a", "a", "b", "b"))),
                list(w = matrix(seq_len(12) / 10, 4)), quiet = TRUE)
}

test_that("N-mixture formulas and auxiliary data reach the likelihood", {
  d <- nmix_fitting_data()
  sd <- nmix_standata(~ x, ~ x + w, d)
  expect_equal(as.vector(sd$Y), d$data$ff_y)
  expect_equal(unname(sd$X[, "w"]), d$data$w)
  expect_equal(unname(sd$X_abund[, "x"]), d$data$x)
  for (name in names(d$auxiliary)) {
    expect_equal(as.vector(sd[[name]]), d$auxiliary[[name]])
  }
  priors <- c(brms::set_prior("normal(0, 1)", class = "Intercept"),
              brms::set_prior("normal(2, 1)", class = "Intercept", dpar = "abund"))
  code <- nmix_stancode(~ x, ~ x + w, d, prior = priors)
  expect_match(code, "nmix_poisson_binomial_lpmf(Y | mu, abund,", fixed = TRUE)
  expect_match(code, "normal_lpdf(Intercept | 0, 1)", fixed = TRUE)
  expect_match(code, "normal_lpdf(Intercept_abund | 2, 1)", fixed = TRUE)
  expect_true(check_stan_test_syntax(code))

  # Formula-local transformations must remain resolvable.
  det <- local({ twice <- function(x) 2 * x; ~ twice(w) })
  expect_equal(unname(nmix_standata(~ x, det, d)$X[, 2]), 2 * d$data$w)
  covariance <- diag(2)
  dimnames(covariance) <- list(levels(d$data$g), levels(d$data$g))
  correlated <- nmix_standata(~ x + (1 | gr(g, cov = A)), ~ w,
                              d, data2 = list(A = covariance))
  expect_true(any(grepl("^Lcov", names(correlated))))
})

test_that("N-mixture fitting rejects incompatible data and formulas", {
  d <- nmix_fitting_data()
  expect_error(nmix(~ 1, ~ 1, make_flocker_data(matrix(0, 2, 2), quiet = TRUE)),
               "requires N-mixture data")
  bad <- d
  bad$metadata$schema_version <- 1L
  expect_error(nmix(~ 1, ~ 1, bad), "Incompatible")
  bad <- d
  bad$metadata$data_role <- "new_data"
  expect_error(nmix(~ 1, ~ 1, bad), "new_data cannot")
  bad <- d
  bad$auxiliary <- NULL
  expect_error(nmix(~ 1, ~ 1, bad), "auxiliary")
  bad <- d
  bad$auxiliary$ff_unit_offsets[2] <- 1L
  expect_error(nmix(~ 1, ~ 1, bad), "offsets")
  expect_error(nmix(~ w, ~ 1, d), "unit covariates")
  expect_error(nmix(~ 1, ~ ff_Q, d), "reserved")
  expect_error(nmix(~ 1, ~ ., d), "explicitly")
  expect_error(nmix(~ 1, y ~ 1, d), "one-sided")
  expect_error(nmix(~ 1, brms::bf(det ~ 1, abund ~ 1), d), "one-sided")
  expect_error(nmix(~ 1, ~ 1, d, threads = 2), "Threading")
  expect_error(nmix(~ ar(time = x), ~ 1, d), "Autoregressive")
  expect_error(nmix(~ 1, ~ arma(time = x), d), "Autoregressive")
  expect_error(nmix(~ 1, ~ 1, d, autocor = ~ ar(time = x)), "Autoregressive")
  expect_error(nmix(~ 1, ~ 1, d, family = poisson()),
               "supports 'poisson_binomial'.*'negbin2_betabinomial'")
  expect_error(nmix(~ 1, ~ 1, d, prior = "normal(0, 1)"), "brmsprior")
  expect_error(suppressWarnings(nmix_standata(~ 1, ~ log(x), d)),
               "packed visits|infinite|NA|finite")
})

test_that("fitted N-mixture values require only the selected component predictors", {
  skip_on_cran()
  skip_windows_rstan()
  counts <- matrix(c(0, 1, 2, 1, 2, 3, 1, 0, 3, 2, 0, 1), ncol = 2)
  weather <- matrix(rep(c(-1, 1), each = nrow(counts)), nrow = nrow(counts))
  data <- make_nmix_data(counts, event_covs = list(weather = weather))
  fit <- suppressWarnings(nmix(~ 1, ~ weather, data, backend = stan_test_backend(),
                               chains = 1, iter = 300, warmup = 200, cores = 1,
                               seed = 416, refresh = 0))

  new_data <- make_nmix_data(counts)
  expected <- fitted_nmix(fit, components = "abund", draw_ids = 1)
  expect_equal(fitted_nmix(fit, components = "abund", new_data = new_data, draw_ids = 1),
               expected)
  expect_error(fitted_nmix(fit, new_data = new_data, draw_ids = 1), "weather")
})

test_that("Poisson-binomial N-mixture models fit through the public interface", {
  skip_on_cran()
  skip_windows_rstan()
  set.seed(414)
  abundance <- rpois(60, 5)
  obs <- matrix(rbinom(180, rep(abundance, 3), 0.6), 60, 3)
  d <- make_nmix_data(obs, quiet = TRUE)
  fit <- nmix(~ 1, ~ 1, d, chains = 1, iter = 1200, warmup = 400,
                backend = stan_test_backend(),
                seed = 415, refresh = 0, cores = 1,
                prior = c(brms::set_prior("normal(0, 1.5)", class = "Intercept"),
                          brms::set_prior("normal(1, 2)", class = "Intercept",
                                          dpar = "abund")))
  expect_s3_class(fit, "brmsfit")
  expect_s3_class(fit, "nmix_fit")
  expect_identical(get_flocker_metadata(fit), d$metadata)
  expect_identical(attr(fit, "flocker_metadata"), d$metadata)
  expect_equal(fit$data$ff_y, d$data$ff_y)
  draws <- as.data.frame(fit)
  expect_true(all(is.finite(draws$b_Intercept)))
  expect_true(all(is.finite(draws$b_abund_Intercept)))
  expect_lt(abs(mean(draws$b_Intercept) - qlogis(0.6)), 0.7)
  expect_lt(abs(mean(draws$b_abund_Intercept) - log(5)), 0.6)
  # Check the fitted-value adapter against native brms predictors using the
  # same small fit, avoiding a second compilation or a packaged fit fixture.
  ids <- c(3L, 1L)
  fitted <- fitted_nmix(fit, draw_ids = ids)
  expect_identical(dim(fitted$abund), c(60L, 2L))
  expect_identical(dim(fitted$det), c(60L, 3L, 2L))
  expected <- t(brms::posterior_linpred(fit, dpar = "abund", draw_ids = ids))
  expect_equal(unname(fitted$abund), exp(expected[d$metadata$unit_start, , drop = FALSE]))
  expected <- t(brms::posterior_linpred(fit, dpar = "mu", draw_ids = ids))
  expect_equal(as.vector(fitted$det[, , 1]), stats::plogis(expected[d$metadata$original_to_packed, 1]))
  expect_identical(names(fitted_nmix(fit, components = "det", draw_ids = 1)), "det")
  nd <- make_nmix_data(matrix(c(1, NA, 2, 0), 2, byrow = TRUE,
                              dimnames = list(c("a", "b"), c("am", "pm"))),
                       newdata_checks = TRUE, quiet = TRUE)
  new <- fitted_nmix(fit, new_data = nd, draw_ids = 1, response = FALSE)
  expect_identical(dim(new$abund), c(2L, 1L))
  expect_identical(dim(new$det), c(2L, 2L, 1L))
  expect_equal(unname(new$abund[, 1]), rep(draws$b_abund_Intercept[1], 2))
  expect_true(is.na(new$det[1, 2, 1]))
  expect_identical(rownames(new$abund), c("a", "b"))
  # Latent abundance uses the same predictor draws, preserving unit/draw order.
  latent <- get_N(fit, draw_ids = ids)
  expect_identical(dimnames(latent), dimnames(fitted$abund))
  expect_true(all(latent >= apply(obs, 1, max)))
  expect_equal(get_N(fit, draw_ids = ids, history_condition = FALSE), fitted$abund)
  sampled <- get_N(fit, draw_ids = ids, sample = TRUE)
  expect_true(all(sampled >= apply(obs, 1, max) & sampled == floor(sampled)))
  fresh <- get_N(fit, draw_ids = ids, sample = TRUE, history_condition = FALSE)
  expect_identical(dim(fresh), c(60L, 2L))
  expect_true(all(fresh >= 0 & fresh == floor(fresh)))
  latent_new <- get_N(fit, new_data = nd, draw_ids = 1)
  expect_identical(dim(latent_new), c(2L, 1L))
  expect_identical(rownames(latent_new), c("a", "b"))
  expect_equal(unname(latent_new[1, 1]),
               1 + exp(new$abund[1, 1]) * plogis(-new$det[1, 1, 1]))
  singleton <- make_nmix_data(matrix(0, 1, 1), newdata_checks = TRUE, quiet = TRUE)
  expect_identical(dim(get_N(fit, new_data = singleton, draw_ids = 1)), c(1L, 1L))
  targets <- data.frame(row.names = c("a", "b"))
  abundance_only <- make_nmix_data(unit_covs = targets)
  expect_equal(get_N(fit, new_data = abundance_only, draw_ids = 1,
                     history_condition = FALSE), exp(new$abund))
  expect_named(fitted_nmix(fit, new_data = abundance_only, draw_ids = 1), "abund")
  expect_error(get_N(fit, new_data = abundance_only), "requires observed histories")
  expect_error(predict_nmix(fit, new_data = abundance_only), "require event_covs or n_visits")
  visits_only <- make_nmix_data(unit_covs = targets, n_visits = c(1, 2))
  counts <- predict_nmix(fit, new_data = visits_only, draw_ids = 1)
  expect_identical(dim(counts), c(2L, 2L, 1L))
  expect_true(is.na(counts[1, 2, 1]))
  weather <- matrix(c(1, 1, NA, 1), 2)
  event_visits <- make_nmix_data(unit_covs = targets, event_covs = list(weather = weather))
  event_counts <- predict_nmix(fit, new_data = event_visits, draw_ids = 1)
  expect_identical(unname(is.na(event_counts[, , 1])), is.na(weather))
  expect_error(predict_nmix(fit, new_data = visits_only, history_condition = TRUE),
               "requires observed histories")
  expect_error(log_lik_nmix(fit, new_data = visits_only), "requires observed histories")
  for (condition in c(FALSE, TRUE)) {
    predicted <- predict_nmix(fit, draw_ids = ids, history_condition = condition)
    expect_identical(dimnames(predicted), dimnames(fitted$det))
    expect_true(all(predicted >= 0 & predicted == floor(predicted)))
    predicted_new <- predict_nmix(fit, new_data = nd, draw_ids = 1,
                                   history_condition = condition)
    expect_identical(dimnames(predicted_new), dimnames(new$det))
    expect_true(is.na(predicted_new[1, 2, 1]))
    expect_identical(dim(predict_nmix(fit, new_data = singleton, draw_ids = 1,
                                     history_condition = condition)), c(1L, 1L, 1L))
  }
  expect_error(predict_nmix(fit, draw_ids = 0), "draw_ids")
  expect_error(predict_nmix(fit, new_data = d$data), "formatted")
  ll <- log_lik_nmix(fit, draw_ids = ids)
  expect_identical(dim(ll), c(2L, 60L))
  expect_true(all(is.finite(ll)))
  ll_new <- log_lik_nmix(fit, new_data = nd, draw_ids = 1)
  expect_identical(dim(ll_new), c(1L, 2L))
  expect_identical(colnames(ll_new), c("a", "b"))
  expect_equal(unname(ll_new[1, 1]), dpois(1,
    exp(new$abund[1, 1]) * plogis(new$det[1, 1, 1]), log = TRUE))
  expect_identical(dim(log_lik_nmix(fit, new_data = singleton, draw_ids = 1)), c(1L, 1L))
  cv <- suppressWarnings(loo_nmix(fit, thin = 4))
  expect_s3_class(cv, "loo")
  expect_identical(nrow(cv$pointwise), 60L)
  comparison <- suppressWarnings(loo_compare_nmix(list(fit, fit), c("first", "second"), thin = 4))
  expect_equal(as.numeric(comparison[, "elpd_diff"]), c(0, 0))
  expect_error(loo_compare_nmix(list(fit, fit), c("same", "same")), "model_names")
  changed <- fit
  changed$data$ff_y[1] <- changed$data$ff_y[1] + 1
  expect_error(loo_compare_nmix(list(fit, changed)), "same counts")
  expect_error(log_lik_nmix(fit, draw_ids = 0), "draw_ids")
  expect_error(log_lik_nmix(fit, new_data = d$data), "formatted")
  expect_error(get_N(fit, draw_ids = 0), "draw_ids")
  expect_error(get_N(fit, new_data = d$data), "formatted")
  expect_error(fitted_nmix(fit, draw_ids = 0), "draw_ids")
  expect_error(fitted_nmix(fit, new_data = d$data), "formatted")
  bad <- nd
  bad$metadata$schema_version <- 1L
  expect_error(fitted_nmix(fit, new_data = bad), "Incompatible")
  expect_error(fitted_nmix(fit, new_data = make_flocker_data(matrix(0, 2, 2), quiet = TRUE)),
               "different model type")
})

test_that("detection defaults are independent of counts and user priors override them", {
  d <- nmix_fitting_data()
  large <- make_nmix_data(matrix(20, 4, 3),
                          data.frame(g = factor(c("a", "a", "b", "b"))), quiet = TRUE)
  p <- get_nmix_prior(~ 1, ~ 1 + (1 | g), d)
  q <- get_nmix_prior(~ 1, ~ 1 + (1 | g), large)
  expect_identical(p[p$dpar == "", ], q[q$dpar == "", ])
  expect_equal(p$prior[p$class == "Intercept" & p$dpar == ""], "logistic(0, 1)")
  expect_true(all(p$prior[p$class == "sd" & p$group == ""] == "student_t(3, 0, 2.5)"))
  expect_match(nmix_stancode(~ 1, ~ 1 + (1 | g), large),
               "student_t_lpdf(sd_1 | 3, 0, 2.5)", fixed = TRUE)
  custom <- c(brms::set_prior("normal(0, 1)", class = "Intercept", dpar = "mu"),
              brms::set_prior("normal(1, 1)", class = "Intercept", dpar = "abund"))
  p <- get_nmix_prior(~ 1, ~ 1, d, prior = custom)
  expect_equal(p$prior[p$class == "Intercept" & p$dpar == ""], "normal(0, 1)")
  expect_equal(p$prior[p$class == "Intercept" & p$dpar == "abund"], "normal(1, 1)")
  expect_silent(nmix_stancode(~ 0 + x, ~ 0 + x, d))
  spline <- get_nmix_prior(~ 1, ~ s(x, k = 3), d)
  expect_equal(spline$prior[spline$class == "sds" & spline$coef == ""],
                "student_t(3, 0, 2.5)")
  # Fix the count-dependent abundance prior for the Stan-source comparison.
  expect_identical(nmix_stancode(~ 1, ~ 1, d, prior = custom),
                   nmix_stancode(~ 1, ~ 1, large, prior = custom))
})

test_that("duplicate user priors are handled by brms", {
  p <- c(brms::set_prior("normal(0, 1)", class = "Intercept"),
         brms::set_prior("normal(1, 1)", class = "Intercept", dpar = "mu"))
  native_error <- tryCatch(
    brms::make_stancode(y ~ 1, data = data.frame(y = 1:3), prior = p),
    error = conditionMessage
  )
  expect_match(native_error, "Duplicated prior specifications", fixed = TRUE)

  occupancy <- make_flocker_data(matrix(1, 3, 3), quiet = TRUE)
  counts <- make_nmix_data(matrix(1, 3, 3), quiet = TRUE)
  expect_error(flocker_stancode(~ 1, ~ 1, occupancy, prior = p),
               native_error, fixed = TRUE)
  expect_error(nmix_stancode(~ 1, ~ 1, counts, prior = p),
               native_error, fixed = TRUE)
  expect_error(get_nmix_prior(~ 1, ~ 1, counts, prior = p),
               native_error, fixed = TRUE)
})

test_that("N-mixture intercept defaults use a unit-balanced count mean and a floor", {
  counts <- rbind(c(10, NA, NA), c(0, 0, 0), c(2, 2, NA))
  ragged <- make_nmix_data(counts, quiet = TRUE)
  zeros <- make_nmix_data(matrix(0, 2, 3), quiet = TRUE)
  families <- c("poisson_binomial", "poisson_betabinomial", "negbin2_binomial",
                "negbin2_betabinomial")
  abundance_prior <- function(median) sprintf("normal(%.17g, 2)", log(median))
  for (family in families) {
    priors <- get_nmix_prior(~ 1, ~ 1, ragged, family = family)
    expect_identical(with(priors, prior[class == "Intercept" & dpar == ""]),
                     "logistic(0, 1)")
    # The unit means are 10, 0, and 2, so the prior median is 8.
    expect_identical(with(priors, prior[class == "Intercept" & dpar == "abund"]),
                     abundance_prior(8))
    code <- nmix_stancode(~ 1, ~ 1, ragged, family = family)
    expect_match(code, "logistic_lpdf(Intercept | 0, 1)", fixed = TRUE)
    expect_match(code, sprintf("normal_lpdf(Intercept_abund | %.17g, 2)", log(8)),
                 fixed = TRUE)
    zero_priors <- get_nmix_prior(~ 1, ~ 1, zeros, family = family)
    expect_identical(with(zero_priors, prior[class == "Intercept" & dpar == "abund"]),
                     abundance_prior(0.7))
  }
})

test_that("N-mixture SD defaults match brms on the appropriate predictor scales", {
  counts <- rbind(c(0, NA, NA, NA), c(0, NA, NA, NA),
                  c(2, 18, 10, 10), rep(20, 4))
  units <- data.frame(x = c(0, 1, 4, 10), g = factor(c("a", "a", "b", "b")))
  ragged <- make_nmix_data(counts, units, quiet = TRUE)
  zero <- make_nmix_data(matrix(0, 4, 2), units, quiet = TRUE)
  f <- ~ x + (1 + x | g) + s(x, k = 3) + gp(x)
  sd_rows <- function(p) {
    p[p$class %in% c("sd", "sds", "sdgp") & p$group == "" & p$coef == "", ]
  }
  native <- brms::get_prior(update(f, y ~ .),
    data = transform(units, y = rowMeans(counts, na.rm = TRUE)), family = stats::poisson())
  expect_identical(sd_rows(native)$prior, rep("student_t(3, 0, 3.4)", 3))
  expect_lt(round(stats::mad(log(ifelse(ragged$data$ff_y == 0, 0.1, ragged$data$ff_y))), 1),
            2.5)

  families <- c("poisson_binomial", "poisson_betabinomial", "negbin2_binomial",
                "negbin2_betabinomial")
  for (family in families) {
    fit <- nmix(f, f, ragged, family = family, empty = TRUE)
    scales <- sd_rows(brms::prior_summary(fit))
    expect_identical(scales$prior[scales$dpar == ""], rep("student_t(3, 0, 2.5)", 3))
    expect_identical(scales$prior[scales$dpar == "abund"], sd_rows(native)$prior)
    zero_scales <- sd_rows(get_nmix_prior(f, f, zero, family = family))
    expect_identical(zero_scales$prior, rep("student_t(3, 0, 2.5)", 6))
  }

  custom <- brms::set_prior("normal(0, 0.4)", class = "sd", group = "g",
                            coef = "x", dpar = "abund") +
    brms::set_prior("normal(0, 0.5)", class = "sdgp")
  p <- get_nmix_prior(f, f, ragged, prior = custom)
  expect_identical(with(p, prior[class == "sd" & group == "g" & coef == "x" & dpar == "abund"]),
                   "normal(0, 0.4)")
  expect_identical(with(sd_rows(p), prior[class == "sdgp" & dpar == ""]),
                   "normal(0, 0.5)")
})
