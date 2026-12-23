nmix_betabinomial_reference <- function(y, lambda, det_lp, rho_lp,
                                       upper = 1000L) {
  n <- seq.int(max(y), upper)
  shapes <- nmix_betabinomial_shapes(det_lp, rho_lp)
  terms <- stats::dpois(n, lambda, log = TRUE)
  for (j in seq_along(y)) {
    terms <- terms + lchoose(n, y[j]) +
      lbeta(y[j] + shapes$alpha[j], n - y[j] + shapes$beta[j]) -
      lbeta(shapes$alpha[j], shapes$beta[j])
  }
  log_sum <- matrixStats::logSumExp(terms)
  probability <- exp(terms - log_sum)
  list(log_sum = log_sum, n = n, probability = probability,
       mean = sum(n * probability))
}

test_that("beta-binomial N-mixture uses rho and its triangular prior", {
  data <- make_nmix_data(rbind(c(2, 1), c(0, 3)), quiet = TRUE)
  code <- nmix_stancode(~ 1, ~ 1, data,
    family = "poisson_betabinomial")
  expect_match(code,
    "nmix_poisson_betabinomial_lpmf(Y | mu, rho, abund, ff_unit_offsets, ff_max_count, ff_sum_count, ff_log_factorial, ff_max_terms)",
    fixed = TRUE)
  expect_match(code,
    "flocker_logit_beta_lpdf(Intercept_rho | 1, 2)",
    fixed = TRUE)
  expect_true(rstan::stanc(model_code = code)$status)
  stan_data <- nmix_standata(~ 1, ~ 1, data,
    family = "poisson_betabinomial")
  expect_equal(as.vector(stan_data$ff_sum_count), data$auxiliary$ff_sum_count)
  expect_identical(stan_data$ff_max_terms, 300L)
  prior <- get_nmix_prior(~ 1, ~ 1, data,
    family = "poisson_betabinomial")
  expect_true(any(prior$dpar == "rho" & prior$class == "Intercept"))
  expect_identical(attr(prior, "flocker_custom_prior"),
    "triangular(0, 1, 0) on the inverse-logit of the rho intercept")
  regression_prior <- get_nmix_prior(~ 1, ~ 1, data,
    family = "poisson_betabinomial", f_rho = ~1)
  expect_identical(regression_prior, prior)
  expect_silent(nmix_stancode(~ 1, ~ 1, data, family = "poisson_betabinomial",
                              sample_prior = "only"))
})

test_that("rho uses the same prior on centered and uncentered ordinary intercepts", {
  data <- make_nmix_data(rbind(c(2, 1), c(0, 3)),
    data.frame(x = c(-1, 2)), quiet = TRUE)
  uncentered <- ~ x
  attr(uncentered, "center") <- FALSE
  default <- "flocker_logit_beta(1, 2)"
  for (family in c("poisson_betabinomial", "negbin2_betabinomial")) {
    code <- nmix_stancode(~ 1, ~ 1, data, family = family)
    expect_identical(nmix_stancode(~ 1, ~ 1, data, family = family, f_rho = ~ 1), code)
    centered <- get_nmix_prior(~ 1, ~ 1, data, family = family, f_rho = ~ x)
    expect_identical(with(centered, prior[dpar == "rho" & class == "Intercept"]), default)
    ordinary <- get_nmix_prior(~ 1, ~ 1, data, family = family, f_rho = uncentered)
    expect_identical(with(ordinary, prior[dpar == "rho" & class == "b" & coef == "Intercept"]),
                     default)
    expect_identical(with(ordinary, prior[dpar == "rho" & class == "b" & coef == "x"]), "")
    code <- nmix_stancode(~ 1, ~ 1, data, family = family, f_rho = uncentered)
    expect_match(code, "flocker_logit_beta_lpdf(b_rho[1] | 1, 2)", fixed = TRUE)
    expect_true(rstan::stanc(model_code = code)$status)

    for (f in list(~ 0 + x, ~ 0 + Intercept + x)) {
      code <- nmix_stancode(~ 1, ~ 1, data, family = family, f_rho = f)
      expect_false(grepl("flocker_logit_beta", code, fixed = TRUE))
      p <- get_nmix_prior(~ 1, ~ 1, data, family = family, f_rho = f)
      expect_true(all(with(p, prior[dpar == "rho" & class == "b"]) == ""))
    }

    rho <- brms::set_prior("normal(0, 1)", class = "Intercept", dpar = "rho")
    code <- nmix_stancode(~ 1, ~ 1, data, family = family, f_rho = ~ x, prior = rho)
    expect_false(grepl("flocker_logit_beta", code, fixed = TRUE))
    expect_match(code, "normal_lpdf(Intercept_rho | 0, 1)", fixed = TRUE)
    for (coef in c("", "Intercept")) {
      rho <- brms::set_prior("normal(0, 1)", class = "b", coef = coef, dpar = "rho")
      code <- nmix_stancode(~ 1, ~ 1, data, family = family, f_rho = uncentered, prior = rho)
      expect_false(grepl("flocker_logit_beta", code, fixed = TRUE))
      expect_match(code, if (coef == "") "normal_lpdf(b_rho | 0, 1)" else
        "normal_lpdf(b_rho[1] | 0, 1)", fixed = TRUE)
    }
  }
})

test_that("beta-binomial likelihood reconstruction agrees with finite sums", {
  y <- c(2, 1, 3)
  lambda <- c(0.5, 5, 25)
  det_lp <- matrix(qlogis(c(.25, .7, .45)), nrow = 3L, ncol = 3L)
  det_lp[, 2] <- qlogis(c(.35, .6, .8))
  det_lp[, 3] <- qlogis(c(.6, .2, .4))
  rho_lp <- -matrix(log(c(2, 5, 10)), nrow = 3L, ncol = 3L)
  rho_lp[, 2] <- -log(c(5, 10, 2))
  rho_lp[, 3] <- -log(c(20, 3, 50))
  actual <- nmix_betabinomial_log_lik(
    y, log(lambda), det_lp, rho_lp, max_terms = 3000L, nunit = 4L
  )
  expected <- vapply(seq_along(lambda), function(d) {
    nmix_betabinomial_reference(y, lambda[d], det_lp[, d],
                                rho_lp[, d])$log_sum
  }, numeric(1))
  expect_equal(actual, expected, tolerance = 2e-6)
})

test_that("beta-binomial conditional abundance means and draws use the tail bound", {
  y <- c(2, 1)
  det_values <- qlogis(c(.3, .65))
  rho_lp_values <- -log(c(3, 7))
  log_lambda <- c(log(5), log(8))
  det_lp <- matrix(rep(det_values, 2L), nrow = 2L)
  rho_lp <- matrix(rep(rho_lp_values, 2L), nrow = 2L)
  expected <- vapply(seq_along(log_lambda), function(d) {
    nmix_betabinomial_reference(y, exp(log_lambda[d]), det_values,
                                rho_lp_values)$mean
  }, numeric(1))
  actual <- nmix_betabinomial_abundance(
    y, log_lambda, det_lp, rho_lp, max_terms = 3000L, nunit = 2L
  )
  expect_equal(actual, expected, tolerance = 2e-5)
  expect_true(all(actual >= max(y)))

  set.seed(491)
  n_draw <- 10000L
  sampled <- nmix_betabinomial_abundance(
    y, rep(log(8), n_draw),
    matrix(rep(det_values, n_draw), nrow = 2L),
    matrix(rep(rho_lp_values, n_draw), nrow = 2L),
    max_terms = 3000L, nunit = 1L, sample = TRUE
  )
  reference <- nmix_betabinomial_reference(y, 8, det_values,
                                            rho_lp_values)
  expect_true(all(sampled >= max(y) & sampled == floor(sampled)))
  expect_equal(mean(sampled), reference$mean, tolerance = .12)
  expect_error(nmix_betabinomial_abundance(
    y, log(8), det_lp[, 1, drop = FALSE], rho_lp[, 1, drop = FALSE],
    max_terms = 1L), "exceeded max_terms")
})

test_that("beta-binomial get_N and log_lik_nmix use packed visit histories", {
  obs <- matrix(c(2, 1, 0, NA), nrow = 2L, byrow = TRUE,
                dimnames = list(c("oak", "ash"), c("am", "pm")))
  data <- make_nmix_data(obs, quiet = TRUE)
  fit <- structure(list(stanvars = list(ff_max_terms = list(sdata = 1000L))),
                   class = c("brmsfit", "nmix_fit"),
                   flocker_nmix_family = "poisson_betabinomial")
  abund <- matrix(log(c(5, 8, 5, 8)), nrow = 2L,
                  dimnames = list(c("oak", "ash"), c("draw_4", "draw_2")))
  det <- array(qlogis(c(.3, .6, .65, .4)), c(2, 2, 2))
  rho_lp <- array(-log(c(3, 5, 7, 4)), c(2, 2, 2))
  det[2, 2, ] <- NA
  rho_lp[2, 2, ] <- NA
  lps <- list(abund = abund, det = det, rho = rho_lp)

  actual_n <- nmix_abundance_from_predictors(
    fit, lps, history_condition = TRUE, sample = FALSE, new_data = data
  )
  expected_n <- rbind(
    vapply(1:2, function(d) nmix_betabinomial_reference(
      c(2, 1), exp(abund[1, d]), det[1, , d], rho_lp[1, , d])$mean, numeric(1)),
    vapply(1:2, function(d) nmix_betabinomial_reference(
      0, exp(abund[2, d]), det[2, 1, d], rho_lp[2, 1, d])$mean, numeric(1))
  )
  expect_equal(unname(actual_n), expected_n, tolerance = 2e-5)
  expect_identical(rownames(actual_n), c("oak", "ash"))

  local_mocked_bindings(fitted_nmix = function(...) lps)
  actual_ll <- log_lik_nmix(fit, new_data = data)
  expected_ll <- rbind(
    vapply(1:2, function(d) nmix_betabinomial_reference(
      c(2, 1), exp(abund[1, d]), det[1, , d], rho_lp[1, , d])$log_sum, numeric(1)),
    vapply(1:2, function(d) nmix_betabinomial_reference(
      0, exp(abund[2, d]), det[2, 1, d], rho_lp[2, 1, d])$log_sum, numeric(1))
  )
  expect_identical(dim(actual_ll), c(2L, 2L))
  expect_equal(unname(actual_ll), t(expected_ll), tolerance = 2e-6)
  expect_identical(colnames(actual_ll), c("oak", "ash"))
})

test_that("beta-binomial replicated counts draw visit detection probabilities", {
  n_draw <- 20000L
  mu <- .4
  rho <- 1 / 5
  fit <- structure(list(), class = c("brmsfit", "nmix_fit"),
                   flocker_nmix_family = "poisson_betabinomial")
  lps <- list(abund = matrix(log(20), 1L, n_draw),
              det = array(qlogis(mu), c(1, 1, n_draw)),
              rho = array(qlogis(rho), c(1, 1, n_draw)))
  local_mocked_bindings(
    fitted_nmix = function(...) lps,
    nmix_abundance_from_predictors = function(...) matrix(20, 1L, n_draw)
  )
  set.seed(973)
  predicted <- predict_nmix(fit, history_condition = FALSE)
  expected_variance <- 20 * mu * (1 - mu) * (1 + 19 * rho)
  expect_true(all(predicted >= 0 & predicted <= 20 &
                  predicted == floor(predicted)))
  expect_lt(abs(mean(predicted) - 20 * mu), .15)
  expect_lt(abs(stats::var(as.vector(predicted)) - expected_variance), .8)
})
