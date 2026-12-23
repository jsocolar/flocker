nmix_negbin2_direct <- function(y, eta, log_lambda, log_alpha) {
  lambda <- exp(log_lambda)
  alpha <- exp(log_alpha)
  n <- seq.int(max(y), max(max(y) + 1000L, ceiling(lambda + 100 * sqrt(lambda) + 100)))
  terms <- stats::dnbinom(n, size = 1 / alpha, mu = lambda, log = TRUE)
  for (t in seq_along(y)) {
    terms <- terms + stats::dbinom(y[t], n, stats::plogis(eta[t]), log = TRUE)
  }
  matrixStats::logSumExp(terms)
}

test_that("NB2-binomial R likelihood matches direct abundance sums", {
  cases <- list(
    list(y = c(2, 1, 3), eta = qlogis(c(.25, .7, .45)),
         log_lambda = log(8), log_alpha = log(.4)),
    list(y = c(0, 0), eta = qlogis(c(.2, .7)),
         log_lambda = log(4), log_alpha = log(1.5)),
    list(y = 3, eta = qlogis(.4), log_lambda = log(5),
         log_alpha = log(.2)),
    list(y = c(0, 2, 1), eta = qlogis(c(.1, .8, .4)),
         log_lambda = log(12), log_alpha = log(3))
  )
  for (case in cases) {
    actual <- nmix_negbin2_binomial_log_lik(
      case$y, case$log_lambda, matrix(case$eta, ncol = 1), case$log_alpha)
    expected <- do.call(nmix_negbin2_direct, case)
    expect_equal(actual, expected, tolerance = 1e-10)
  }
  poisson <- nmix_poisson_binomial_log_lik(c(2, 1), log(6),
    matrix(qlogis(c(.3, .7)), ncol = 1))
  nb_limit <- nmix_negbin2_binomial_log_lik(c(2, 1), log(6),
    matrix(qlogis(c(.3, .7)), ncol = 1), log(1e-12))
  expect_equal(nb_limit, poisson, tolerance = 1e-8)
  y <- 3
  lambda <- 5
  p <- .4
  alpha <- .2
  shape <- 1 / alpha
  expected_mean <- y + (shape + y) * lambda * (1 - p) /
    (shape + lambda * p)
  actual_mean <- nmix_negbin2_binomial_abundance(
    y, log(lambda), matrix(qlogis(p)), log(alpha), sample = FALSE)
  expect_equal(actual_mean, expected_mean, tolerance = 1e-10)
})

test_that("NB2 Stan family uses shape and the inverse-gamma prior", {
  d <- make_nmix_data(rbind(c(1, 0, 1), c(0, 1, NA)),
    data.frame(x = c(-1, 1)), quiet = TRUE)
  code <- nmix_stancode(~ x, ~ 1, d, family = "negbin2_binomial")
  expect_match(code, "nmix_negbin2_binomial_lpmf(Y | mu, shape, abund,", fixed = TRUE)
  expect_match(code,
    "flocker_log_inv_gamma_lpdf(Intercept_shape | 0.4, 0.3)",
    fixed = TRUE)
  expect_true(rstan::stanc(model_code = code)$status)
  standata <- nmix_standata(~ x, ~ 1, d, family = "negbin2_binomial")
  expect_equal(as.vector(standata$ff_log_coef), d$auxiliary$ff_log_coef)
  slope_code <- nmix_stancode(~ x, ~ 1, d, family = "negbin2_binomial",
                              f_shape = ~ x)
  expect_true(rstan::stanc(model_code = slope_code)$status)
  prior_table <- get_nmix_prior(~ x, ~ 1, d, family = "negbin2_binomial")
  expect_identical(attr(prior_table, "flocker_custom_prior"),
    "inverse-gamma(0.4, 0.3) on baseline shape = exp(Intercept_shape)")
  grouped <- make_nmix_data(rbind(c(0, 1), c(1, 0), c(2, 1), c(0, 0)),
    data.frame(g = factor(c("a", "a", "b", "b"))), quiet = TRUE)
  grouped_code <- nmix_stancode(~ 1, ~ 1, grouped,
    family = "negbin2_binomial", f_shape = ~ 1 + (1 | g))
  expect_true(rstan::stanc(model_code = grouped_code)$status)
})

test_that("the inverse-gamma shape default applies only to the brms Intercept class", {
  d <- make_nmix_data(rbind(c(1, 0, 1), c(0, 1, NA)),
    data.frame(x = c(-1, 1)), quiet = TRUE)
  uncentered <- ~ x
  attr(uncentered, "center") <- FALSE
  shape_prior <- "flocker_log_inv_gamma_lpdf(Intercept_shape | 0.4, 0.3)"
  for (family in c("negbin2_binomial", "negbin2_betabinomial")) {
    code <- nmix_stancode(~ x, ~ 1, d, family = family)
    expect_identical(nmix_stancode(~ x, ~ 1, d, family = family, f_shape = ~ 1), code)
    expect_match(nmix_stancode(~ x, ~ 1, d, family = family, f_shape = ~ x),
                 shape_prior, fixed = TRUE)
    code <- nmix_stancode(~ x, ~ 1, d, family = family, f_shape = ~ 0 + x)
    expect_false(grepl(shape_prior, code, fixed = TRUE))
    shape_override <- brms::set_prior("normal(0, 1)", class = "Intercept", dpar = "shape")
    code <- nmix_stancode(~ x, ~ 1, d, family = family, f_shape = ~ x, prior = shape_override)
    expect_false(grepl(shape_prior, code, fixed = TRUE))
    expect_match(code, "normal_lpdf(Intercept_shape | 0, 1)", fixed = TRUE)
    shape_override <- brms::set_prior("normal(0, 1)", class = "b", coef = "Intercept", dpar = "shape")
    for (f in list(uncentered, ~ 0 + Intercept + x)) {
      p <- get_nmix_prior(~ x, ~ 1, d, family = family, f_shape = f)
      expect_identical(with(p, prior[dpar == "shape" & class == "b" & coef == "Intercept"]),
                       "")
      expect_false(any(grepl("inverse-gamma", attr(p, "flocker_custom_prior"), fixed = TRUE)))
      code <- nmix_stancode(~ x, ~ 1, d, family = family, f_shape = f, prior = shape_override)
      expect_false(grepl(shape_prior, code, fixed = TRUE))
      expect_match(code, "normal_lpdf(b_shape[1] | 0, 1)", fixed = TRUE)
      expect_true(rstan::stanc(model_code = code)$status)
    }
  }
})

test_that("compiled NB2-binomial likelihood matches direct sums", {
  skip_on_cran()
  skip_on_os("windows")
  source <- paste(readLines(system.file("stan", "nmix_negbin2_binomial.stan",
    package = "flocker", mustWork = TRUE)), collapse = "\n")
  code <- paste0("functions {", source, "}
    data {
      int<lower=1> T; array[T] int<lower=0> y;
      int<lower=1> ff_nunit; int<lower=1> ff_ncoef;
      array[ff_nunit + 1] int<lower=1> ff_unit_offsets;
      array[ff_nunit + 1] int<lower=1> ff_coef_offsets;
      array[ff_nunit] int<lower=0> ff_max_count;
      vector[ff_nunit] ff_log_factorial; vector[ff_ncoef] ff_log_coef;
    }
    parameters { real lp_shape; real lp_abund; vector[T] mu; }
    model {
      target += nmix_negbin2_binomial_lpmf(y | mu,
        rep_vector(lp_shape, T), rep_vector(lp_abund, T),
        ff_unit_offsets, ff_coef_offsets, ff_max_count,
        ff_log_factorial, ff_log_coef);
    }")
  model <- rstan::stan_model(model_code = code)
  cases <- list(
    list(y = c(2L, 1L, 3L), eta = qlogis(c(.25, .7, .45)),
         log_lambda = log(8), log_alpha = log(.4)),
    list(y = c(0L, 0L), eta = qlogis(c(.2, .7)),
         log_lambda = log(4), log_alpha = log(1.5)),
    list(y = 3L, eta = qlogis(.4), log_lambda = log(5),
         log_alpha = log(.2)))
  for (case in cases) {
    auxiliary <- nmix_binomial_auxiliary_data(list(case$y))
    data <- list(T = length(case$y), y = as.array(case$y),
      ff_nunit = 1L, ff_ncoef = auxiliary$ff_ncoef,
      ff_unit_offsets = as.array(auxiliary$ff_unit_offsets),
      ff_coef_offsets = as.array(auxiliary$ff_coef_offsets),
      ff_max_count = as.array(auxiliary$ff_max_count),
      ff_log_factorial = as.array(auxiliary$ff_log_factorial),
      ff_log_coef = as.array(auxiliary$ff_log_coef))
    init <- list(lp_shape = -case$log_alpha, lp_abund = case$log_lambda,
                 mu = as.array(case$eta))
    fit <- rstan::sampling(model, data = data, algorithm = "Fixed_param",
      chains = 1, iter = 1, warmup = 0, init = list(init), refresh = 0)
    actual <- rstan::log_prob(fit, c(-case$log_alpha, case$log_lambda, case$eta))
    expected <- do.call(nmix_negbin2_direct, case)
    expect_equal(actual, expected, tolerance = 1e-8)
  }
})
