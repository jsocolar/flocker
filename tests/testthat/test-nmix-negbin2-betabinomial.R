nmix_negbin2_betabinomial_reference <- function(y, log_lambda, det_lp, rho_lp,
                                                  log_alpha, endpoint = 20000L) {
  shapes <- nmix_betabinomial_shapes(det_lp, rho_lp)
  n <- seq.int(max(y), endpoint)
  terms <- stats::dnbinom(n, size = exp(-log_alpha), mu = exp(log_lambda),
                          log = TRUE)
  for (t in seq_along(y)) {
    terms <- terms + lchoose(n, y[t]) +
      lbeta(y[t] + shapes$alpha[t], n - y[t] + shapes$beta[t]) -
      lbeta(shapes$alpha[t], shapes$beta[t])
  }
  log_sum <- matrixStats::logSumExp(terms)
  list(log_sum = log_sum, mean = sum(n * exp(terms - log_sum)))
}

test_that("NB2 beta-binomial sums and conditional means match direct sums", {
  cases <- list(
    list(y = c(2, 1, 3), log_lambda = log(8), det_lp = qlogis(c(.25, .7, .45)),
         rho_lp = qlogis(c(.1, .3, .5)), log_alpha = log(.4)),
    list(y = c(0, 0), log_lambda = log(4), det_lp = qlogis(c(.2, .7)),
         rho_lp = qlogis(c(.4, .2)), log_alpha = log(2)),
    list(y = 3, log_lambda = log(12), det_lp = qlogis(.1),
         rho_lp = qlogis(.6), log_alpha = log(8)))
  for (case in cases) {
    reference <- do.call(nmix_negbin2_betabinomial_reference, case)
    series <- do.call(nmix_betabinomial_series,
      c(list(y = case$y, log_abundance = case$log_lambda,
             det_lp = case$det_lp, rho_lp = case$rho_lp,
             log_alpha = case$log_alpha, max_terms = 20000L,
             control_moment = TRUE), list()))
    expect_lt(abs(series$log_sum - reference$log_sum), 1.1e-6)
    mean_n <- sum(series$n * exp(series$log_terms - series$log_sum))
    expect_lt(abs(mean_n - reference$mean), 2e-4)
  }
})

test_that("NB2 beta-binomial log likelihood takes natural-scale shape per draw", {
  y <- c(2, 0, 1)
  log_abundance <- log(c(4, 12))
  det_lp <- matrix(qlogis(c(.3, .6, .2)), nrow = 3, ncol = 2)
  rho_lp <- matrix(qlogis(c(.1, .4, .6)), nrow = 3, ncol = 2)
  shape <- c(.25, 10)
  actual <- nmix_betabinomial_log_lik(
    y, log_abundance, det_lp, rho_lp, max_terms = 20000L, shape = shape)
  expected <- vapply(seq_along(shape), function(d) {
    nmix_negbin2_betabinomial_reference(
      y, log_abundance[d], det_lp[, d], rho_lp[, d], -log(shape[d]))$log_sum
  }, numeric(1))
  expect_lt(max(abs(actual - expected)), 1.1e-6)
})

test_that("NB2 beta-binomial Stan code uses both distributional parameters", {
  data <- make_nmix_data(rbind(c(1, 0), c(2, NA)),
    data.frame(x = c(-1, 1)), quiet = TRUE)
  code <- nmix_stancode(~ x, ~ 1, data, family = "negbin2_betabinomial",
                        f_shape = ~ x, f_rho = ~ 1)
  expect_match(code, "nmix_negbin2_betabinomial_lpmf(Y | mu, rho, shape, abund,",
               fixed = TRUE)
  expect_true(rstan::stanc(model_code = code)$status)
  expect_error(nmix_standata(~ x, ~ 1, data, family = "negbin2_betabinomial",
                             max_terms = 0), "max_terms")
})

test_that("compiled NB2 beta-binomial likelihood matches direct sums", {
  skip_on_cran()
  skip_on_os("windows")
  source <- paste(vapply(c("nmix_poisson_betabinomial.stan",
                           "nmix_negbin2_betabinomial.stan"), function(file) {
    paste(readLines(system.file("stan", file, package = "flocker", mustWork = TRUE)),
          collapse = "\n")
  }, character(1)), collapse = "\n")
  code <- paste0("functions {", source, "}
    data {
      int<lower=1> T; array[T] int<lower=0> y;
      array[2] int<lower=1> offsets; array[1] int<lower=0> max_count;
    }
    parameters { real log_lambda; real log_shape; vector[T] mu; vector[T] rho; }
    model {
      target += nmix_negbin2_betabinomial_lpmf(y | mu, rho,
        rep_vector(log_shape, T), rep_vector(log_lambda, T),
        offsets, max_count, 20000);
    }")
  model <- compile_stan_test_model(code)
  for (alpha in c(.1, 2, 8)) {
    y <- c(2L, 0L, 1L)
    mu <- qlogis(c(.3, .6, .2))
    rho <- qlogis(c(.1, .4, .6))
    init <- list(log_lambda = log(8), log_shape = -log(alpha), mu = as.array(mu),
                 rho = as.array(rho))
    fit <- rstan::sampling(model, data = list(T = 3L, y = as.array(y),
      offsets = as.array(c(1L, 4L)), max_count = as.array(2L)),
      algorithm = "Fixed_param", chains = 1, iter = 1, warmup = 0,
      init = list(init), refresh = 0)
    actual <- rstan::log_prob(fit, c(log(8), -log(alpha), mu, rho))
    expected <- nmix_negbin2_betabinomial_reference(
      y, log(8), mu, rho, log(alpha))$log_sum
    expect_lt(abs(actual - expected), 1.1e-6)
  }
})

test_that("NB2 beta-binomial simulation retains both parameters", {
  sim <- simulate_nmix_data(100, 3, family = "negbin2_betabinomial",
                            ragged_rep = TRUE)
  expect_identical(is.na(sim$obs), is.na(sim$rho))
  expect_identical(is.na(sim$obs), is.na(sim$shape))
  expect_true(all(sim$obs <= sim$abundance, na.rm = TRUE))
  expect_true(all(sim$rho > 0 & sim$rho < 1, na.rm = TRUE))
  expect_true(all(sim$shape > 0, na.rm = TRUE))
})

test_that("NB2 beta-binomial fits support post-processing", {
  skip_on_cran()
  skip_on_os("windows")
  data <- make_nmix_data(rbind(c(2, 1), c(0, 2), c(3, 2), c(1, NA),
                               c(0, 1), c(2, 3)), quiet = TRUE)
  # This short fit checks the interface and produces expected sampling warnings.
  fit <- suppressWarnings(fit_stan_test_model(nmix, nmix_stancode,
              ~ 1, ~ 1, data, family = "negbin2_betabinomial",
              chains = 1, iter = 100, warmup = 50, cores = 1, seed = 381,
              refresh = 0, max_terms = 5000))
  components <- fitted_nmix(fit, draw_ids = 1:2)
  expect_named(components, c("abund", "det", "rho", "shape"))
  expect_identical(dim(components$shape), c(6L, 2L))
  log_shape <- fitted_nmix(fit, "shape", draw_ids = 1:2, response = FALSE)$shape
  expect_equal(components$shape, exp(log_shape))
  expect_identical(dim(components$rho), c(6L, 2L, 2L))
  expect_true(all(is.finite(log_lik_nmix(fit, draw_ids = 1:2))))
  expect_true(all(get_N(fit, draw_ids = 1:2) >= 0))
  expect_identical(dim(predict_nmix(fit, draw_ids = 1:2)), c(6L, 2L, 2L))
})
