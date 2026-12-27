test_that("rep-constant data use the common metadata contract", {
  obs <- rbind(c(1, 0), c(0, NA), c(0, 1))
  fd <- make_flocker_data(obs, data.frame(x = 1:3), quiet = TRUE)
  expect_named(fd, c("data", "metadata"))
  expect_identical(fd$metadata$type, "single_C")
  expect_identical(fd$metadata$schema_version, 2L)
  expect_identical(fd$metadata$data_role, "model_data")
  expect_identical(fd$metadata$unit_covs, "x")
  expect_equal(fd$data$ff_n_trial, c(2, 1, 2))
  expect_equal(fd$data$ff_n_suc, c(1, 0, 1))
  expect_no_error(flocker_standata(f_occ = ~ x, f_det = ~ 1, flocker_data = fd))
  expect_no_error(flocker_stancode(f_occ = ~ x, f_det = ~ 1,
                                  flocker_data = fd, threads = 2))
  nd <- make_flocker_data(obs, data.frame(x = 1:3), newdata_checks = TRUE, quiet = TRUE)
  expect_identical(nd$metadata$data_role, "new_data")
  expect_error(flocker_standata(f_occ = ~ x, f_det = ~ 1, flocker_data = nd),
               "new_data cannot")
  old <- structure(c(list(data = fd$data), fd$metadata), class = "flocker_data")
  expect_error(get_flocker_metadata(old), "Incompatible flocker_data structure")
  fd$metadata$schema_version <- NULL
  expect_error(flocker_standata(f_occ = ~ x, f_det = ~ 1, flocker_data = fd),
               "Incompatible rep-constant single-season")
})

test_that("rep-constant fits retain ordered histories outside their Stan data", {
  obs <- rbind(oak = c(1L, 0L, NA_integer_), ash = c(0L, 0L, 1L))
  colnames(obs) <- c("early", "mid", "late")
  data <- make_flocker_data(obs, quiet = TRUE)
  new_data <- make_flocker_data(obs, newdata_checks = TRUE, quiet = TRUE)
  expect_identical(data$metadata$original_obs, obs)
  expect_identical(new_data$metadata$original_obs, obs)
  expect_equal(data$data$ff_n_suc, c(1, 1))
  expect_equal(data$data$ff_n_trial, c(2, 3))

  legacy <- data
  legacy$metadata$original_obs <- NULL
  expect_identical(flocker_standata(~ 1, ~ 1, data),
                   flocker_standata(~ 1, ~ 1, legacy))
  fit <- flock(~ 1, ~ 1, data, empty = TRUE, backend = "rstan")
  expect_identical(get_flocker_metadata(fit)$original_obs, obs)
})

test_that("rep-constant prediction uses nested metadata and rejects old fits", {
  testthat::skip_if(windows_cran)
  fit <- fixture_fit("single_C")
  expect_no_error(predict_flocker(fit, draw_ids = 1:2, mixed = TRUE,
                     allow_new_levels = TRUE, sample_new_levels = "gaussian"))
  attr(fit, "flocker_metadata") <- NULL
  expect_error(predict_flocker(fit, draw_ids = 1:2),
               "Incompatible rep-constant single-season")
})

test_that("rep-constant brms hooks predict occupancy-gated detection counts", {
  prep <- structure(list(
    dpars = list(mu = matrix(rep(c(1000, 0), each = 200L), ncol = 2L),
                 occ = matrix(rep(c(0, -log(3)), each = 200L), ncol = 2L)),
    data = list(vint1 = c(4L, 3L))
  ), class = "brmsprep")

  expected <- matrix(rep(c(2, 3 / 8), each = 200L), ncol = 2L)
  expect_equal(posterior_epred_occupancy_single_C(prep), expected)

  counts <- withr::with_seed(1, posterior_predict_occupancy_single_C(1L, prep))
  expect_setequal(unique(counts), c(0, 4))
})

test_that("rep-constant predictions use each unit's own number of visits", {
  fit <- fixture_fit("single_C")
  obs <- rbind(c(1, NA, NA), c(0, 0, 1))
  new_data <- make_flocker_data(
    obs, fit$data[1:2, c("uc1", "species")], newdata_checks = TRUE, quiet = TRUE
  )

  for (history_condition in c(FALSE, TRUE)) {
    predictions <- predict_flocker(fit, draw_ids = 1L, new_data = new_data,
                                   history_condition = history_condition)
    expect_identical(dim(predictions), c(2L, 3L, 1L))
    expect_identical(is.na(predictions[, , 1L]), is.na(obs))
  }

  brms_data <- new_data$data
  brms_data$Intercept <- 1
  prep <- brms::prepare_predictions(fit, newdata = brms_data, draw_ids = 1L)
  probabilities <- stats::plogis(brms::get_dpar(prep, "mu")) *
    stats::plogis(brms::get_dpar(prep, "occ"))
  expect_equal(
    brms::posterior_epred(fit, newdata = brms_data, draw_ids = 1L),
    sweep(probabilities, 2L, c(1L, 3L), "*")
  )
  counts <- brms::posterior_predict(fit, newdata = brms_data, draw_ids = 1:2)
  expect_identical(dim(counts), c(2L, 2L))
  expect_true(all(counts[, 1L] %in% 0:1))
  expect_true(all(counts[, 2L] %in% 0:3))
})
