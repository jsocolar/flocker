test_that("fitted N-mixture components retain intrinsic dimensions and names", {
  obs <- rbind(oak = c(2, 0, NA), ash = c(0, 1, 3))
  colnames(obs) <- c("dawn", "noon", "dusk")
  d <- make_nmix_data(obs, quiet = TRUE)
  lp <- cbind(c(0, 0, log(3), log(3), log(3)),
              c(log(2), log(2), log(4), log(4), log(4)))
  format <- function(component, response = TRUE, summarise = FALSE) {
    format_nmix_fitted(lp, component, d$metadata, response, summarise,
                       c(0.05, 0.95), c(4, 2))
  }
  abund <- format("abund")
  expect_equal(unname(abund), rbind(c(1, 2), c(3, 4)))
  expect_identical(dimnames(abund), list(c("oak", "ash"), c("draw_4", "draw_2")))
  det <- format("det")
  expect_identical(dim(det), c(2L, 3L, 2L))
  expect_identical(dimnames(det), list(rownames(obs), colnames(obs), c("draw_4", "draw_2")))
  expect_true(all(is.na(det[1, 3, ])))
  expect_equal(unname(det[, 1, ]), stats::plogis(lp[c(1, 3), ]))
  rho <- format("rho")
  expect_identical(dim(rho), c(2L, 3L, 2L))
  expect_identical(dimnames(rho), dimnames(det))
  expect_true(all(is.na(rho[1, 3, ])))
  expected_rho <- array(NA_real_, c(2, 3, 2))
  expected_rho[1, 1:2, ] <- stats::plogis(lp[1:2, ])
  expected_rho[2, 1:3, ] <- stats::plogis(lp[3:5, ])
  expect_equal(unname(rho), expected_rho)
  expect_equal(unname(format("abund", response = FALSE)), lp[c(1, 3), ])
  expect_equal(unname(format("rho", response = FALSE)[, 1, ]), lp[c(1, 3), ])
  summary <- format("abund", summarise = TRUE)
  expect_equal(unname(summary[, 1]), c(1.5, 3.5))
  expect_equal(unname(summary[1, ]), c(1.5, 1.05, 1.95))
  expect_identical(colnames(summary), c("mean", "Q5", "Q95"))
  expect_identical(dim(format("rho", summarise = TRUE)), c(2L, 3L, 3L))
})

test_that("singleton dimensions and summary dimensions are retained", {
  d <- make_nmix_data(matrix(2, 1, 1), quiet = TRUE, newdata_checks = TRUE)
  for (component in c("abund", "det", "rho")) {
    out <- format_nmix_fitted(matrix(log(2), 1, 1), component, d$metadata,
                              TRUE, FALSE, c(0.05, 0.95), 7)
    expect_identical(dim(out), if (component == "abund") c(1L, 1L) else c(1L, 1L, 1L))
    summary <- format_nmix_fitted(matrix(log(2), 1, 1), component, d$metadata,
                                  TRUE, TRUE, c(0.05, 0.95), 7)
    expected <- if (component %in% c("det", "rho")) 2 / 3 else 2
    expect_equal(as.vector(summary), rep(expected, 3))
    expect_identical(dim(summary), if (component == "abund") c(1L, 3L) else c(1L, 1L, 3L))
  }
  expect_error(fitted_nmix(d), "returned by nmix")
})

test_that("fitted_nmix restores the reserved brms intercept in new data", {
  obs <- rbind(c(2, 0), c(0, 1))
  training <- make_nmix_data(obs, quiet = TRUE)
  fit <- nmix(~ 0 + Intercept, ~ 0 + Intercept, training, empty = TRUE)
  draws <- brms::as_draws_matrix(cbind(b_Intercept = -1, b_abund_Intercept = 1))
  local_mocked_bindings(
    niterations = function(...) 1L, nchains = function(...) 1L,
    as_draws_matrix.brmsfit = function(...) draws, .package = "brms"
  )

  new_data <- make_nmix_data(obs, newdata_checks = TRUE, quiet = TRUE)
  expect_warning(expected <- fitted_nmix(fit, new_data = new_data), NA)
  new_data$data$Intercept <- 1
  expect_warning(actual <- fitted_nmix(fit, new_data = new_data), NA)
  expect_identical(actual, expected)

  new_data$data$Intercept <- seq_len(nrow(new_data$data)) + 1
  expect_warning(actual <- fitted_nmix(fit, new_data = new_data),
                 "Replacing supplied 'Intercept' values with 1")
  expect_identical(actual, expected)
})
