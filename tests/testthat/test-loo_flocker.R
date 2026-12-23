test_that("loo_flocker works correctly", {
  suppressWarnings(test_loo <- loo_flocker(fixture_fit("single")))
  suppressWarnings(test_loo_thinned <- loo_flocker(fixture_fit("single"), 2))
  suppressWarnings(test_loo_list <- loo_flocker(rep(list(fixture_fit("single")), 2)))
  
  # check error
  expect_error(loo_flocker(), "argument \"x\" is missing, with no default")
  expect_error(loo_flocker(1), "x must be a flocker_fit object or a list of flocker_fit objects")
  expect_error(loo_flocker(list(1)), "x is a list, but x\\[\\[1\\]\\] is not a flocker_fit object.")
  expect_error(loo_flocker(list(fixture_fit("single"), 1)), "x is a list, but x\\[\\[2\\]\\] is not a flocker_fit object.")
  
  # check dims
  expect_equal(attributes(test_loo)$dims, c(4, 160))
  expect_equal(attributes(test_loo_thinned)$dims, c(2, 160))
  
  # check list output
  expect_identical(class(test_loo_list), "list")
  expect_identical(test_loo_list[[1]], test_loo_list[[2]])
  expect_identical(test_loo_list[[1]], test_loo)
})


test_that("loo_flocker_onefit works correctly", {
  # check error
  expect_error(loo_flocker_onefit(1), "x must be a flocker_fit object")
  
  suppressWarnings(test_loo <- loo_flocker_onefit(fixture_fit("single"), thin = NULL))
  suppressWarnings(test_loo_alt <- loo_flocker_onefit(fixture_fit("single"), thin=1))
  suppressWarnings(test_loo_thinned <- loo_flocker_onefit(fixture_fit("single"), thin = 2))
  
  # check dimensions
  expect_equal(attributes(test_loo)$dims, c(4, 160))
  expect_equal(attributes(test_loo_thinned)$dims, c(2, 160))
  
  # check thin = NULL specification returns same output 
  expect_identical(test_loo, test_loo_alt)
})

test_that("occupancy LOO uses scaled likelihoods and thins each chain", {
  fit <- structure(list(), class = c("brmsfit", "flocker_fit"), data_type = "single")
  niter <- 40L
  nchains <- 2L
  draw <- seq_len(niter * nchains)
  signal <- cbind(a = 7 * sin(draw / 13), b = 4 * cos(draw / 10))
  ll <- sweep(signal, 2L, c(1000, 1500), "-")
  local_mocked_bindings(niterations = function(...) niter,
                        nchains = function(...) nchains, .package = "brms")
  selected <- NULL
  local_mocked_bindings(log_lik_flocker = function(x, draw_ids) {
    selected <<- draw_ids
    ll[draw_ids, , drop = FALSE]
  })

  actual <- suppressWarnings(loo_flocker(fit, thin = 2L))
  keep <- seq(1L, 80L, by = 2L)
  expect_equal(selected, keep)
  # exp(ll) underflows. exp(signal) is proportional to the same likelihood.
  r_eff <- loo::relative_eff(exp(signal[keep, ]), chain_id = rep(1:2, each = 20L))
  expected <- suppressWarnings(loo::loo(ll[keep, ], r_eff = r_eff))
  expect_equal(actual$diagnostics$n_eff, expected$diagnostics$n_eff)
  expect_equal(actual$pointwise, expected$pointwise)

  niter <- 2L
  nchains <- 4L
  actual <- suppressWarnings(loo_flocker(fit, thin = 2L))
  expect_equal(selected, c(1L, 3L, 5L, 7L))
  expect_equal(attributes(actual)$dims, c(4L, 2L))
})

test_that("loo_flocker names two-level pointwise values by group", {
  testthat::skip_on_cran()
  suppressWarnings(
    test_loo <- loo_flocker(fixture_fit("twolevel"))
  )
  expect_equal(rownames(test_loo$pointwise), letters[1:3])
})

test_that("loo_compare_flocker works correctly", {
  # check error
  expect_error(loo_compare_flocker(list(fixture_fit("single"))), "model_list must contain at least two flocker_fit objects.")
  
  # check model naming
  suppressWarnings(test_compare <- loo_compare_flocker(list(fixture_fit("single"), fixture_fit("single")),
                                      model_names = c("m1", "m2"), thin = 2))
  if ("model" %in% colnames(test_compare)) {
    expect_identical(test_compare$model, c("m1", "m2"))
  } else {
    expect_identical(row.names(test_compare), c("m1", "m2"))
  }
  
  # check test output identical
  if ("model" %in% colnames(test_compare)) {
    expect_true(all(apply(test_compare[,c(2,3)], 2, diff) == 0))
  } else {
    expect_true(all(apply(test_compare, 2, diff) == 0))
  }
})
