test_that("formula responses are replaced without changing expressions or environments", {
  f <- local({
    passthrough <- function(x, ...) x
    ~ passthrough(`a b`, ~ 1) + (1 | group)
  })
  out <- set_formula_response(f, quote(ff_y | vint(ff_n_unit)))
  expect_identical(out[[2]], quote(ff_y | vint(ff_n_unit)))
  expect_identical(out[[3]], f[[2]])
  expect_identical(environment(out), environment(f))
  replaced <- set_formula_response(out, quote(det))
  expect_identical(replaced[[2]], quote(det))
  expect_identical(replaced[[3]], f[[2]])
  expect_identical(environment(replaced), environment(f))
})

test_that("all occupancy families retain local transformations and nested formulas", {
  # The nested ~ also exercises the former combined-formula string splitting.
  specs <- local({
    passthrough <- function(x, ...) x
    twice <- function(x) 2 * x
    list(
      det = ~ passthrough(x, ~ 1), process = ~ twice(x), meta = ~ twice(z),
      single = brms::bf(det ~ passthrough(x, ~ 1), occ ~ twice(x)),
      twolevel = brms::bf(det ~ passthrough(x, ~ 1), occ ~ twice(x), Omega ~ twice(z)),
      augmented = brms::bf(det ~ passthrough(x, ~ 1), occ ~ twice(x)),
      colex = brms::bf(det ~ passthrough(x, ~ 1), occ ~ twice(x),
                       colo ~ twice(x), ex ~ twice(x)),
      colex_eq = brms::bf(det ~ passthrough(x, ~ 1), colo ~ twice(x), ex ~ twice(x)),
      auto = brms::bf(det ~ passthrough(x, ~ 1), occ ~ twice(x),
                      colo ~ twice(x), autologistic ~ twice(x)),
      auto_eq = brms::bf(det ~ passthrough(x, ~ 1), colo ~ twice(x),
                         autologistic ~ twice(x))
    )
  })
  obs <- matrix(c(0, 1, 0, 1, 0, 1), 3)
  unit <- data.frame(x = 1:3, group = factor(c("a", "a", "b")))
  event <- list(w = matrix(1, 3, 2))
  multi <- array(rep(obs, 2), c(3, 2, 2))
  cases <- list(
    single = list(data = make_flocker_data(obs, unit, event, quiet = TRUE),
                  combined = "single", dpars = "occ"),
    single_C = list(data = make_flocker_data(obs, unit, quiet = TRUE),
                    combined = "single", dpars = "occ"),
    twolevel = list(data = make_flocker_data(obs, unit, event, type = "twolevel_single",
                                             level2_group = "group",
                                             level2_covs = data.frame(group = factor(c("a", "b")), z = 1:2),
                                             quiet = TRUE),
                    combined = "twolevel", dpars = c("occ", "Omega")),
    augmented = list(data = make_flocker_data(multi, unit, event, type = "augmented",
                                              n_aug = 2, quiet = TRUE),
                      combined = "augmented", dpars = "occ", augmented = TRUE)
  )
  # Missing middle seasons outnumber observed visits in the packed response.
  dynamic <- array(NA_real_, c(3, 2, 7))
  dynamic[, , 1] <- dynamic[, , 7] <- obs
  fd <- make_flocker_data(dynamic, rep(list(unit), 7),
                          list(w = array(1, dim(dynamic))), type = "multi", quiet = TRUE)
  expect_equal(stats::median(fd$data$ff_y), -99)
  for (kind in c("colex", "autologistic")) {
    for (init in c("explicit", "equilibrium")) {
      key <- paste(kind, init)
      cases[[key]] <- list(data = fd, multiseason = kind, multi_init = init,
        combined = paste0(if (kind == "colex") "colex" else "auto",
                           if (init == "equilibrium") "_eq" else ""),
        dpars = c(if (init == "explicit") "occ", "colo",
                  if (kind == "colex") "ex" else "autologistic"))
    }
  }
  arg_names <- c(occ = "f_occ", colo = "f_col", ex = "f_ex",
                 autologistic = "f_auto", Omega = "f_meta")
  for (case in cases) {
    args <- c(list(flocker_data = case$data, f_det = specs$det),
              case[intersect(names(case), c("multiseason", "multi_init", "augmented"))])
    for (dp in case$dpars) {
      args[[arg_names[[dp]]]] <- if (dp == "Omega") specs$meta else specs$process
    }
    actual <- do.call(flocker_standata, args)
    priors <- do.call(get_flocker_prior, args)
    probability_dpars <- c("", setdiff(case$dpars, "autologistic"),
                           if (isTRUE(case$augmented)) "Omega")
    intercepts <- priors[priors$class == "Intercept", ]
    expect_setequal(intercepts$dpar[intercepts$prior == "logistic(0, 1)"],
                    probability_dpars)
    code <- do.call(flocker_stancode, args)
    for (dp in probability_dpars) {
      parameter <- if (dp == "") "Intercept" else paste0("Intercept_", dp)
      expect_match(code, paste0("logistic_lpdf(", parameter, " | 0, 1)"),
                   fixed = TRUE)
    }
    if ("autologistic" %in% case$dpars) {
      expect_identical(intercepts$prior[intercepts$dpar == "autologistic"],
                       "student_t(3, 3, 2)")
      expect_match(code, "student_t_lpdf(Intercept_autologistic | 3, 3, 2)",
                   fixed = TRUE)
      auto_prior <- brms::set_prior("normal(2, 1)", class = "Intercept",
                                    dpar = "autologistic")
      auto_code <- do.call(flocker_stancode, c(args, list(prior = auto_prior)))
      expect_match(auto_code, "normal_lpdf(Intercept_autologistic | 2, 1)", fixed = TRUE)
      expect_match(auto_code, "logistic_lpdf(Intercept_colo | 0, 1)", fixed = TRUE)
      expect_false(grepl("student_t_lpdf(Intercept_autologistic", auto_code, fixed = TRUE))
    }
    if ("Omega" %in% probability_dpars) {
      omega_prior <- brms::set_prior("normal(1, 2)", class = "Intercept", dpar = "Omega")
      omega_code <- do.call(flocker_stancode, c(args, list(prior = omega_prior)))
      expect_match(omega_code, "normal_lpdf(Intercept_Omega | 1, 2)", fixed = TRUE)
      expect_match(omega_code, "logistic_lpdf(Intercept_occ | 0, 1)", fixed = TRUE)
      expect_false(grepl("logistic_lpdf(Intercept_Omega", omega_code, fixed = TRUE))
    }
    expect_equal(unname(actual$X[, 2]), as.numeric(case$data$data$x))
    for (dp in case$dpars) {
      expect_equal(unname(actual[[paste0("X_", dp)]][, 2]),
                    2 * as.numeric(case$data$data[[if (dp == "Omega") "z" else "x"]]))
    }
    args[names(args) %in% arg_names] <- NULL
    args$f_det <- specs[[case$combined]]
    expect_equal(do.call(flocker_standata, args), actual)
    expect_equal(do.call(get_flocker_prior, args), priors)
  }
})

test_that("centered probability intercept defaults preserve user overrides", {
  d <- make_flocker_data(matrix(1, 3, 10), quiet = TRUE)
  prior_occ <- brms::set_prior("normal(1, 2)", class = "Intercept", dpar = "occ")
  code <- flocker_stancode(~ 1, ~ 1, d, prior = prior_occ)
  expect_match(code, "logistic_lpdf(Intercept | 0, 1)", fixed = TRUE)
  expect_match(code, "normal_lpdf(Intercept_occ | 1, 2)", fixed = TRUE)
  expect_false(grepl("logistic_lpdf(Intercept_occ", code, fixed = TRUE))

  prior_det <- brms::set_prior("normal(-2, 1)", class = "Intercept", dpar = "mu")
  fit <- flock(~ 1, ~ 1, d, prior = prior_det + prior_occ, empty = TRUE)
  code <- brms::stancode(fit)
  expect_match(code, "normal_lpdf(Intercept | -2, 1)", fixed = TRUE)
  expect_match(code, "normal_lpdf(Intercept_occ | 1, 2)", fixed = TRUE)
  expect_false(grepl("logistic_lpdf", code, fixed = TRUE))

  priors <- get_flocker_prior(~ 0 + Intercept, ~ 0 + Intercept, d)
  expect_identical(with(priors, prior[class == "b" & coef == "Intercept"]),
                   c("", ""))
  code <- flocker_stancode(~ 0 + Intercept, ~ 0 + Intercept, d)
  expect_false(grepl("logistic_lpdf", code, fixed = TRUE))
})

test_that("occupancy scale priors are independent of missing-season placeholders", {
  obs <- array(NA_real_, c(4, 2, 6))
  obs[, , 1] <- obs[, , 6] <- matrix(rep(c(0, 1), 4), 4)
  site <- data.frame(g = factor(letters[1:4]), x = 1:4)
  w <- array(seq_along(obs), dim(obs))
  args <- list(f_occ = ~ x + (1 | g), f_det = ~ (1 | g) + s(w, k = 4) + gp(w),
               f_col = ~ 1 + (1 | g), f_ex = ~ 1 + (1 | g),
               multiseason = "colex", multi_init = "explicit")
  classes <- c("sd", "sds", "sdgp")
  scale_rows <- function(priors) {
    priors[with(priors, class %in% classes & coef == "" & group == ""), ]
  }

  for (seasons in list(c(1, 6), 1:6)) {
    args$flocker_data <- make_flocker_data(obs[, , seasons, drop = FALSE],
      rep(list(site), length(seasons)), list(w = w[, , seasons, drop = FALSE]),
      type = "multi", quiet = TRUE)
    scales <- scale_rows(do.call(get_flocker_prior, args))
    expect_setequal(scales$class, classes)
    expect_setequal(scales$dpar, c("", "occ", "colo", "ex"))
    expect_identical(scales$prior, rep("student_t(3, 0, 2.5)", 6))
  }
  # With all six seasons, brms' response heuristic would use a scale of 73.4.
  expect_equal(round(stats::mad(args$flocker_data$data$ff_y), 1), 73.4)
  fit <- do.call(flock, c(args, list(empty = TRUE)))
  expect_identical(scale_rows(brms::prior_summary(fit))$prior,
                   rep("student_t(3, 0, 2.5)", 6))
  expect_false(grepl("73.4", brms::stancode(fit), fixed = TRUE))

  custom <- brms::set_prior("normal(0, 0.75)", class = classes,
                            dpar = c("occ", "", ""))
  fit <- do.call(flock, c(args, list(prior = custom, empty = TRUE)))
  scales <- scale_rows(brms::prior_summary(fit))
  overridden <- with(scales, (class == "sd" & dpar == "occ") | class %in% c("sds", "sdgp"))
  expect_identical(scales$prior[overridden], rep("normal(0, 0.75)", 3))
  expect_identical(scales$prior[!overridden], rep("student_t(3, 0, 2.5)", 3))

  args$multiseason <- "autologistic"
  args$f_ex <- NULL
  args$f_auto <- ~ 1 + (1 | g)
  scales <- scale_rows(do.call(get_flocker_prior, args))
  expect_identical(scales$prior[scales$dpar == "autologistic"], "student_t(3, 0, 2.5)")

  level2 <- data.frame(g = site$g, region = factor(rep(letters[1:2], each = 2)))
  fd <- make_flocker_data(rbind(obs[, , 1], obs[, , 6]), rbind(site, site),
    list(w = rbind(w[, , 1], w[, , 6])),
    type = "twolevel_single", level2_group = "g", level2_covs = level2, quiet = TRUE)
  priors <- get_flocker_prior(~ 1, ~ 1, fd, f_meta = ~ 1 + (1 | region))
  expect_identical(with(scale_rows(priors), prior[dpar == "Omega"]), "student_t(3, 0, 2.5)")
})

test_that("combined formulas still require an unmodified det response", {
  d <- make_flocker_data(matrix(0, 2, 2), quiet = TRUE)
  expect_error(flocker_standata(f_det = brms::bf(y ~ 1, occ ~ 1), flocker_data = d),
               "beginning with `det ~`")
})

test_that("combined nonlinear specifications survive response replacement", {
  f <- local({
    passthrough <- function(x, ...) x
    brms::bf(det ~ passthrough(x, ~ 1), occ ~ a + b * x, a ~ 1, b ~ 1) +
      brms::set_nl(dpar = "occ")
  })
  d <- make_flocker_data(matrix(c(0, 1, 1, 0), 2),
                         data.frame(x = c(-1, 1)), quiet = TRUE)
  priors <- c(brms::set_prior("normal(0, 1)", nlpar = "a"),
              brms::set_prior("normal(0, 1)", nlpar = "b"))
  code <- flocker_stancode(f_det = f, flocker_data = d, prior = priors)
  expect_true(rstan::stanc(model_code = code)$status)
  expect_match(code, "nlp_a", fixed = TRUE)
  expect_match(code, "nlp_b", fixed = TRUE)
  f <- brms::bf(det ~ a + b * x, a ~ 1, b ~ 1, occ ~ 1, nl = TRUE) +
    brms::set_nl(FALSE, dpar = "occ")
  expect_identical(attributes(set_formula_response(f$formula, quote(ff_y))),
                    attributes(f$formula))
  code <- flocker_stancode(f_det = f, flocker_data = d, prior = priors)
  expect_true(rstan::stanc(model_code = code)$status)
})
