stan_test_backend <- function() {
  if (identical(Sys.getenv("NOT_CRAN"), "true") &&
      !identical(Sys.getenv("GITHUB_ACTIONS"), "true")) {
    "stanli"
  } else {
    "rstan"
  }
}

skip_windows_rstan <- function() {
  if (stan_test_backend() == "rstan") testthat::skip_on_os("windows")
}

stanli_test_function <- function(name) {
  # The local development setup provides this optional test dependency.
  backend <- "stanli"
  if (!requireNamespace(backend, quietly = TRUE)) {
    stop("Install stanli to run the development test suite. See .github/TESTING.md.",
         call. = FALSE)
  }
  getExportedValue(backend, name)
}

check_stan_test_syntax <- function(code) {
  if (stan_test_backend() == "stanli") {
    stanli_test_function("stanli_check_syntax")(code)
  } else {
    rstan::stanc(model_code = code)$status
  }
}

compile_stan_test_model <- function(code) {
  if (stan_test_backend() == "stanli") {
    # The returned stanmodel dispatches sampling and log-density calls to stanli.
    stanli_test_function("as_stanmodel")(code)
  } else {
    rstan::stan_model(model_code = code)
  }
}
