# Data-only coefficients for exact N-mixture likelihoods with binomial detection.
# Shared by Poisson, negative-binomial, and zero-inflated Poisson abundance:
# the falling-factorial polynomial depends only on counts, not the mixing law.
# Expand prod(k + j) in falling factorials using
# c'_i = c_(i-1) + (i + j) c_i. Store logs to avoid overflow.
nmix_binomial_log_coefficients <- function(y) {
  if (!is.numeric(y) || !length(y) || anyNA(y) ||
      any(!is.finite(y) | y < 0 | y != floor(y)) ||
      sum(y) > .Machine$integer.max - 1) {
    stop("Counts must be a nonempty vector of finite nonnegative integers with a representable total.")
  }
  M <- max(y)
  logc <- 0
  for (count in y[-which.max(y)]) {
    for (j in M - seq_len(count) + 1) {
      degree <- seq_along(logc) - 1
      a <- c(logc + log(degree + j), -Inf)
      b <- c(-Inf, logc)
      hi <- pmax(a, b)
      logc <- hi + log1p(exp(pmin(a, b) - hi))
    }
  }
  logc
}

# Count-only auxiliary data for Poisson-binomial detection. Unit offsets,
# maxima, count totals, and log factorials are also used by the adaptive
# beta-binomial likelihood; the falling-factorial coefficients are specific to
# binomial detection.
# Input is a list of observed count vectors, in packed unit order. Missing
# visits must already have been removed; empty units are not supported here.
# Offsets include a terminal sentinel, permitting slices for singleton units.
nmix_binomial_auxiliary_data <- function(counts) {
  if (!is.list(counts) || !length(counts)) stop("Supply a nonempty list of count vectors.")
  coefficients <- lapply(counts, nmix_binomial_log_coefficients)
  list(
    ff_nunit = as.integer(length(counts)),
    ff_ncoef = as.integer(sum(lengths(coefficients))),
    ff_unit_offsets = as.integer(c(1, 1 + cumsum(lengths(counts)))),
    ff_coef_offsets = as.integer(c(1, 1 + cumsum(lengths(coefficients)))),
    ff_max_count = as.integer(vapply(counts, max, numeric(1))),
    ff_sum_count = as.integer(vapply(counts, sum, numeric(1))),
    ff_log_factorial = vapply(counts, function(y) sum(lgamma(y + 1)), numeric(1)),
    ff_log_coef = unlist(coefficients, use.names = FALSE),
    ff_coef_power = unlist(lapply(coefficients, function(x) seq_along(x) - 1),
                           use.names = FALSE)
  )
}

nmix_poisson_binomial <- function() {
  brms::custom_family("nmix_poisson_binomial", dpars = c("mu", "abund"),
    links = c("identity", "identity"), type = "int", loop = FALSE,
    vars = c("ff_unit_offsets", "ff_coef_offsets", "ff_max_count",
             "ff_log_factorial", "ff_log_coef", "ff_coef_power"))
}

nmix_poisson_betabinomial <- function() {
  brms::custom_family("nmix_poisson_betabinomial",
    dpars = c("mu", "rho", "abund"),
    links = c("identity", "identity", "identity"), type = "int",
    loop = FALSE,
    vars = c("ff_unit_offsets", "ff_max_count", "ff_sum_count",
             "ff_log_factorial", "ff_max_terms"))
}

nmix_negbin2_binomial <- function() {
  brms::custom_family("nmix_negbin2_binomial",
    dpars = c("mu", "shape", "abund"),
    links = c("identity", "identity", "identity"), type = "int",
    loop = FALSE,
    vars = c("ff_unit_offsets", "ff_coef_offsets", "ff_max_count",
             "ff_log_factorial", "ff_log_coef"))
}

nmix_negbin2_betabinomial <- function() {
  brms::custom_family("nmix_negbin2_betabinomial",
    dpars = c("mu", "rho", "shape", "abund"),
    # Transform log shape inside Stan to avoid an Eigen vector exp assignment
    # that fails with some Linux RcppEigen and StanHeaders combinations.
    links = c("identity", "identity", "identity", "identity"), type = "int",
    loop = FALSE,
    vars = c("ff_unit_offsets", "ff_max_count", "ff_max_terms"))
}

nmix_negbin2_binomial_stanvars <- function(auxiliary) {
  source <- paste(readLines(system.file("stan", "nmix_negbin2_binomial.stan",
    package = "flocker", mustWork = TRUE)), collapse = "\n")
  declarations <- c(
    ff_nunit = "int<lower=1> ff_nunit;",
    ff_ncoef = "int<lower=1> ff_ncoef;",
    ff_unit_offsets = "array[ff_nunit + 1] int<lower=1> ff_unit_offsets;",
    ff_coef_offsets = "array[ff_nunit + 1] int<lower=1> ff_coef_offsets;",
    ff_max_count = "array[ff_nunit] int<lower=0> ff_max_count;",
    ff_log_factorial = "vector[ff_nunit] ff_log_factorial;",
    ff_log_coef = "vector[ff_ncoef] ff_log_coef;"
  )
  vars <- brms::stanvar(scode = source, block = "functions")
  for (name in names(declarations)) {
    value <- auxiliary[[name]]
    if (!name %in% c("ff_nunit", "ff_ncoef")) value <- as.array(value)
    vars <- vars + brms::stanvar(value, name,
      scode = declarations[[name]], block = "data")
  }
  vars
}

nmix_betabinomial_stanvars <- function(auxiliary, max_terms, nb2 = FALSE) {
  source <- paste(readLines(system.file("stan", "nmix_poisson_betabinomial.stan",
    package = "flocker", mustWork = TRUE)), collapse = "\n")
  if (nb2) {
    source <- paste(source, paste(readLines(system.file("stan",
      "nmix_negbin2_betabinomial.stan", package = "flocker", mustWork = TRUE)),
      collapse = "\n"), sep = "\n")
  }
  declarations <- c(
    ff_nunit = "int<lower=1> ff_nunit;",
    ff_unit_offsets = "array[ff_nunit + 1] int<lower=1> ff_unit_offsets;",
    ff_max_count = "array[ff_nunit] int<lower=0> ff_max_count;",
    ff_sum_count = "array[ff_nunit] int<lower=0> ff_sum_count;",
    ff_log_factorial = "vector[ff_nunit] ff_log_factorial;",
    ff_max_terms = "int<lower=1> ff_max_terms;"
  )
  vars <- brms::stanvar(scode = source, block = "functions")
  for (name in names(declarations)) {
    if (name == "ff_max_terms") next
    value <- auxiliary[[name]]
    if (name != "ff_nunit") value <- as.array(value)
    vars <- vars + brms::stanvar(value, name,
      scode = declarations[[name]], block = "data")
  }
  vars <- vars + brms::stanvar(as.integer(max_terms), "ff_max_terms",
    scode = declarations[["ff_max_terms"]], block = "data")
  vars
}

# The data declarations can be shared with future NB/ZIP binomial families,
# but this function also installs Poisson-binomial Stan source, so is specific.
nmix_poisson_binomial_stanvars <- function(auxiliary) {
  source <- paste(readLines(system.file("stan", "nmix_poisson_binomial.stan",
    package = "flocker", mustWork = TRUE)), collapse = "\n")
  declarations <- c(
    ff_nunit = "int<lower=1> ff_nunit;",
    ff_ncoef = "int<lower=1> ff_ncoef;",
    ff_unit_offsets = "array[ff_nunit + 1] int<lower=1> ff_unit_offsets;",
    ff_coef_offsets = "array[ff_nunit + 1] int<lower=1> ff_coef_offsets;",
    ff_max_count = "array[ff_nunit] int<lower=0> ff_max_count;",
    ff_log_factorial = "vector[ff_nunit] ff_log_factorial;",
    ff_log_coef = "vector[ff_ncoef] ff_log_coef;",
    ff_coef_power = "vector[ff_ncoef] ff_coef_power;"
  )
  vars <- brms::stanvar(scode = source, block = "functions")
  for (name in names(declarations)) {
    value <- auxiliary[[name]]
    # rstan otherwise interprets length-one vectors as scalar data.
    if (!name %in% c("ff_nunit", "ff_ncoef")) value <- as.array(value)
    vars <- vars + brms::stanvar(value, name,
      scode = declarations[[name]], block = "data")
  }
  vars
}
