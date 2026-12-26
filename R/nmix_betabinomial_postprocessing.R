nmix_betabinomial_shapes <- function(det_lp, rho_lp) {
  if (!is.numeric(det_lp) || !is.numeric(rho_lp) ||
      length(det_lp) != length(rho_lp) || !length(det_lp)) {
    stop("Detection and logit-rho predictors must have the same positive length.")
  }
  # logit(rho) = -log(kappa), where rho = 1 / (1 + kappa).
  log_kappa <- -rho_lp
  alpha <- exp(log_inv_logit(det_lp) + log_kappa)
  beta <- exp(log1m_inv_logit(det_lp) + log_kappa)
  if (any(!is.finite(alpha) | alpha <= 0) ||
      any(!is.finite(beta) | beta <= 0)) {
    stop("Invalid beta-binomial shapes in post-processing.")
  }
  list(alpha = alpha, beta = beta)
}

# Compute the abundance-series terms by the same adjacent-term recurrence and
# geometric upper bound used by the Stan likelihood. For a conditional mean,
# also require the bound on the omitted first moment to be small relative to
# the accumulated first moment.
nmix_betabinomial_series <- function(
    y, log_abundance, det_lp, rho_lp,
    max_terms, nunit = 1L, log_tolerance = log(1e-6),
    control_moment = FALSE, log_alpha = NULL) {
  if (!is.numeric(y) || !length(y) || anyNA(y) || any(!is.finite(y)) ||
      any(y < 0) || any(y != floor(y))) {
    stop("y must contain nonnegative integer counts.")
  }
  if (length(log_abundance) != 1L || !is.numeric(log_abundance) ||
      is.na(log_abundance) || log_abundance == Inf) {
    stop("log_abundance must be a finite number or -Inf.")
  }
  if (length(det_lp) != length(y) || length(rho_lp) != length(y)) {
    stop("Detection and rho predictors must match the observed visits.")
  }
  if (length(max_terms) != 1L || is.na(max_terms) || !is.finite(max_terms) ||
      max_terms < 1 || max_terms != floor(max_terms)) {
    stop("max_terms must be a positive integer.")
  }
  if (length(nunit) != 1L || is.na(nunit) || !is.finite(nunit) || nunit < 1) {
    stop("nunit must be a positive finite number.")
  }
  if (length(log_tolerance) != 1L || is.na(log_tolerance) ||
      !is.finite(log_tolerance)) {
    stop("log_tolerance must be finite.")
  }

  shapes <- nmix_betabinomial_shapes(det_lp, rho_lp)
  alpha <- shapes$alpha
  beta <- shapes$beta
  m <- max(y)
  lambda <- exp(log_abundance)
  if (!is.finite(lambda)) stop("Non-finite Poisson abundance mean in post-processing.")
  if (!is.null(log_alpha) && (length(log_alpha) != 1L ||
      !is.finite(log_alpha) || !is.finite(exp(-log_alpha)) ||
      exp(-log_alpha) <= 0)) {
    stop("Invalid NB2 inverse shape in post-processing.")
  }
  log_site_tolerance <- log_tolerance - log(nunit)
  log_terms <- numeric(min(as.double(max_terms), 256))
  n_values <- numeric(length(log_terms))
  terms_done <- 0L
  log_sum <- -Inf
  log_last_term <- -Inf
  endpoint <- m - 1

  log_term_at <- function(n) {
    log_pmf <- if (is.null(log_alpha)) stats::dpois(n, lambda, log = TRUE) else
      stats::dnbinom(n, size = exp(-log_alpha), mu = lambda, log = TRUE)
    log_pmf +
      sum(lchoose(n, y) + lbeta(y + alpha, n - y + beta) -
            lbeta(alpha, beta))
  }
  log_rho_at <- function(n, bound = FALSE) {
    n_plus_one <- as.double(n) + 1
    if (is.null(log_alpha)) {
      out <- log_abundance - log(n_plus_one)
    } else {
      softplus <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))
      base <- log_abundance - softplus(log_abundance + log_alpha) +
        if (n == 0) 0 else softplus(log(n) + log_alpha)
      out <- base - log(n_plus_one)
      if (bound) out <- max(out, log_inv_logit(log_abundance + log_alpha))
    }
    positive <- y > 0
    if (any(positive)) {
      out <- out + sum(log(n_plus_one) - log(n_plus_one - y[positive]))
    }
    out
  }

  repeat {
    if (terms_done >= max_terms) {
      stop("Beta-binomial post-processing sum exceeded max_terms (",
           max_terms, ").")
    }
    if (terms_done == 0L) {
      log_next_term <- log_term_at(m)
    } else {
      log_ratio <- log_rho_at(endpoint) +
        sum(log(endpoint - y + beta) - log(endpoint + alpha + beta))
      log_next_term <- log_last_term + log_ratio
    }
    endpoint <- endpoint + 1
    terms_done <- terms_done + 1L
    if (terms_done > length(log_terms)) {
      new_size <- min(as.double(max_terms), max(2 * length(log_terms), 256))
      length(log_terms) <- new_size
      length(n_values) <- new_size
    }
    log_terms[terms_done] <- log_next_term
    n_values[terms_done] <- endpoint
    log_sum <- matrixStats::logSumExp(c(log_sum, log_next_term))
    log_last_term <- log_next_term
    if (!is.finite(log_sum)) {
      stop("Non-finite beta-binomial partial sum in post-processing.")
    }

    log_rho <- log_rho_at(endpoint, bound = TRUE)
    if (is.nan(log_rho) || log_rho == Inf) {
      stop("Invalid beta-binomial tail ratio in post-processing.")
    }
    if (log_rho < 0) {
      log_one_minus_rho <- log(-expm1(log_rho))
      log_tail <- log_last_term + log_rho - log_one_minus_rho
      mass_ok <- log_tail <= log_sum + log_site_tolerance
      moment_ok <- TRUE
      if (control_moment) {
        positive_n <- n_values[seq_len(terms_done)] > 0
        log_sum_n <- if (any(positive_n)) {
          matrixStats::logSumExp(log_terms[seq_len(terms_done)][positive_n] +
            log(n_values[seq_len(terms_done)][positive_n]))
        } else -Inf
        log_tail_n <- log_last_term + log_rho +
          matrixStats::logSumExp(c(log(endpoint) - log_one_minus_rho,
                                   -2 * log_one_minus_rho))
        moment_ok <- log_tail_n <= log_sum_n + log_site_tolerance
      }
      if (mass_ok && moment_ok) {
        return(list(log_sum = log_sum,
                    n = n_values[seq_len(terms_done)],
                    log_terms = log_terms[seq_len(terms_done)]))
      }
    }
  }
}

nmix_betabinomial_abundance <- function(
    y, log_abundance, det_lp, rho_lp, max_terms, nunit = 1L,
    sample = FALSE, log_alpha = NULL) {
  if (length(dim(det_lp)) != 2L || length(dim(rho_lp)) != 2L ||
      !identical(dim(det_lp), dim(rho_lp)) ||
      nrow(det_lp) != length(y) || ncol(det_lp) != length(log_abundance)) {
    stop("Detection and rho predictors must be visit-by-draw matrices.")
  }
  if (!is_one_logical(sample)) stop("sample must be TRUE or FALSE.")
  if (!is.null(log_alpha) && length(log_alpha) != length(log_abundance)) {
    stop("NB2 inverse shape must have one value per draw.")
  }
  if (length(max_terms) != 1L || !is.finite(max_terms) ||
      max_terms < 1 || max_terms != floor(max_terms)) {
    stop("max_terms must be a positive integer.")
  }
  vapply(seq_along(log_abundance), function(d) {
    series <- nmix_betabinomial_series(
      y, log_abundance[d], det_lp[, d], rho_lp[, d], max_terms,
      nunit = nunit, log_tolerance = log(1e-6),
      control_moment = !sample, log_alpha = log_alpha[d]
    )
    if (sample) {
      series$n[sample.int(length(series$n), 1L,
                          prob = exp(series$log_terms - series$log_sum))]
    } else {
      sum(series$n * exp(series$log_terms - series$log_sum))
    }
  }, numeric(1))
}

nmix_betabinomial_log_lik <- function(
    y, log_abundance, det_lp, rho_lp, max_terms, nunit = 1L,
    shape = NULL) {
  if (length(dim(det_lp)) != 2L || length(dim(rho_lp)) != 2L ||
      !identical(dim(det_lp), dim(rho_lp)) ||
      nrow(det_lp) != length(y) || ncol(det_lp) != length(log_abundance)) {
    stop("Detection and rho predictors must be visit-by-draw matrices.")
  }
  if (!is.null(shape)) {
    if (length(shape) != length(log_abundance)) {
      stop("NB2 shape must have one value per draw.")
    }
    if (!is.numeric(shape) || any(!is.finite(shape) | shape <= 0)) {
      stop("NB2 shape must be finite and positive.")
    }
  }
  log_alpha <- if (!is.null(shape)) -log(shape)
  vapply(seq_along(log_abundance), function(d) {
    nmix_betabinomial_series(
      y, log_abundance[d], det_lp[, d], rho_lp[, d], max_terms,
      nunit = nunit, log_tolerance = log(1e-6), control_moment = FALSE,
      log_alpha = log_alpha[d]
    )$log_sum
  }, numeric(1))
}
