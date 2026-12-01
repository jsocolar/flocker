nmix_betabinomial_shapes <- function(det_lp, log_precision) {
  if (!is.numeric(det_lp) || !is.numeric(log_precision) ||
      length(det_lp) != length(log_precision) || !length(det_lp)) {
    stop("Detection and log precision predictors must have the same positive length.")
  }
  alpha <- exp(log_inv_logit(det_lp) + log_precision)
  beta <- exp(log1m_inv_logit(det_lp) + log_precision)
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
nmix_poisson_betabinomial_series <- function(
    y, log_abundance, det_lp, log_precision,
    max_terms, nunit = 1L, log_tolerance = log(1e-6),
    control_moment = FALSE) {
  if (!is.numeric(y) || !length(y) || anyNA(y) || any(!is.finite(y)) ||
      any(y < 0) || any(y != floor(y))) {
    stop("y must contain nonnegative integer counts.")
  }
  if (length(log_abundance) != 1L || !is.numeric(log_abundance) ||
      is.na(log_abundance) || log_abundance == Inf) {
    stop("log_abundance must be a finite number or -Inf.")
  }
  if (length(det_lp) != length(y) || length(log_precision) != length(y)) {
    stop("Detection and precision predictors must match the observed visits.")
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

  shapes <- nmix_betabinomial_shapes(det_lp, log_precision)
  alpha <- shapes$alpha
  beta <- shapes$beta
  m <- max(y)
  lambda <- exp(log_abundance)
  if (!is.finite(lambda)) stop("Non-finite Poisson abundance mean in post-processing.")
  log_site_tolerance <- log_tolerance - log(nunit)
  log_terms <- numeric(min(as.double(max_terms), 256))
  n_values <- numeric(length(log_terms))
  terms_done <- 0L
  log_sum <- -Inf
  log_last_term <- -Inf
  endpoint <- m - 1

  log_term_at <- function(n) {
    stats::dpois(n, lambda, log = TRUE) +
      sum(lchoose(n, y) + lbeta(y + alpha, n - y + beta) -
            lbeta(alpha, beta))
  }
  log_rho_at <- function(n) {
    n_plus_one <- as.double(n) + 1
    out <- log_abundance - log(n_plus_one)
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

    log_rho <- log_rho_at(endpoint)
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

nmix_poisson_betabinomial_abundance <- function(
    y, log_abundance, det_lp, log_precision, max_terms, nunit = 1L,
    sample = FALSE) {
  if (length(dim(det_lp)) != 2L || length(dim(log_precision)) != 2L ||
      !identical(dim(det_lp), dim(log_precision)) ||
      nrow(det_lp) != length(y) || ncol(det_lp) != length(log_abundance)) {
    stop("Detection and precision predictors must be visit-by-draw matrices.")
  }
  if (!is_one_logical(sample)) stop("sample must be TRUE or FALSE.")
  if (length(max_terms) != 1L || !is.finite(max_terms) ||
      max_terms < 1 || max_terms != floor(max_terms)) {
    stop("max_terms must be a positive integer.")
  }
  vapply(seq_along(log_abundance), function(d) {
    series <- nmix_poisson_betabinomial_series(
      y, log_abundance[d], det_lp[, d], log_precision[, d], max_terms,
      nunit = nunit, log_tolerance = log(1e-6),
      control_moment = !sample
    )
    if (sample) {
      series$n[sample.int(length(series$n), 1L,
                          prob = exp(series$log_terms - series$log_sum))]
    } else {
      sum(series$n * exp(series$log_terms - series$log_sum))
    }
  }, numeric(1))
}

nmix_poisson_betabinomial_log_lik <- function(
    y, log_abundance, det_lp, log_precision, max_terms, nunit = 1L) {
  if (length(dim(det_lp)) != 2L || length(dim(log_precision)) != 2L ||
      !identical(dim(det_lp), dim(log_precision)) ||
      nrow(det_lp) != length(y) || ncol(det_lp) != length(log_abundance)) {
    stop("Detection and precision predictors must be visit-by-draw matrices.")
  }
  vapply(seq_along(log_abundance), function(d) {
    nmix_poisson_betabinomial_series(
      y, log_abundance[d], det_lp[, d], log_precision[, d], max_terms,
      nunit = nunit, log_tolerance = log(1e-6), control_moment = FALSE
    )$log_sum
  }, numeric(1))
}
