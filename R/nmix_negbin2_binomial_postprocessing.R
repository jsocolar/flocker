# Return exact Haines-sum components for one unit over posterior draws.
nmix_negbin2_binomial_components <- function(
    y, log_abundance, det_lp, log_alpha,
    log_coef = nmix_binomial_log_coefficients(y)) {
  if (!is.numeric(y) || !length(y) || anyNA(y) || any(!is.finite(y)) ||
      any(y < 0) || any(y != floor(y))) {
    stop("y must contain nonnegative integer counts.")
  }
  if (!is.numeric(log_abundance) || !length(log_abundance) ||
      anyNA(log_abundance) || any(!is.finite(log_abundance))) {
    stop("log_abundance must contain finite values.")
  }
  if (length(dim(det_lp)) != 2L || nrow(det_lp) != length(y) ||
      ncol(det_lp) != length(log_abundance) || !is.numeric(det_lp) ||
      anyNA(det_lp) || any(!is.finite(det_lp))) {
    stop("det_lp must be a finite visit-by-draw matrix.")
  }
  if (!is.numeric(log_alpha) || length(log_alpha) != length(log_abundance) ||
      anyNA(log_alpha) || any(!is.finite(log_alpha))) {
    stop("log_alpha must contain one finite value per draw.")
  }
  alpha <- exp(log_alpha)
  if (any(!is.finite(alpha))) stop("NB2 alpha must be finite.")
  if (!is.numeric(log_coef) || !length(log_coef) || anyNA(log_coef) ||
      any(!is.finite(log_coef))) {
    stop("log_coef must contain finite log coefficients.")
  }
  M <- max(y)
  if (length(log_coef) != sum(y) - M + 1L) {
    stop("log_coef has the wrong length for these counts.")
  }
  n_draw <- length(log_abundance)
  log_q <- log_seen <- rep(-Inf, n_draw)
  log_q[] <- 0
  log_base <- rep(-sum(lgamma(y + 1)), n_draw)
  for (t in seq_along(y)) {
    log_p <- log_inv_logit(det_lp[t, ])
    log_miss <- log1m_inv_logit(det_lp[t, ])
    log_seen <- vapply(seq_len(n_draw), function(d) {
      matrixStats::logSumExp(c(log_seen[d], log_q[d] + log_p[d]))
    }, numeric(1))
    log_q <- log_q + log_miss
    log_base <- log_base + y[t] * log_p + (M - y[t]) * log_miss
  }

  n_coef <- length(log_coef)
  log_terms <- matrix(-Inf, n_coef, n_draw)
  log_one_plus_exp <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))
  log_residual_mean <- matrix(NA_real_, n_coef, n_draw)
  log_residual_shape <- matrix(NA_real_, n_coef, n_draw)
  for (d in seq_len(n_draw)) {
    log_x <- log_abundance[d] + log_seen[d]
    if (alpha[d] == 0) {
      log_A <- 0
      shape_log_A <- exp(log_x)
    } else {
      log_A <- log_one_plus_exp(log_alpha[d] + log_x)
      shape_log_A <- log_A / alpha[d]
    }
    for (j in seq_len(n_coef)) {
      degree <- j - 1L
      r <- M + degree
      log_q_power <- if (degree == 0L) 0 else degree * log_q[d]
      if (alpha[d] == 0) {
        log_rising <- 0
      } else if (r > 1L) {
        log_rising <- sum(log_one_plus_exp(log(seq_len(r - 1L)) + log_alpha[d]))
      } else {
        log_rising <- 0
      }
      log_terms[j, d] <- log_coef[j] + log_q_power + r * log_abundance[d] +
        log_rising - shape_log_A - r * log_A

      if (alpha[d] == 0) {
        log_residual_mean[j, d] <- log_abundance[d] + log_q[d]
        log_residual_shape[j, d] <- Inf
      } else {
        log_residual_mean[j, d] <- log1p(r * alpha[d]) +
          log_abundance[d] + log_q[d] - log_A
        log_residual_shape[j, d] <- log1p(r * alpha[d]) - log_alpha[d]
      }
    }
  }
  list(log_base = log_base, log_terms = log_terms,
       log_residual_mean = log_residual_mean,
       log_residual_shape = log_residual_shape, log_q = log_q, M = M)
}

# Exact marginalized NB2-binomial likelihood, vectorized over posterior draws.
nmix_negbin2_binomial_log_lik <- function(
    y, log_abundance, det_lp, log_alpha,
    log_coef = nmix_binomial_log_coefficients(y)) {
  components <- nmix_negbin2_binomial_components(
    y, log_abundance, det_lp, log_alpha, log_coef
  )
  components$log_base + vapply(seq_along(log_abundance), function(d) {
    matrixStats::logSumExp(components$log_terms[, d])
  }, numeric(1))
}

# The Haines degree selects a finite mixture component. Conditional on degree
# j, N = M + j + X, with X NB(size = 1/alpha + M + j) or Poisson at alpha = 0.
nmix_negbin2_binomial_abundance <- function(
    y, log_abundance, det_lp, log_alpha, sample = FALSE,
    log_coef = nmix_binomial_log_coefficients(y)) {
  if (!is_one_logical(sample)) stop("sample must be TRUE or FALSE.")
  components <- nmix_negbin2_binomial_components(
    y, log_abundance, det_lp, log_alpha, log_coef
  )
  n_coef <- nrow(components$log_terms)
  vapply(seq_along(log_abundance), function(d) {
    log_weight <- components$log_terms[, d]
    weight <- exp(log_weight - matrixStats::logSumExp(log_weight))
    if (sample) {
      j <- sample.int(n_coef, 1L, prob = weight)
      r <- components$M + j - 1L
      if (exp(log_alpha[d]) < 1e-8) {
        r + stats::rpois(1L, exp(components$log_residual_mean[j, d]))
      } else {
        r + stats::rnbinom(1L,
          size = exp(components$log_residual_shape[j, d]),
          mu = exp(components$log_residual_mean[j, d]))
      }
    } else {
      r <- components$M + seq_len(n_coef) - 1L
      r_mean <- exp(components$log_residual_mean[, d])
      sum(weight * (r + r_mean))
    }
  }, numeric(1))
}
