// Exact NB2 abundance / binomial detection likelihood using the Haines
// falling-factorial expansion. NB2 is parameterized by mean lambda and
// inverse shape alpha, with variance lambda + alpha * lambda^2.

real nmix_negbin2_binomial_unit_lpmf(
    array[] int y, vector mu, real alpha, real lp_abund,
    int max_count, real log_factorial, vector log_coef) {
  int n_visit = num_elements(y);
  int n_coef = num_elements(log_coef);
  real log_q = 0;
  real log_seen = negative_infinity();
  real log_alpha;
  real log_A;
  real lp_base = -log_factorial;
  vector[n_coef] log_terms;

  if (is_nan(alpha) || is_inf(alpha) || alpha < 0) {
    reject("Invalid NB2 inverse shape in N-mixture likelihood.");
  }
  if (alpha > 0) log_alpha = log(alpha);
  else log_alpha = negative_infinity();
  for (t in 1:n_visit) {
    real log_p = log_inv_logit(mu[t]);
    real log_miss = log1m_inv_logit(mu[t]);
    log_seen = log_sum_exp(log_seen, log_q + log_p);
    log_q += log_miss;
    lp_base += y[t] * log_p + (max_count - y[t]) * log_miss;
  }

  // A = 1 + alpha * lambda * (1 - q), evaluated on the log scale.
  if (alpha > 0) {
    log_A = log_sum_exp(0, lp_abund + log_alpha + log_seen);
  } else {
    log_A = 0;
  }
  for (j in 1:n_coef) {
    int degree = j - 1;
    int r = max_count + degree;
    real log_q_power = 0;
    real log_rising_ratio = 0;
    if (degree > 0) {
      log_q_power = degree * log_q;
    }
    if (r > 1) {
      for (i in 1:(r - 1)) {
        log_rising_ratio += log1p_exp(log(1.0 * i) + log_alpha);
      }
    }
    // (1/alpha)_r * alpha^r = prod_{i=0}^{r-1} (1 + i * alpha).
    // Near alpha = 0, use the Poisson limit to avoid cancellation.
    real shape_log_A;
    if (alpha == 0) {
      shape_log_A = exp(lp_abund + log_seen);
      log_rising_ratio = 0;
    } else {
      shape_log_A = log_A / alpha;
    }
    log_terms[j] = log_coef[j] + log_q_power + r * lp_abund
      + log_rising_ratio - shape_log_A - r * log_A;
  }
  return lp_base + log_sum_exp(log_terms);
}

real nmix_negbin2_binomial_lpmf(
    array[] int y, vector mu, vector alpha, vector abund,
    array[] int unit_offsets, array[] int coef_offsets,
    array[] int max_count, vector log_factorial, vector log_coef) {
  real lp = 0;
  for (u in 1:num_elements(max_count)) {
    int unit_start = unit_offsets[u];
    int unit_end = unit_offsets[u + 1] - 1;
    int coef_start = coef_offsets[u];
    int coef_end = coef_offsets[u + 1] - 1;
    lp += nmix_negbin2_binomial_unit_lpmf(
      y[unit_start:unit_end] | mu[unit_start:unit_end],
      alpha[unit_start], abund[unit_start], max_count[u],
      log_factorial[u], log_coef[coef_start:coef_end]);
  }
  return lp;
}
