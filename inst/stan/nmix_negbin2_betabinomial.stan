// NB2 abundance with independent visit-specific beta-binomial detection.
// The Poisson beta-binomial source supplies the shared detection recurrence.
// Here alpha is the NB2 inverse shape, with variance lambda + alpha * lambda^2.

real nmix_negbin2_betabinomial_log_ratio_base(int n, real log_lambda,
                                               real log_alpha) {
  real log_n_alpha = n == 0 ? 0 : log1p_exp(log(1.0 * n) + log_alpha);
  return log_lambda - log1p_exp(log_lambda + log_alpha) + log_n_alpha;
}

real nmix_negbin2_betabinomial_log_tail_ratio(int n, array[] int y,
                                               real log_lambda,
                                               real log_alpha) {
  real log_n_plus_one = log(1.0 * n + 1);
  real log_q = log_inv_logit(log_lambda + log_alpha);
  real log_base = nmix_negbin2_betabinomial_log_ratio_base(n, log_lambda,
                                                            log_alpha);
  // The NB2 prior ratio tends to q. Its factor (n + shape)/(n + 1)
  // is bounded by its value at n or by 1, whichever is larger.
  real out = fmax(log_q, log_base - log_n_plus_one);
  for (t in 1:num_elements(y)) {
    if (y[t] > 0) {
      out += log_n_plus_one - log(1.0 * n + 1 - y[t]);
    }
  }
  return out;
}

real nmix_negbin2_betabinomial_unit_lpmf(
    array[] int y, vector mu, vector lp_rho, real log_lambda, real log_alpha,
    int max_count, int nunit, int max_terms) {
  int n_visit = num_elements(y);
  vector[n_visit] a;
  vector[n_visit] b;
  real log_sum = negative_infinity();
  real log_last = negative_infinity();
  int n = max_count;
  int terms_done = 0;
  real log_tolerance = log(1e-6) - log(nunit);
  if (is_nan(log_alpha) || is_inf(log_alpha) ||
      is_inf(exp(-log_alpha)) || exp(-log_alpha) <= 0 ||
      is_nan(log_lambda) || is_inf(log_lambda)) {
    reject("Invalid NB2 abundance parameters in unit ", nunit);
  }
  for (t in 1:n_visit) {
    a[t] = exp(log_inv_logit(mu[t]) - lp_rho[t]);
    b[t] = exp(log1m_inv_logit(mu[t]) - lp_rho[t]);
    if (is_nan(a[t]) || is_inf(a[t]) || a[t] <= 0 ||
        is_nan(b[t]) || is_inf(b[t]) || b[t] <= 0) {
      reject("Invalid beta-binomial shapes in unit ", nunit);
    }
  }
  while (terms_done < max_terms) {
    real log_next;
    if (terms_done == 0) {
      log_next = neg_binomial_2_log_lpmf(n | log_lambda, exp(-log_alpha));
      for (t in 1:n_visit) {
        log_next += lchoose(n, y[t]) + lbeta(y[t] + a[t], n - y[t] + b[t])
                    - lbeta(a[t], b[t]);
      }
    } else {
      real log_ratio = nmix_negbin2_betabinomial_log_ratio_base(n - 1, log_lambda,
                                                                 log_alpha)
                       + nmix_betabinomial_log_rho_count(n - 1, y);
      log_next = log_last + nmix_betabinomial_log_adjacent_term_ratio(
        n - 1, y, a, b, log_ratio);
    }
    log_sum = log_sum_exp(log_sum, log_next);
    log_last = log_next;
    if (is_nan(log_sum) || is_inf(log_sum)) {
      reject("Non-finite NB2 beta-binomial partial sum in unit ", nunit);
    }
    {
      real log_bound = nmix_negbin2_betabinomial_log_tail_ratio(
        n, y, log_lambda, log_alpha);
      if (is_nan(log_bound)) reject("Invalid NB2 beta-binomial tail bound.");
      if (log_bound < 0 &&
          log_last + log_bound - log1m_exp(log_bound) <= log_sum + log_tolerance) {
        return log_sum;
      }
    }
    terms_done += 1;
    if (terms_done < max_terms) n += 1;
  }
  reject("Adaptive NB2 beta-binomial sum exceeded max_terms (", max_terms,
         ") for unit ", nunit, "; increase max_terms or revise the model.");
  return negative_infinity();
}

real nmix_negbin2_betabinomial_lpmf(
    array[] int y, vector mu, vector lp_rho, vector lp_alpha, vector lp_abund,
    array[] int unit_offsets, array[] int max_count, int max_terms) {
  real lp = 0;
  int nunit = num_elements(max_count);
  for (u in 1:nunit) {
    int first = unit_offsets[u];
    int last = unit_offsets[u + 1] - 1;
    lp += nmix_negbin2_betabinomial_unit_lpmf(y[first:last] | mu[first:last],
      lp_rho[first:last], lp_abund[first], lp_alpha[first], max_count[u], nunit,
      max_terms);
  }
  return lp;
}
