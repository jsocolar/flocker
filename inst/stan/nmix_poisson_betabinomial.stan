// Poisson abundance with visit-specific beta-binomial detection.
// Each visit has an independent beta-distributed detection probability.
// The abundance sum is truncated adaptively using a geometric upper bound
// on every future likelihood-term ratio.

real nmix_betabinomial_log_rho(int n, real log_lambda, array[] int y) {
  real out = log_lambda - log(1.0 * (n + 1));
  for (t in 1:num_elements(y)) {
    if (y[t] > 0) {
      out += log(1.0 * (n + 1)) - log(1.0 * (n + 1 - y[t]));
    }
  }
  return out;
}

int nmix_betabinomial_find_krho(int m, real log_lambda, array[] int y) {
  int lo = m - 1;
  int hi = m;
  real log_rho_target = log(0.8);
  while (nmix_betabinomial_log_rho(hi, log_lambda, y) > log_rho_target) {
    lo = hi;
    if (hi == 0) hi = 1;
    else hi *= 2;
  }
  while (hi - lo > 1) {
    int mid = lo + (hi - lo) / 2;
    if (nmix_betabinomial_log_rho(mid, log_lambda, y) <= log_rho_target) {
      hi = mid;
    } else {
      lo = mid;
    }
  }
  return hi;
}

real nmix_betabinomial_log_term(int n, array[] int y, vector alpha,
                                vector beta, real log_lambda,
                                real lambda, real log_factorial) {
  int n_visit = num_elements(y);
  real out = -lambda + n * log_lambda
             + (n_visit - 1) * lgamma(1.0 * (n + 1))
             - log_factorial;
  for (t in 1:n_visit) {
    out += -lgamma(1.0 * (n - y[t] + 1))
           + lbeta(y[t] + alpha[t], n - y[t] + beta[t])
           - lbeta(alpha[t], beta[t]);
  }
  return out;
}

vector nmix_betabinomial_log_terms_block(int start, int block_len,
                                         array[] int y, vector alpha,
                                         vector beta, real log_lambda,
                                         real lambda,
                                         real log_factorial) {
  int n_visit = num_elements(y);
  vector[block_len] n_values;
  vector[block_len] out;
  for (b in 1:block_len) n_values[b] = start + b - 1;
  out[1] = nmix_betabinomial_log_term(start, y, alpha, beta, log_lambda,
                                       lambda, log_factorial);
  if (block_len > 1) {
    vector[block_len - 1] n = n_values[1:(block_len - 1)];
    vector[block_len - 1] log_ratio = log_lambda - log(n + 1);
    for (t in 1:n_visit) {
      log_ratio += log(n + 1) - log(n + 1 - y[t])
                   + log(n - y[t] + beta[t])
                   - log(n + alpha[t] + beta[t]);
    }
    out[2:block_len] = rep_vector(out[1], block_len - 1)
                       + cumulative_sum(log_ratio);
  }
  return out;
}

real nmix_poisson_betabinomial_unit_lpmf(
    array[] int y, vector mu, vector phi, real log_lambda,
    int max_count, int sum_count, real log_factorial, int nunit) {
  real log_total_tolerance = log(1e-6);
  int max_block_len = 4096;
  int n_visit = num_elements(y);
  vector[n_visit] alpha = rep_vector(0, n_visit);
  vector[n_visit] beta = rep_vector(0, n_visit);
  real lambda = exp(log_lambda);
  real sum_p = 0;
  real data_abundance;
  int m = max_count;
  int krho = nmix_betabinomial_find_krho(m, log_lambda, y);
  real heuristic_target;
  int heuristic_end;
  int planned_end;
  int endpoint = m - 1;
  real log_sum = negative_infinity();
  real log_last_term = negative_infinity();
  real log_site_tolerance = log_total_tolerance - log(nunit);

  for (t in 1:n_visit) {
    real p = inv_logit(mu[t]);
    real phi_value = exp(phi[t]);
    alpha[t] = p * phi_value;
    beta[t] = (1 - p) * phi_value;
    sum_p += p;
  }
  if (sum_p > 0) data_abundance = sum_count / sum_p;
  else data_abundance = positive_infinity();
  heuristic_target = fmin(lambda + 4 * sqrt(lambda),
                          1.5 * data_abundance);
  heuristic_end = m + 20;
  if (heuristic_end < heuristic_target) {
    int lo = heuristic_end;
    int hi = heuristic_end;
    while (hi < heuristic_target) {
      lo = hi;
      hi = 2 * hi + 1;
    }
    while (hi - lo > 1) {
      int mid = lo + (hi - lo) / 2;
      if (mid >= heuristic_target) hi = mid;
      else lo = mid;
    }
    heuristic_end = hi;
  }
  planned_end = heuristic_end;
  if (planned_end < krho) planned_end = krho;

  while (1) {
    while (endpoint < planned_end) {
      int start = endpoint + 1;
      int block_len = planned_end - endpoint;
      if (block_len > max_block_len) block_len = max_block_len;
      vector[block_len] log_terms = nmix_betabinomial_log_terms_block(
        start, block_len, y, alpha, beta, log_lambda, lambda,
        log_factorial);
      log_sum = log_sum_exp(log_sum, log_sum_exp(log_terms));
      log_last_term = log_terms[block_len];
      endpoint += block_len;
    }

    {
      real log_rho = nmix_betabinomial_log_rho(endpoint, log_lambda, y);
      real log_tail_bound = log_last_term + log_rho
                            - log1m_exp(log_rho);
      real log_target = log_sum + log_site_tolerance;
      if (log_tail_bound <= log_target) return log_sum;
      {
        real log_gap = log_tail_bound - log_target;
        real jump_target = log_gap / -log_rho + 1;
        int jump = 1;
        if (jump_target >= 100000) jump = 100000;
        else if (jump_target > 1) {
          int jump_lo = 1;
          int jump_hi = 100000;
          while (jump_hi - jump_lo > 1) {
            int mid = jump_lo + (jump_hi - jump_lo) / 2;
            if (mid >= jump_target) jump_hi = mid;
            else jump_lo = mid;
          }
          jump = jump_hi;
        }
        planned_end = endpoint + jump;
      }
    }
  }
}

real nmix_poisson_betabinomial_lpmf(
    array[] int y, vector mu, vector phi, vector abund,
    array[] int unit_offsets, array[] int max_count,
    array[] int sum_count, vector log_factorial) {
  real total_lp = 0;
  int nunit = num_elements(max_count);
  for (u in 1:nunit) {
    int unit_start = unit_offsets[u];
    int unit_end = unit_offsets[u + 1] - 1;
    total_lp += nmix_poisson_betabinomial_unit_lpmf(
      y[unit_start:unit_end] | mu[unit_start:unit_end],
      phi[unit_start:unit_end], abund[unit_start], max_count[u],
      sum_count[u], log_factorial[u], nunit);
  }
  return total_lp;
}
