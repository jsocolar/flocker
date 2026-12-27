real flocker_logit_beta_lpdf(real eta, real a, real b) {
  return a * log_inv_logit(eta) + b * log1m_inv_logit(eta) - lbeta(a, b);
}
real flocker_logit_beta_rng(real a, real b) {
  return logit(beta_rng(a, b));
}
