real flocker_log_inv_gamma_lpdf(real eta, real a, real b) {
  return a * log(b) - lgamma(a) - a * eta - b * exp(-eta);
}
real flocker_log_inv_gamma_rng(real a, real b) {
  return -log(gamma_rng(a, b));
}
