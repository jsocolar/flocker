remotes::install_github(
  "seantalts/stanli@v0.44.1",
  subdir = "r",
  dependencies = NA,
  upgrade = "never"
)
remotes::install_github(
  "paul-buerkner/brms@79e84a3b592f01d541d4f735d11228fadf7f002a",
  dependencies = NA,
  upgrade = "never"
)
if (!stanli::stanli_available()) stanli::stanli_install()
model <- stanli::stanli_model(code = "parameters { real x; } model { x ~ normal(0, 1); }")
stopifnot(is.finite(stanli::log_prob_grad(model, 0)$lp))
