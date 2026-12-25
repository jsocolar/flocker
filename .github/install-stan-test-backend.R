remotes::install_github(
  "paul-buerkner/brms@79e84a3b592f01d541d4f735d11228fadf7f002a",
  dependencies = NA,
  upgrade = "never"
)
if (!stanli::stanli_available()) stanli::stanli_install()
stopifnot(stanli::stanli_available())
