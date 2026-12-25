stan_test_cache_dir <- function() {
  if (!identical(Sys.getenv("NOT_CRAN"), "true")) return("")
  Sys.getenv("FLOCKER_TEST_STAN_CACHE_DIR",
             file.path(tools::R_user_dir("flocker", "cache"), "stan"))
}

stan_test_toolchain <- function() {
  packages <- c("rstan", "StanHeaders", "Rcpp", "RcppEigen", "RcppParallel", "BH", "inline")
  makevars <- c(list.files(path.expand("~/.R"), "^Makevars", full.names = TRUE),
                file.path(R.home("etc"), "Makevars.site"),
                Sys.getenv(c("R_MAKEVARS_USER", "R_MAKEVARS_SITE")))
  makevars <- unique(makevars[file.exists(makevars) & !dir.exists(makevars)])
  compilers <- unique(unname(Sys.which(c("c++", "clang++", "g++"))))
  compilers <- compilers[nzchar(compilers)]
  list(
    version = 1L,
    R = R.version,
    platform = Sys.info()[c("sysname", "release", "version", "machine")],
    packages = lapply(packages, function(package) {
      path <- find.package(package, quiet = TRUE)
      if (length(path)) {
        read.dcf(file.path(path, "DESCRIPTION"), fields = c("Version", "Built"))
      }
    }),
    config = system2(file.path(R.home("bin"), "R"), "CMD config --all",
                     stdout = TRUE, stderr = TRUE),
    makevars = tools::md5sum(makevars),
    compilers = file.info(compilers)[c("size", "mtime")],
    environment = Sys.getenv(c("PATH", "MAKE", "MAKEFLAGS", "CC", "CXX", "CXX17",
                               "CXXFLAGS", "CXX17FLAGS", "CPPFLAGS", "LDFLAGS",
                               "PKG_CPPFLAGS", "PKG_CXXFLAGS", "PKG_LIBS", "SDKROOT",
                               "MACOSX_DEPLOYMENT_TARGET", "BINPREF", "RTOOLS44_HOME",
                               "RTOOLS45_HOME", "RTOOLS46_HOME", "STAN_NUM_THREADS")),
    stanc = options()[startsWith(names(options()), "stanc.")],
    rstan = lapply(c("boost_lib", "eigen_lib", "threads_per_chain"), rstan::rstan_options)
  )
}

with_stan_test_cache <- function(code, run, directory = stan_test_cache_dir()) {
  if (!nzchar(directory)) return(run(list()))
  code <- as.character(code)
  key <- fixture_hash(list(code = code, toolchain = stan_test_toolchain()))
  stage <- tempfile("flocker-stan-")
  dir.create(stage)
  on.exit(unlink(stage, recursive = TRUE))
  source <- file.path(stage, paste0(key, ".stan"))
  model <- file.path(stage, paste0(key, ".rds"))
  cached <- file.path(directory, basename(model))
  writeLines(sub("\n$", "", code), source)

  # RStan needs a stable basename. Give each caller a private copy so an
  # interrupted compile or a concurrent test run cannot corrupt the cache.
  if (file.exists(cached)) {
    copied <- suppressWarnings(file.copy(cached, model))
    valid <- copied && tryCatch(methods::is(readRDS(model), "stanmodel"),
                                error = function(e) FALSE)
    if (!valid) unlink(model)
  }
  run_source <- readLines(source)
  # RStan's inline compiler can leave these set after a build. Preserve the
  # caller's flags so later keys do not depend on whether a model was rebuilt.
  flags <- Sys.getenv(c("PKG_CPPFLAGS", "PKG_LIBS"), unset = NA_character_)
  withr::local_envvar(flags)
  result <- run(list(file = source, auto_write = TRUE))

  # brms writes its actual model to source before compiling. Only publish
  # the result if that model matches the code we computed the key for.
  if (file.exists(model) && identical(readLines(source, warn = FALSE), run_source)) {
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    pending <- tempfile(tmpdir = directory)
    on.exit(unlink(pending), add = TRUE)
    if (dir.exists(directory) && suppressWarnings(file.copy(model, pending))) {
      suppressWarnings(file.rename(pending, cached))
    }
  }
  result
}

compile_stan_test_model <- function(code) {
  with_stan_test_cache(code, function(args) {
    if (!length(args)) return(rstan::stan_model(model_code = code))
    rstan::stan_model(file = args$file, auto_write = args$auto_write)
  })
}

fit_stan_test_model <- function(fit, stancode, ...) {
  args <- list(...)
  args$backend <- "rstan"
  directory <- stan_test_cache_dir()
  if (!nzchar(directory) || !"stan_model_args" %in% names(formals(brms::brm))) {
    return(do.call(fit, args))
  }
  with_stan_test_cache(do.call(stancode, args), function(compile_args) {
    args$stan_model_args <- compile_args
    args$save_model <- compile_args$file
    do.call(fit, args)
  }, directory)
}
