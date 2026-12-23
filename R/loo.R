#' Compute loo for flocker_fit objects
#' @param x a flocker_fit object or a list of flocker_fit objects
#' @param thin specify the amount of thinning required. 1 or NULL implies no thinning, 2 implies every other value, 3 every third, etc.
#' @return A loo object or a list of loo objects. For two-level models, the
#'   pointwise values are named by level-two group.
#' @export
#' @examples 
#' \dontrun{
#' loo_flocker(example_flocker_model_single)
#' }
loo_flocker <- function(x, thin = NULL) {
  if (!(is_flocker_fit(x) | is.list(x))) {
    stop("x must be a flocker_fit object or a list of flocker_fit objects")
  }
  if ("list" %in% class(x)) {
    for(i in 1:length(x)) {
      if (!is_flocker_fit(x[[i]])) {
        stop(paste0("x is a list, but x[[", i, "]] is not a flocker_fit object."))
      }
    }
  }
  
  if (is_flocker_fit(x)) {
    out <- loo_flocker_onefit(x, thin = thin)
  } else {
    out <- list()
    for (i in 1:length(x)) {
      out[[i]] <- loo_flocker_onefit(x[[i]], thin = thin)
    }
    names(out) <- names(x)
  }
  out
}

#' Compute loo for a single flocker_fit object
#' @param x a flocker_fit object
#' @param thin specify the amount of thinning required. 1 or NULL implies no thinning, 2 implies every other value, 3 every third, etc.
#' @return a loo object
#' @noRd
loo_flocker_onefit <- function(x, thin = NULL) {
  type_flocker_fit(x)
  if (is.null(thin)) thin <- 1L
  if (!is_one_pos_int(thin)) {
    stop("thin must be a positive integer or NULL.")
  }
  loo_from_fit(x, thin, log_lik_flocker)
}

#' LOO comparisons for flocker models. 
#' @param model_list a list of flocker_fit objects.
#' @param thin specify the amount of thinning required. 1 or NULL results in no 
#'    thinning, 2 retains every other value, 3 every third, etc.
#' @param model_names An optional vector of names for the models.
#' @return a `compare.loo` object
#' @export
#' @examples
#' \dontrun{
#' ml <- rep(list(example_flocker_model_single), 3)
#' loo_compare_flocker(ml)
#' }
loo_compare_flocker <- function(model_list, model_names = NULL, thin = NULL) {
  if (!("list" %in% class(model_list))) {
    stop("model_list must be a list of flocker_fit objects.")
  }
  if (length(model_list) < 2L) {
    stop("model_list must contain at least two flocker_fit objects.")
  }
  occupancy_loo <- loo_flocker(model_list, thin = thin)
  if (!is.null(model_names)) {
    names(occupancy_loo) <- model_names
  }
  loo::loo_compare(occupancy_loo)
}

#' Leave-one-unit-out cross-validation for N-mixture models
#' @param x An nmix fit or a nonempty list of nmix fits.
#' @param thin Positive integer thinning interval within each chain; NULL means 1.
#' @return A loo object, or a correspondingly named list of loo objects.
#' @details Each held-out observation is a unit's complete visit history.
#'   Abundance is marginalized, while model coefficients and group effects
#'   remain posterior draws. Inspect Pareto-k diagnostics before interpreting
#'   results. This does not implement leave-one-visit-out cross-validation,
#'   moment matching, or automatic refitting of problematic units.
#' @export
loo_nmix <- function(x, thin = NULL) {
  if (is.null(thin)) thin <- 1L
  if (!is_one_pos_int(thin)) {
    stop("thin must be a positive integer or NULL.")
  }
  if (is_nmix_fit(x)) return(loo_nmix_onefit(x, thin))
  if (!is.list(x) || !length(x) || !all(vapply(x, is_nmix_fit, logical(1)))) {
    stop("x must be an nmix fit or a nonempty list of nmix fits.")
  }
  lapply(x, loo_nmix_onefit, thin = thin)
}

loo_nmix_onefit <- function(x, thin) {
  loo_from_fit(x, thin, log_lik_nmix)
}

#' Compare N-mixture models using leave-one-unit-out cross-validation
#' @param model_list A list of at least two nmix fits to the same ordered counts.
#' @param model_names Optional distinct names for the models.
#' @inheritParams loo_nmix
#' @return The comparison table returned by \code{loo::loo_compare()}.
#' @export
loo_compare_nmix <- function(model_list, model_names = NULL, thin = NULL) {
  if (!is.list(model_list) || is_nmix_fit(model_list) || length(model_list) < 2L ||
      !all(vapply(model_list, is_nmix_fit, logical(1)))) {
    stop("model_list must contain at least two nmix fits.")
  }
  histories <- lapply(model_list, function(fit) {
    index <- get_flocker_metadata(fit)$original_to_packed
    array(fit$data$ff_y[index], dim(index), dimnames(index))
  })
  if (!all(vapply(histories, identical, logical(1), histories[[1L]]))) {
    stop("Models must use the same counts, missing visits, and unit/visit ordering and names.")
  }
  if (!is.null(model_names) && (!is.character(model_names) ||
      length(model_names) != length(model_list) || anyNA(model_names) ||
      any(!nzchar(model_names)) || anyDuplicated(model_names))) {
    stop("model_names must supply one distinct nonempty name per model.")
  }
  results <- loo_nmix(model_list, thin = thin)
  if (!is.null(model_names)) names(results) <- model_names
  loo::loo_compare(results)
}

loo_from_fit <- function(x, thin, log_lik) {
  niter <- brms::niterations(x)
  nchains <- brms::nchains(x)
  keep <- seq(1L, niter, by = thin)
  chain_ids <- rep(seq_len(nchains), each = length(keep))
  draw_ids <- (chain_ids - 1L) * niter + rep(keep, times = nchains)
  ll <- log_lik(x, draw_ids = draw_ids)

  # Scaling each likelihood column avoids underflow and preserves its relative ESS.
  likelihood <- exp(sweep(ll, 2L, apply(ll, 2L, max), "-"))
  out <- loo::loo(ll, r_eff = loo::relative_eff(likelihood, chain_id = chain_ids))
  rownames(out$pointwise) <- colnames(ll)
  out
}
