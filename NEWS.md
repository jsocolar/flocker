# flocker 2.0 (development)

* Posterior predictive checks can group by a unit covariate, an aligned vector
  of labels, or species in augmented fits. Plot the checks by group or use
  `ppc_pvalues()` to compare Bayesian p-values across groups.

* Added `spatial_join_counts()` to compare observed and replicated positive
  joins across distance bands in kilometers using `sf` point coordinates. The
  default selects distance bands from within-group nearest-neighbor distances
  and standardizes for the number of detected units. Supply explicit breaks
  or use `gaussian_weights()` for distance weighting. Use `statistic = "raw"`
  to compare counts or weighted sums directly.

* Added `pp_check_flocker()` for custom posterior predictive discrepancies on
  occupancy and N-mixture fits, and `detection_history()` for comparing ordered
  binary histories across cohorts of comparable survey effort. The default
  history plot groups distributions by the number of detections. Use
  `plot(result, style = "interval")` for a shared count scale.

* Rep-constant single-season occupancy data and fits retain ordered detection
  histories in metadata for post-processing.

* `get_Z()` and `predict_flocker()` support `history_condition = "level2"`
  for two-level single-season and augmented occupancy models. They condition
  group presence on the full fitted survey histories and predict fresh unit
  occupancy at the requested covariates. Augmented predictions can use fitted
  observed species and pseudospecies. Any supplied `new_data` must be
  formatted with `obs = NULL`.

* Mixed predictive checking in `predict_flocker()` requires
  `history_condition = FALSE` for all occupancy models.

* `make_flocker_data()` and `make_nmix_data()` accept `obs = NULL` for
  covariate-only predictions. Supply event covariates or `n_visits` for
  visit-level predictions. Matching trailing `NA`s in the event covariates
  mark unsampled visits. Fitting, `history_condition = TRUE`, and
  log-likelihood evaluation require data with observed histories.

* Occupancy fitting functions now select the augmented likelihood from
  `make_flocker_data(type = "augmented")`. Remove the `augmented` argument
  from calls to `flock()`, `flocker_stancode()`, `flocker_standata()`, and
  `get_flocker_prior()`. Pass subsequent arguments such as `threads` by name
  when migrating positional calls.

* Removed the unused `ff_global_max_count` column and `ff_sum_count`
  auxiliary field from new N-mixture packed data. Existing packed data remain
  usable.

* Removed the `boot` dependency and exported `logit()` and `inv_logit()`
  as wrappers around the corresponding functions in `stats`.

* Preserved fitted correlations between occupancy model components when
  sampling group-level effects for new levels in fitted values, state and
  detection predictions, and log likelihoods.

* Fixed occupancy PSIS-LOO to compute relative effective sample sizes on the
  likelihood scale and retain draws from every chain when thinning.

* Fixed native brms posterior draws and expected detection counts for
  single-season rep-constant models. `predict_flocker()` now marks unsampled
  visits as missing for these models.

* Centered intercepts for detection, occupancy, colonization, extinction, and
  meta-occupancy now default to `logistic(0, 1)` on the logit scale,
  independently of the packed response.

* The centered autologistic intercept now defaults to `student_t(3, 3, 2)`
  with 3 degrees of freedom, location 3, and scale 2 on the log odds-ratio scale.

* Occupancy group-level, spline, and Gaussian-process standard deviations
  (`sd`, `sds`, and `sdgp`) use a half-Student-t prior with 3 degrees of
  freedom and a fixed scale of 2.5, independently of the packed response.

* Occupancy Gaussian-process length scales use brms distance calibration on
  the predictor rows used by each likelihood component.

* N-mixture centered detection intercepts default to `logistic(0, 1)`.
  Baseline mean abundance has a lognormal prior with log-scale SD 2 and
  median `max(0.7, 2 * mean count)`. Each closure unit contributes equally
  to the mean count regardless of its number of visits.

* N-mixture detection SD priors (`sd`, `sds`, and `sdgp`) match brms
  logistic regression. Abundance SD priors use the brms log-link rule
  applied to mean observed counts per closure unit.

* Added `negbin2_betabinomial` N-mixtures, combining NB2 abundance with
  visit-specific beta-binomial detection. Fitting, simulation, and
  post-processing use the existing `f_shape` and `f_rho` formulas. The
  adaptive sum uses a bound for the NB2 tail and accepts `max_terms`.

* Added exact NB2-binomial N-mixture likelihoods using the Haines
  falling-factorial marginalization, with `f_shape` distributional regression
  for log NB2 shape. Both NB2 variants use an inverse-gamma(0.4, 0.3) prior
  on baseline shape when the formula has a centered intercept, matching the
  brms prior for constant NB2 shape.

* Occupancy likelihoods now use local block lengths, allowing contiguous slices
  of complete units, series, or second-level groups to be evaluated independently.
  This prepares for block-based threading; threading is not enabled here.
  The rep-constant `single_C` format is unchanged.

* Added adaptively truncated Poisson beta-binomial N-mixture fitting via
  `nmix(..., family = "poisson_betabinomial")`, with an `f_rho` formula for
  the logit beta-binomial overdispersion and a triangular prior on the
  inverse-logit of its centered intercept, whether the formula is omitted
  or supplied.
  `fitted_nmix()`, `predict_nmix()`, `get_N()`, `log_lik_nmix()`, and the LOO
  helpers support this family.

* Added `simulate_nmix_data()` and an explicitly cached N-mixture SBC article
  source (`sbc_nmix`) with visit-varying detection and ragged visit histories.

* Added `log_lik_nmix()`, `loo_nmix()`, and `loo_compare_nmix()` for exact
  marginal unit likelihoods and leave-one-unit-out model comparison.

* Added `predict_nmix()` for replicated visit counts, sharing latent abundance
  within units and optionally conditioning abundance on observed histories.
* Anecdotal results suggest significant efficiency gains for multiseason and
  data-augmented models under the new data format and likelihood implementations.
  The full SBC workflow completed in approximately half its previous wall time;
  this was not a controlled performance benchmark.

# flocker 1.1-1

* Added `get_N()` for exact conditional mean abundance or latent abundance draws
  from Poisson-binomial N-mixture models, including formatted new data.

* Construct occupancy and N-mixture formulas directly from R expressions,
  preserving formula environments, nested formulas, and brms formula settings.

* Added `fitted_nmix()` for unit-level expected abundance and visit-level
  detection probabilities, including formatted new data and posterior summaries.

* Added `nmix()` for exact Poisson-binomial N-mixture fitting, with
  `nmix_stancode()`, `nmix_standata()`, and `get_nmix_prior()` inspection helpers.

* For 2.0, removed the model-specific public data formatters
  `make_flocker_data_static()`, `make_flocker_data_dynamic()`,
  `make_flocker_data_augmented()`, and `make_flocker_data_twolevel_single()`.
  Use `make_flocker_data()` with the appropriate `type` instead.

* Fixed single-visit event formatting dropping the dimensions of its index table.
* Added deterministic characterization tests for packing and reconstruction ahead
  of the version 2 schema rewrite.

# flocker 1.1-0

* Added the `twolevel_single` model family for single-season occupancy models
  in which groups of closure units may themselves be structurally absent.
  Users specify the grouping factor with `level2_group`, may supply a separate
  table of group-level predictors with `level2_covs`, and model group-level
  occupancy with `f_meta`.
* Refactored the data-augmented model as a special case of the general
  two-level model, with shared data formatting, likelihood, fitting, and
  post-processing machinery.
* Breaking change for augmented models: every species supplied in the original
  `obs` array must have at least one detection. Never-observed pseudospecies
  must instead be added through `n_aug`.
* Breaking change for augmented models: `get_Z()` now returns a list containing
  `unit` states for species-site combinations and `level2` states for species.
  Generic two-level models use the same return structure. Joint samples from
  the two levels are mutually consistent.
* Two-level outputs from `get_Z()`, `log_lik_flocker()`, and `loo_flocker()` now
  retain user-supplied group names. Augmented models similarly retain supplied
  species names and assign stable names to augmented pseudospecies.
* Improved the numerical stability of two-level log-likelihood calculations by
  evaluating occupancy mixtures in log space.
* Corrected backward smoothing and backward sampling of latent states from
  multiseason models so that both use the appropriate transition probabilities
  and future-data likelihoods.
* Corrected history-conditioned `get_Z()` calculations for augmented models
  and when using `new_data`, including rep-constant models. Augmented
  group-level probabilities now marginalize over unit occupancy and incorporate
  the fitted group-level occupancy probability.
* Fixed expansion of user-supplied unit and event covariates in
  `simulate_flocker_data()` so that values are shared across species at each
  unit or visit, and allowed `make_flocker_data()` to accept data-frame
  observation inputs as documented.
* Fixed reconstruction of maximally ragged observation and covariate arrays,
  including multiseason data with a final season that is unobserved in every
  series, and made post-processing robust when exactly one posterior draw is
  requested.
* Fitted models and formatted data objects are now tagged with the version of
  `flocker` that created them. Two-level packing metadata is stored separately
  from the underlying `brmsfit` data.

# flocker 1.0-2
* fixed a bug that resulted in incorrect log likelihoods returned by log_lik_flocker for the data augmented model. Model fitting was not affected, and posteriors were correct.
* log-likelihood computations now enabled over new data.
* dramatically improved efficiency in certain post-processing functions for multiseason models
* CI runs properly
* backend hygiene improvements
* updated compatibility with upcoming changes to `loo_compare()` output
  structure in the `loo` package (> 2.9.0), which now returns a data frame
  instead of a matrix and includes additional diagnostic columns.

# flocker 1.0-1
* fixed a bug that was throwing an uninformative error when making predictions in multiseason models where history_condition is TRUE
* dramatic efficiency improvements to `get_positions` as applied to multiseason models.
* groundwork laid for enabling log-likelihood computations over new data.


# flocker 1.0-0

* Initial CRAN submission.
* Fixed bug in mixed predictive checking.
* Fixed bug that prevented post-processing with new data with different 
numbers of visits/seasons than original data.
* Substantially more thorough unit testing.
* Removed testing dependency on `cmdstanr` (not on CRAN)
* Refactored to avoid shipping large objects as package data
