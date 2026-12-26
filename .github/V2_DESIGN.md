# flocker 2.0 design

This document records the design decisions for the version 2.0 development
cycle. It is intended to be sufficient context for a contributor beginning
work without access to the conversation in which the decisions were made.

The immediate release preceding this work is flocker 1.1, whose principal
change is the general `twolevel_single` occupancy family and the refactoring of
the augmented model as a special case of that family. Version 2.0 is the place
to make a deliberate compatibility break in the packed-data and
post-processing contracts before adding more ecological model classes.

## Priorities and scope

The first objective is a stable, dimension-independent packed-data schema and
a simpler internal architecture. New model classes should not be added on top
of the old dimension-dependent schema and then immediately migrated.

After the 2.0 foundation is in place, the highest-priority new model class is
N-mixture. Other plausible additions include two-level multiseason occupancy,
waiting-time likelihoods, false-positive occupancy models, and eventually CJS
and other wildlife models. These need not all enter the first 2.x release.

The design should make subsequent model families additive. In particular,
adding a family should not require another packed-data compatibility break or
new meanings for existing auxiliary Stan variables.

Threading is not part of the 2.0 deliverable. Known-state information is also
deferred. Both should remain possible without another schema redesign.

## Vocabulary

Use the following ecological levels consistently:

- **event**: one observation occasion or visit;
- **unit**: one closure unit, such as a site-season;
- **series**: an ordered collection of units in a dynamic model;
- **level-two group**: a collection of units, or potentially complete series,
  sharing a structural-presence state.

Posterior draws are not an ecological level. They always occupy the final
dimension of returned arrays.

## Public fitting functions

Keep `flock()` as the fitting function for occupancy models it naturally
supports. Give other ecological model classes clear literal names, beginning
with `nmix()` and potentially including `fit_cjs()`.

Do not invent parallel acronym puns for every model class. The connection
between names such as `flam()` and N-mixture models would impose unnecessary
cognitive work on users.

Some occupancy subclasses may eventually receive their own fitting functions,
for example `flock_fp()` for false-positive models or `flock_wt()` for
waiting-time models. This is especially appropriate when model classes are not
expected to cross and when separating them keeps most arguments to `flock()`
relevant to most calls.

Do not require users to construct a bespoke model-specification object.
Infer structural properties such as one versus two levels and single-season
versus multiseason from formatted data wherever possible. Retain explicit
arguments only for genuine choices that data cannot determine, such as the
form of dynamic occupancy or the initialization assumption.

Remove redundant fitting flags when the formatted-data type is authoritative.
For example, an `augmented` flag should not duplicate information already
encoded by the data object. Continue to reject incompatible formula/data
combinations early.

## Formula interface

Retain explicit `f_*` arguments rather than formula lists or public formula
specification objects. Keep all formula arguments together in each fitting
function signature and expose only formulas relevant to that function's model
classes. In `flock()`, move `f_meta` alongside the other formulas.

A combined `brmsformula` may remain available where advanced brms features
genuinely require it. Continue to reject `mvbrmsformula`: flocker has no
defined semantics for a genuinely multivariate response model.

The existing occupancy component vocabulary should remain stable where the
components apply:

- `det`: event-level detection;
- `occ`: unit-level occupancy;
- `colo`: unit transition colonization;
- `ex`: unit transition extinction;
- `auto`: unit transition autologistic effect;
- `Omega`: level-two group occupancy.

N-mixture should receive similarly clear abundance-specific terms rather than
forcing abundance parameters into occupancy terminology.

## Public data formatters

Keep `make_flocker_data()` as the occupancy formatter. Add separate ecological
formatters such as `make_nmix_data()` and potentially `make_cjs_data()`.
Keep analogous shared arguments parallel across these functions and add only
genuinely model-specific arguments.

The initial N-mixture formatter is expected to be a thin wrapper around shared
packing internals. Its most obvious distinction from occupancy formatting is
that `obs` accepts nonnegative integer counts greater than one.

Make specialized occupancy formatters internal implementation helpers. This
includes the current static, dynamic, augmented, and two-level single-season
formatters. Their historical public role was largely to give context to errors
that bubbled out of early formatter implementations. Once internal, remove the
`make_flocker_data()` messages saying that all errors must be interpreted in
the context of a named specialized formatter.

### Data role

Replace `newdata_checks` with:

```r
data_role = c("model_data", "new_data")
```

Store the selected role in metadata. Downstream functions must not infer it.

`model_data` means the object obeys fitting-compatible rules. It can still be
used for fitted values, state inference, posterior prediction, likelihoods,
and other post-processing. The name describes the formatting contract, not an
exclusive use.

`new_data` may retain prediction-only positions, including trailing
multiseason units with zero visits and visits whose outcomes are unknown.
Fitting functions must reject `new_data`; post-processing functions accept
both roles.

Likelihood calculations use only observed outcomes. Prediction-only units and
events are neutral to `log_lik_flocker()`.

## Formatted-object and metadata contract

Standardize formatted objects as containers with exactly two conceptual
parts:

```r
list(
  data = <data frame used by brms and/or Stan>,
  metadata = <information needed to interpret and reconstruct packed rows>
)
```

`data` contains only covariates and auxiliary columns consumed by brms or the
Stan likelihood. Do not add unused columns merely to make post-processing
convenient. In particular, never mutate or augment `brmsfit$data` after fitting.

Metadata should contain, where applicable:

- the ecological data/model type;
- `data_role`;
- the creating flocker package version;
- a packing-schema version independent of the package version;
- original dimensions and dimension names;
- packed-to-original and original-to-packed permutations;
- mappings among events, units, series, groups, and sites;
- group, species, series, unit, and event names;
- covariate names classified by ecological level;
- the set of conceptual positions retained for fitting or prediction.

Attach the same metadata object unchanged to a fitted model. Use
`get_flocker_metadata()` as the sole internal access path for metadata from
either formatted data or fitted models. Keep that helper internal unless a
specific user-facing need emerges.

Accept the breaking change from top-level fields such as
`flocker_data$n_rep` to `flocker_data$metadata$n_rep`. This also applies to
rep-constant single-season (`single_C`) models: retain their compact binomial
data representation and threading support, but use the same metadata container,
schema version, and data-role checks as all other families. Do not retain a
compatibility fallback for flat pre-2.0 objects.

## Packed-data schema

The old schema creates a variable number of columns such as
`ff_rep_index1`, ..., `ff_rep_indexM` and, for dynamic models,
`ff_unit_index1`, ..., `ff_unit_indexT`. Version 2 should replace these with a
fixed-width schema whose number of columns does not depend on the maximum
number of visits or seasons.

Design packing around the outer level at which the likelihood factorizes, not
around minimizing the number of auxiliary columns in isolation:

- ordinary single-season occupancy: unit;
- ordinary multiseason occupancy: series;
- two-level occupancy: level-two group;
- N-mixture: unit or series, according to model type.

Pack each outer likelihood block contiguously. Represent nested children with
segment counts. Add precomputed starts only where they materially simplify or
speed random access. Avoid full child-index vectors unless a model genuinely
requires noncontiguous membership.

Use domain-specific names for counts and offsets rather than abstract
parent/child terminology. The exact columns remain a prototype decision; the
principles above are settled.

Occupancy likelihoods use self-contained block lengths. `ff_unit_size` gives
its unit's row count at the first row of each unit, with `-99` elsewhere.
For multiseason models, `ff_series_size` analogously gives each complete
series' row count. `ff_Q` repeats each unit's detection indicator at every row.
Likelihoods walk from local row 1, advancing by each block length. These three
columns have fixed width regardless of visits or seasons.

Any contiguous slice of complete series contains everything needed to evaluate
its likelihood, without rebasing indices or accessing a global directory.
The same holds for complete units in one-level single-season models.
Reconstruction metadata retains global mappings independently. This prepares
for block-based brms threading without enabling threading in this change.
The packed schema marker is 2 for these layouts and `single_C`.

Retain leading and internal unvisited seasons using one placeholder row per
unit, with `ff_y = -99` and `ff_Q = 0`. Its emission probability is one under
either state; its process transition still contributes. Repeat actual unit
covariates at every visit and once on placeholders. Preserve supplied detection
covariates on placeholders; replace missing numeric values with the mean over
observed visits, and missing factor values with the first (reference) level.
Covariates must be observed at realized visits. Placeholder imputation and
visit-level expansion affect brms preprocessing, including centers and spline
bases; ignoring a placeholder's emission does not make its covariates inert.

For ordinary single-season models as well, `ff_Q` is a row-level unit detection
indicator, not a padded lookup table. Placeholder rows in multiseason models
have Q equal to zero. Likelihoods read Q at unit starts; multiseason forward
updates skip the unoccupied-state calculation when Q is one.

The two-level single-season implementation uses the same packing helper, with
`ff_group_size` in place of `ff_series_size`. Add
`ff_group_Q` on every row to indicate any detection in that row's group.
Unit lengths and unit Q remain local to the group exactly as in multiseason packing. Reject units
without visits. Repeat group covariates at every visit in their group.

Conditional on group occupancy, call the existing single-season Stan likelihood
on the group's row slices. The outer likelihood adds the group's log occupancy
probability when there is a detection; otherwise it mixes that occupied-group
likelihood with the probability of group absence. Reconstruction metadata
preserves original unit order and group names.

Augmented models use an adapter that adds zero-detection pseudospecies using
exactly the observed sampling mask, expands the site and event covariates over
species, and calls the same two-level packing workhorse. Species are the outer
groups and site-species combinations are units. Species labels and the original
site-by-visit-by-species shape live in metadata for reconstruction. The stable
augmented Stan function delegates to the two-level likelihood; its group
occupancy formula remains intercept-only. Both occupancy levels, predictions,
and per-species log likelihoods use the shared two-level post-processing path.
The adapter validates augmented inputs before creating internal `ff_species`
columns, so the shared workhorse does not repeat public input validation.

Explicitly represent zero-child segments. The multiseason placeholder policy
above is the accepted compromise for retaining unit predictors within brms's
single data frame.

For a possible future two-level multiseason model, allow a level-two group to
contain multiple complete series. Require each series to belong wholly to one
level-two group. Do not initially allow groups to cut across series: although
an ID mapping could represent that structure, the joint latent likelihood
generally would not factorize cleanly by either series or group.

Keep outer blocks clean enough that they could later be used as `reduce_sum`
slices, but do not implement or prototype threading during the 2.0 rewrite.

## Compatibility boundary

Version 2 establishes a hard boundary. Do not retain the old packing or
post-processing implementations and do not provide an automatic migration
path.

Store both the creating package version, for provenance, and a distinct
packing-schema version, for compatibility. Compatibility checks use the schema
version directly rather than parsing package versions.

Support exactly the current schema. Reject formatted objects with missing or
incompatible schema tags before fitting. Reject fitted models with incompatible
metadata in flocker-specific post-processing. Error messages should explain
that pre-2.0 objects require a compatible 1.x installation or refitting.
Native brms operations that do not depend on flocker metadata may continue to
work naturally.

There is intentionally no mitigation path that keeps old indexing code alive.
Removing that code is a primary benefit of the major release.

## Stable family definitions

Define one internal descriptor for every retained or newly added model family.
This is an implementation registry, not an object users construct. Each entry
should identify:

- required distributional parameters and links;
- required and optional formulas;
- supported formatted-data schemas;
- auxiliary Stan inputs and their meanings;
- outer likelihood factorization;
- pointwise log-likelihood unit;
- post-processing implementation;
- latent hierarchy;
- zero-visit and prediction-only semantics.

Custom Stan likelihood functions should be stable for a family and independent
of observed maximum visits, maximum seasons, or other dataset dimensions.
brms will still generate formula-specific model code; the objective is to stop
generating structurally different custom likelihoods and auxiliary schemas for
different data dimensions.

Preserve stable ecological ordering within each packed block and stable
meanings for all auxiliary inputs. Do not use Stan generated quantities for
latent-state reconstruction by default. Shared R post-processing can produce
states and coherent conditional samples without increasing saved fit size.
Add generated quantities only for a concrete capability that R
post-processing cannot supply reliably.

## Output contract

Return each fitted component only at its intrinsic ecological level:

- `det` by event;
- `occ`, `colo`, `ex`, and `auto` by unit or applicable transition;
- `Omega` once per level-two group.

Remove the current `unit_level` argument. Do not replace it with one hierarchy
argument that expands or aggregates components living at different levels.
An explicit expansion helper can be considered later if a real workflow needs
ancestor-level values repeated over descendants.

Keep `predict_flocker()` event-shaped. Keep `get_Z()` as an array for one-level
models and as a list with `unit` and `level2` elements for two-level models.
The latter guarantees that jointly sampled unit and group states are coherent.

Place posterior draws in the final dimension and never implicitly drop any
ecological or draw dimension, including for singleton dimensions and
one-draw requests. Summaries replace the draw dimension with a consistently
named summary dimension.

Preserve conceptual input dimensions and user-supplied dimension names.
Provide stable names for package-created entities such as augmented
pseudospecies. Values, names, and metadata mappings must remain synchronized
through all packing permutations.

### Unobserved multiseason units

Unit-level process output uses the conceptual unit grid of the input rather
than silently compressing to observed units.

For `model_data`, units that have no visits but are followed by later observed
units are internal parts of the latent process and receive values. Trailing
zero-visit units should not be retained in fitting rows merely to produce
output: their covariates could affect brms preprocessing despite contributing
no likelihood. Preserve their conceptual positions in metadata and return
`NA` there.

For `new_data`, retain trailing zero-visit units so process quantities can be
forecast. History-conditioned forecasts propagate from preceding observed
history. Hypothetical observations require a supplied event template and the
necessary event covariates; a unit with no supplied visits has no event-level
prediction.

The initial multiseason migration preserves the existing trailing-season
omission for both fitting and new data. Retaining trailing units for forecasts
is a subsequent prediction-API change, not part of the packing migration.

Under explicit initialization, `occ` applies at the first unit and transition
components begin afterward. Under equilibrium initialization, first-unit
`colo` and `ex`, or `colo` and `auto`, are meaningful: they determine the
equilibrium initial state under the interpretation that first-unit covariates
were stable before the observed series began.

## Prediction availability

Relevant post-processing functions should use:

```r
output_scope = c("covariate_complete", "observed")
```

The default is `"covariate_complete"`.

`"observed"` forces output to `NA` wherever the corresponding observation is
`NA`. `"covariate_complete"` returns predictions wherever all quantities
required by the fitted model are available. An `NA` outcome provides no
conditioning information but does not itself suppress prediction.

Observation prediction requires all model-required unit and event covariates.
Latent-state prediction requires all model-required unit covariates.

For a history-conditioned dynamic prediction, covariates must be available
along the latent path leading to the target. Ordinarily that means all
preceding units in the series. An observed detection anchors the state as
present, after which only the path from the last such detection is needed.
Initialization rules determine the required path when no detection provides an
anchor.

Do not implement arbitrary bespoke masks in flocker. Users can construct and
apply any other desired mask to returned values themselves.

## Known states: deferred but anticipated

Do not add a public known-presence or known-absence API during the initial 2.0
packing rewrite.

The schema must nevertheless give every latent-state entity a stable canonical
index and retain relevant zero-visit units so future constraints align directly
with packed entities. Leave a clear extension point for tri-state constraints:
unknown, known present, and known absent. These are state constraints, not
ordinary covariates.

During schema prototyping, decide whether unknown-valued constraint vectors
should be reserved in the initial Stan/data contract or whether they can be
added later without compromising stable family programs.

When implemented, known states should be coherent across applicable one-level,
two-level, and multiseason models. Detections contradicting known absence are
errors. Documentation must discuss the data-generating or ascertainment
assumptions behind external presence information. Dynamic models can enforce a
known state by excluding the contradictory state from marginalization in both
the forward likelihood and forward-backward state reconstruction.

## Threading: explicitly deferred

Do not expose or implement threading in version 2.0.

Useful flocker threading would slice complete ecological likelihood blocks.
Simply asking brms to compile or run its ordinary threaded path is not
obviously correct because brms also slices linear-predictor/design-matrix
work. A possible future implementation could use the cmdstanr backend, enable
threading at C++ compilation (for example through `make/local`), and call a
threaded custom likelihood while leaving brms's own slicing disabled. A cleaner
supported brms mechanism, potentially an upstream option for custom families,
would be preferable.

Preserving contiguous outer blocks makes later threading an additive
optimization rather than a public API or schema break. If implemented, serial
and threaded likelihoods must have dedicated numerical-equivalence tests.

## Required verification

Every retained or added family should receive tests appropriate to its risk:

- exact likelihood comparisons against an independent R calculation;
- event/unit/series/group packing and reconstruction round trips;
- maximally ragged data, including singleton children and empty allowable
  segments;
- preservation of names through nontrivial packing permutations;
- singleton ecological dimensions;
- fits containing one draw and post-processing requests selecting one draw;
- extreme-probability numerical-stability tests where marginal mixtures or
  forward algorithms are involved;
- targeted simulation-based calibration for major new or refactored
  likelihoods;
- explicit rejection of incompatible schema versions and `new_data` supplied
  to fitting functions.

Where practical, retain characterization tests showing that the 2.0 serial
likelihood agrees with 1.1 for equivalent supported inputs even though the
serialized object format is intentionally incompatible.

Tests that require fitted Stan models should use the local fixture cache during
development and continue to exercise fresh fixture construction in the full CI
or release-validation path.

## Test architecture and CRAN runtime

Keep strong statistical and integration guarantees without making CRAN compile
and sample one model for every supported family. Package checks should have
distinct verification tiers.

The CRAN deterministic tier should exercise every family without MCMC wherever
possible. It should include data packing and reconstruction round trips, exact
likelihood comparisons, simulation and validation tests, forward-backward
algorithms, array shaping and naming, singleton dimensions and draws, and
metadata behavior. Generate representative complete Stan programs for every
family and pass them through `rstan::stanc()` so that CRAN checks syntax and
Stan semantics without paying for C++ compilation and sampling for each one.

Retain one deliberately minimal end-to-end fit in the CRAN tier. It should use
a small intercept-only custom-family model, no random effects, and the minimum
sampling needed to verify compilation, fitting, metadata attachment, and one
representative post-processing operation. A mandatory sentinel test must fail
if this fit is skipped or unavailable; a green CRAN check must not result from
silently skipping every fitting test.

The full CI integration tier should fit one small model for every distinct
fitting implementation. Run the complete fitted-family matrix in one dedicated
Linux job rather than in every operating-system and R-version check. Other
matrix jobs can run the CRAN-sized tier plus selected platform-sensitive smoke
fits. Preserve at least one periodic or release-time cold build of every
fixture so that caches cannot conceal compilation failures.

Replace eager global fitting in `tests/testthat/setup.R` with lazy, per-family
fixture getters. A getter should first reuse an in-memory fixture, then read an
explicitly configured compatible local or CI cache, and fit only when a test
actually requests that family. Store and invalidate fixtures independently,
using the operating system, R version, relevant package versions, fixture
schema version, and fit-producing source as cache inputs. CRAN-skipped tests
must never trigger construction of their fixtures.

Do not ship full `brmsfit` fixtures in the source package. Generate small input
data and deterministic expected values at test time, and keep development and
CI fixture caches outside the package tarball. Separate post-processing into a
thin adapter that extracts linear predictors and metadata from a `brmsfit` and
deterministic helpers that accept ordinary arrays. Test the helpers extensively
with small synthetic draws; test the adapter with the CRAN smoke fit and full
CI fixtures. Avoid mocks that depend on undocumented `brmsfit` internals.

SBC remains a release-validation tier rather than an ordinary package test.
Run it before releases and after substantial likelihood or packing changes,
then cache only its rendered results for package vignettes. Adding a model
family should require deterministic tests, Stan semantic validation, one real
fit in full CI, and SBC where warranted, but should not automatically add
another fitted model to the CRAN check.

During the version 2 data migration, refactor each SBC document so one shared
simulation-and-formatting helper creates both the throwaway dataset passed to
`flocker_stancode()` and every dataset produced by the SBC generator. The
single-season, multiseason, and augmented documents currently duplicate these
paths. In particular, augmented detected-species filtering and the associated
`n_aug` calculation must live in the shared helper so compilation and SBC
datasets cannot follow different observation conventions. Do this when the
packing rewrite already requires recaching the SBC vignettes, rather than as a
standalone vignette rebuild.

Measure fixture-construction time, per-file test time, total CRAN-mode test
time, full integration time, and source-tarball size before and after the
rewrite. The CRAN test phase should be dominated by its one intentional Stan
compilation rather than growing linearly with the number of model families.

## Near-term integration and validation sequence

The fixed-width schema and shared packing implementation are now integrated on
`flocker2_0`. First bring the existing families, packaged examples, documentation,
and test infrastructure into a clean state on that branch. Keep the packaged
example fit compact: retain four posterior draws and do not ship its compiled
platform-specific Stan library. The fit demonstrates the API, not inference.

After this cleanup, use a separate long-lived development branch targeting
`flocker2_0` for further priorities. Integrate reviewable changes there before
merging that branch into `flocker2_0`, and merge `flocker2_0` into `main` only
when ready for the 2.0 release. The recent 1.1 CRAN release leaves room for
additional development before 2.0; the initial schema migration does not by
itself close the release scope.

Run the long SBC exercises separately when resources permit. Record the exact
`flocker2_0` commit and toolchain used for each run. Subsequent likelihood or
packing changes require corresponding validation; results from an earlier
baseline do not automatically validate those changes. Do not regenerate SBC
results as a side effect of example or documentation maintenance.

## Recommended implementation sequence

### N-mixture development

The next functionality priority is closed, single-season, one-level N-mixture
models with Poisson abundance and visit-varying binomial detection. The planned
public fitting entry point is `nmix()`, using occupancy-style data inputs with
nonnegative integer counts. Expected abundance, conditional latent abundance,
and predicted observed counts must remain distinct in post-processing.

Use the exact finite falling-factorial expansion described in the supplied
Haines (2016) walkthrough, rather than truncating the abundance distribution.
For each unit, the polynomial degree is `sum(counts) - max(counts)`. Compute
its positive coefficients in R on the log scale, once per dataset, using
`c'_i = c_(i-1) + (i + j) c_i`. This takes quadratic time in the degree;
likelihood evaluation takes linear time in the number of coefficients and
visits. Large observed counts therefore remain a performance consideration
despite avoiding abundance truncation.

Supply flat log-coefficient and exponent vectors, unit/coefficients offsets, maxima, and
log-factorial sums through `stanvar(..., block = "data")`. Pass these objects
to the likelihood through `custom_family(vars = ...)`. Arbitrary `data2`
entries alone do not supply this connection. Coefficients do not become
predictor rows or dataframe columns, and their lengths are Stan data, not
constants embedded in generated source. Abundance predictors are log means;
detection predictors are logits. Retain the visit-level covariate conventions.

The first increment provides internal coefficient helpers, the dedicated Stan
source, and independent likelihood/gradient and brms integration checks.
`make_nmix_data()` now prepares single-season count inputs through the shared
`make_flocker_data_()` dispatcher. Thin public wrappers fix the model selector;
model-specific response validation and routing remain internal. A shared
`make_flocker_data_static_()` executes visit-level packing for both models,
while occupancy alone may choose the rep-constant representation. N-mixture
objects have `metadata$type = "nmix"` and a separate `auxiliary` list; they
cannot be passed to `flock()`. The existing single-season restrictions on
trailing missing visits and empty units also apply to count inputs.
`nmix(f_abund, f_det, data, ...)` fits the Poisson-binomial model with
one-sided formulas; `nmix_stancode()`, `nmix_standata()`, and
`get_nmix_prior()` expose the same specification before sampling. Combined
brmsformula objects are deferred. Abundance predictors use unit covariates.
Preserve formula environments, reject time-series terms and threading, and
check that brms has not removed packed visits before fitting. Returned objects
remain brmsfit objects, with an additional nmix_fit class and unchanged
formatter metadata; occupancy post-processing does not accept them.

For now, use brms's ordinary binomial-scale student_t(3, 0, 2.5) defaults for
detection intercepts and group/spline standard deviations, independently of
counts. Other priors remain brms defaults, including a flat abundance
intercept prior. User priors override these defaults. This is provisional:
review priors across **all** model families before settling the final API,
including intercepts, slopes, hierarchical scales, and effects of the internal
identity links. Count-derived default priors must not silently become
detection-logit priors.

`fitted_nmix()` returns expected abundance by unit and detection probabilities
by visit, with posterior draws in the final dimension. It also supports
log/logit output, summaries, and formatted new data. Missing visits remain NA.
`get_N()` returns conditional mean abundance per posterior draw, or integer
latent abundance draws with `sample = TRUE`. With history conditioning,
write M = max(counts), q = prod(1-p), and x = lambda*q. The exact expansion gives
N = M + I + Poisson(x), with mixture weights proportional to c_i*x^i.
Reuse the precomputed coefficients from the fit's Stan data or formatted new
data. With `history_condition = FALSE`, return lambda or Poisson(lambda) draws;
parameters still come from the fitted posterior. Keep units and posterior
draws as the two matrix dimensions.
`predict_nmix()` draws one abundance per unit and posterior draw, then independent
binomial visit counts conditional on that shared abundance. It defaults to
unconditioned abundance; history conditioning uses the same exact reconstruction
as `get_N()`. Prepare predictors once so new group effects remain consistent
between abundance reconstruction and count generation. Return unit-by-visit-by-draw
arrays, preserving names and missing visits. `log_lik_nmix()` returns exact
marginal likelihoods as a draw-by-unit matrix. `loo_nmix()` leaves out complete
unit histories, retaining chain membership when thinning and computing relative
ESS on likelihoods scaled within each unit. `loo_compare_nmix()` requires the
same ordered counts and missing visits across models. NB2-binomial abundance is
also supported by an exact Haines falling-factorial marginalization. Its inverse
shape `alpha = 1 / phi` has a half-t(3, 0, 1) prior on the baseline value, with
the Poisson model at the boundary `alpha = 0`. Slopes and group-level scales
retain brms defaults. ZIP abundance remains a future increment. Retain ff_Q in
N-mixture data to support it.

The beta-binomial detection model uses the standard overdispersion
`rho = 1 / (1 + kappa)` and an `f_rho` formula on the logit scale. Its default
baseline prior, used when `f_rho` is omitted, is triangular on `(0, 1)`, with
density `2 * (1 - rho)` and mode at the binomial boundary `rho = 0`. An explicit
`f_rho` formula uses brms regression prior defaults.

The `negbin2_betabinomial` family combines these two distributional formulas.
Its adaptive sum uses the NB2 abundance ratio and the same beta-binomial
detection recurrence. The tail bound uses the larger of the NB2 ratio's limit
and its value at the current abundance, together with the count factors that
decrease with abundance. The default term cap is 1000 times the largest count,
with a minimum of 1000. Users can set `max_terms` explicitly.

### N-mixture function boundaries

`simulate_nmix_data()` generates single-season Poisson-binomial, Poisson
beta-binomial, and NB2-binomial counts with unit and visit covariates, fixed
user-supplied coefficients, and optional ragged visits. It returns latent
abundance and probabilities alongside formatter inputs; it does not yet
simulate group effects. `sbc_nmix.Rmd.orig` draws coefficients from explicit
matching priors and checks them with SBC. Run
`cache_vignettes("sbc_nmix", render_html = TRUE)` to generate the cached article
and plots; the full calibration run is separate from ordinary package tests.

Use `nmix_<mixing>_<detection>` for a model-specific family, with
`_unit_lpmf`, `_lpmf`, and `_stanvars` suffixes for its unit likelihood,
packed likelihood, and Stan integration. Implemented families are
`nmix_poisson_binomial` and `nmix_negbin2_binomial`, stored in their matching
Stan files; the adaptive beta-binomial likelihood is in
`nmix_poisson_betabinomial.stan`.

The currently shared helpers are:

- `nmix_binomial_log_coefficients`: the count-only falling-factorial
  coefficients are the same for Poisson, NB, and ZIP abundance with binomial
  detection. The mixing distribution determines how those coefficients enter
  the likelihood, not their construction.
- `nmix_binomial_auxiliary_data`: the coefficient storage, powers, unit
  and coefficient offsets, maxima, and factorial sums can serve all three
  binomial-detection models. NB and ZIP will additionally need their own
  distributional parameters. Although offsets and maxima have broader uses,
  the complete helper includes a binomial-specific polynomial expansion.

`nmix_poisson_binomial_unit_lpmf` remains a Poisson-binomial function even
though a future ZIP-binomial likelihood can call it for its Poisson component.
The packed likelihood and family constructor require distinct NB/ZIP versions.
`nmix_poisson_binomial_stanvars` is specific because it installs that
model's Stan source; its data-declaration block is a candidate for a shared
binomial helper when a second family is implemented. Do not introduce a
model-independent loader abstraction until that interface is needed.

All current complete N-mixture likelihood/coefficient helpers assume binomial
detection. Beta-binomial detection cannot use the same count-only polynomial
coefficients. Benchmark truncation functions and their successive-term ratio
helper also explicitly use Poisson-binomial names. General benchmark utilities
such as the timer do not depend on either distribution.

### Schema migration sequence

1. Freeze representative 1.1 behavior with characterization tests, especially
   packing round trips, exact likelihoods, output names and dimensions, and
   dynamic missing-unit behavior.
2. Prototype the fixed-width schema separately for ordinary single-season,
   multiseason, and two-level data. Resolve zero-visit and ghost-row behavior
   before broad code changes.
3. Introduce schema-version checks and the standardized `$data`/`$metadata`
   object contract, then make `get_flocker_metadata()` the only internal
   metadata access path.
4. Move shared packing into internal helpers and make specialized occupancy
   formatters internal. Keep `make_flocker_data()` as the stable public
   occupancy boundary.
5. Convert custom family definitions to the internal registry and stable,
   dimension-independent Stan likelihood functions.
6. Rework post-processing around intrinsic-level outputs, final draw
   dimensions, `data_role`, and `output_scope`. Remove old compatibility and
   replicated-output branches rather than carrying them forward.
7. Run the full verification matrix and deliberately test rejection of 1.x
   formatted objects and fits.
8. Once the 2.0 foundation is stable, introduce `make_nmix_data()` and
   `nmix()` using the same schema, metadata, naming, and testing
   contracts.

Do not treat this sequence as a requirement to implement all steps in one pull
request. The schema prototypes and invariants should be reviewed before the
large mechanical migration begins.

## Additional technical debt and future work

The following work is useful but is not a prerequisite for settling the 2.0
schema unless it directly intersects changed code:

- Audit log-likelihood calculations across every family and work on the log
  scale wherever appropriate.
- Audit all package documentation for accuracy and consistency after the 2.0
  public APIs settle.
- Improve numerical stability in dynamic forward-backward post-processing and
  add a dedicated stress test with intentionally extreme predictors.
- Extend the shared two-level post-processing preparation used by `get_Z()` and
  `log_lik_flocker()` to one-level and multiseason models. The multiseason
  migration fixes the historical undefined `lps1` reference in autologistic
  `get_Z(history_condition = FALSE)`.
- Add known-state constraints in a later coherent PR.
- Extend `simulate_flocker_data()` to generic `twolevel_single` models. The
  1.1 implementation simulates ordinary single-season, multiseason, and
  augmented models only; the two-level SBC vignette therefore retains its
  bespoke simulator until the next planned vignette rebuild.
- Explore two-level multiseason, waiting-time, false-positive, and CJS models
  only after their public boundaries and likelihood factorizations are clear.

### Future detection autocorrelation

Consider allowing brms autoregressive terms in the detection formula, such as
`ar(time = visit_time, gr = unit, cov = TRUE)`, after the 2.0 foundation is in
place. Contiguous visit blocks provide a possible route for brms to supply
latent correlated effects within units. Conditional on these effects, the
existing occupancy likelihood could consume the resulting detection predictors
without changing its marginalization over occupancy states.

Grouping by unit alone is not sufficient: brms sorts rows by group and time,
which can move whole unit blocks and invalidate positional auxiliary columns.
Support would require groups to correspond exactly to occupancy units, packing
to agree with brms's final group/time ordering, and verification that outcomes,
covariates, auxiliaries, and reconstruction mappings remain aligned. Define
time ordering and the treatment of unequal visit intervals explicitly.

Before enabling this, verify the generated latent-effect model, likelihood,
and prediction behavior for existing and new visits, and assess identifiability
with realistic detection histories. This is a future direction, not a 2.0
requirement. Continue to reject brms time-series correlation terms across all
formulas and model types until support is deliberately implemented. AR-style
occupancy effects are outside this proposal; the existing autologistic
multiseason model remains the intended mechanism for occupancy dependence
across ordered units.

## Non-goals

- Backward-compatible processing of pre-2.0 flocker data or fits.
- A universal fitting function covering occupancy, abundance, capture-recapture,
  and every future wildlife model.
- Public model-specification or formula-list objects.
- Arbitrary user-supplied prediction masks.
- Threaded likelihoods in the initial 2.0 implementation.
- A public known-state API in the initial packing rewrite.
