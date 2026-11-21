# EpiDeconvHub 0.6.0

* Add `freeze_deconv_policy()` and `deconvolve_frozen()` (`MethFrozenPolicy`) to
  lock single or ensemble configurations, OOR calibration nulls, and per-sample
  quality gates for strict end-to-end sample invariance across growing cohorts.
* Add `"sample_diagnostic"` per-sample weighting to
  `ensemble_admissible_configurations()`, preserving usable samples while
  retaining `NA` estimates and eligibility flags for failed arrays across
  configuration selection and ensembling.
* Add `calibrate_point_intervals_conformal()` for zero-bootstrap
  absolute-residual and CII-scaled participant-clustered split-conformal
  intervals, and `adjust_purity_for_ploidy()` for exact zero-parameter
  biophysical DNA-mass stoichiometry.
* Expose `group_masks` in the compiled C++17 observed-subspace pGNNLS solver and
  return both reference-mean-conditioned `one_minus_partial_r2` (`deconvR`
  parity) and ordinary `one_minus_r2` in `diagnose_oor_comparators()`.
* Restrict top-compatible ensembles to the declared reference scope, require
  complete child taxonomies when aggregating onto broader lineages, keep
  constituent diagnostics separate from ensemble objects, and align named EWAS
  covariates by unique sample identifiers.
* Support custom user development cohorts in
  `calibrate_configuration_recommender()` while guarding against held-out
  validation leakage, and make the plain-text-reproducible development model the
  default of `load_frozen_recommender()`.
* Maintain fixed-parent hierarchical deconvolution (`hmd`) through compatibility
  adapters to the optional companion package `EpiDeconvHMD`.

# EpiDeconvHub 0.5.1

* Provide the platform-stratified development configuration model rebuilt from
  the five development cohorts, with consistent handling of unnamed reference
  lists and requested cell-type aliases.
* Clarify the distinction between fixed-fit single-sample invariance and
  cohort-summary configuration selection or ensemble weighting.

# EpiDeconvHub 0.5.0

* Match configuration priors to array generation (`450K`, `EPICv1`, `EPICv2`)
  using development cohorts only.
* Add outcome-blind admissible ensembles preserving absolute subset mass,
  single-sample reference-correlation KNN imputation, observed-subspace residual
  comparators, and EWAS discovery-stability evaluation.

# EpiDeconvHub 0.4.0

* Add exact observed-probe bitmask dispatch for ten common-input solvers,
  compiled missing-data pGNNLS, and native reference-only PCA projection
  (`pca_pgnnls`).
* Add per-sample Fisher Information Retention (`FIR`) and Cell-Specific
  Identifiability Inflation (`CII`) diagnostics, joint configuration selection
  with calibrated OOR abstention, and participant-clustered split-conformal
  interval calibration.

# EpiDeconvHub 0.3.x

* Introduce hierarchical companion interfaces (now distributed separately in
  `EpiDeconvHMD`) and sample-level bootstrap validity accounting.

# EpiDeconvHub 0.2.1

* Use projected-gradient stationarity checks for pGNNLS convergence, reuse
  point-fit CBS tuning values in bootstrap replicates by default, enforce
  explicit composition closure in EpiDISH CP, and distinguish uncalibrated OOR
  scores from calibrated empirical P values.

# EpiDeconvHub 0.2.0

* Add `method_support_summary()`, minimal synthetic test fixtures under
  `inst/extdata`, and optional bounded/penalized least-squares adapters (`bvls`,
  `lasso`, `elastic_net`) with deterministic cross-validation fold assignment.
