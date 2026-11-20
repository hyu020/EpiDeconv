# EpiDeconvHub 0.5.1

* Provide the platform-stratified development configuration model through
  `load_frozen_recommender("configuration")`, with its reproducible summary table.
* Resolve unnamed reference lists consistently in recommendation and selection;
  reject ambiguous duplicate reference keys.
* Preserve requested cell aliases in full and partial ensembles, with validation
  of duplicate or ambiguous target labels.
* Update installation, citation, bilingual guides and executable examples for
  observed-subspace fitting, configuration selection and calibration.
* Clarify the distinction between fixed-fit invariance and cohort-based
  configuration selection or ensemble weighting.

# EpiDeconvHub 0.5.0

* Match configuration priors to array generation using development cohorts only.
* Add outcome-blind admissible ensembles preserving absolute subset mass.
* Add sample-independent reference-KNN imputation and observed-subspace residual comparators.
* Add EWAS discovery stability evaluation with explicit analysis universes.

# EpiDeconvHub 0.4.0

- Exact observed-probe bitmask dispatch for ten common-input solvers, with compiled missing-data pGNNLS.
- Native reference-only PCA projection and 18 independent supported backends.
- Per-sample information retention and cell-specific inverse-information diagnostics.
- Joint reference/solver recommendation with calibrated OOR abstention.
- Rank-correct split-conformal calibration, including participant-cluster maxima and small-calibration infinite bounds.
- Preserved existing specialised interfaces and regression contracts.
- Made MethylResolver reference/model lookup explicit and subset its actual signature before upstream conversion.
- Reused each sample's own CBS tuning value in bootstrap rather than applying the first sample's value to a cohort.
- Passed beta values with the correct MethylResolver beta-prime flag and separated absolute from relative fractions.
- Adapted locally cached Houseman reference objects to the upstream named-object interface without assigning global objects.

# EpiDeconvHub 0.3.1

- Apply validated LoD/LoQ limits to parent quantitative output as well as fine
  nodes. Retain raw parent contributions and flag withheld values below LoQ.
- Exclude non-converged and non-finite sample draws from bootstrap intervals.
  Report sample-level successful counts and failure reasons while preserving
  valid samples from partially successful replicates.
- Remove the duplicated HMD introduction from the README.

# EpiDeconvHub 0.3.0

- Add hierarchical mass-preserving deconvolution through `method = "hmd"`
  and `deconvolve_hmd()`, with normalized-child or centroid parent estimates,
  supplied parent masses, weighted fixed-parent QP and constrained fallback.
- Add hierarchical references and training-null report-threshold calibration.
- Stabilize mass-simplex projections for very small positive parent masses.
- Keep raw contributions, gated reports, physical quantitative values and
  unresolved-parent mass separate, with per-node states and numerical diagnostics.
- Support HMD in multi-method analysis, bootstrap, recommendations and HTML reports.
- Provide synthetic examples, a complete installed HMD tutorial and expanded
  bilingual guides, including published twelve-subtype blood reference workflows.
- Preserve existing method interfaces and numerical fixes from 0.2.1.

# EpiDeconvHub 0.2.1

- Add percentage, elapsed-time, ETA, failure-count and callback progress for
  probe bootstrap runs.
- Speed up CBS bootstrap by reusing the tuning value selected by the point fit;
  full per-replicate retuning remains available with `reuse_cbs_nu = FALSE`.
- Replace accelerated-iterate difference checks with projected-gradient
  stationarity checks for reliable pGNNLS convergence reporting.
- Make EpiDISH composition constraints follow `sum_to_one`, retain backend-raw
  coefficients, and explicitly label `houseman_cp` as an `epidish_cp` alias.
- Preserve raw OLS/ridge coefficients and add explicit coefficient policies;
  invalid negative compositions are excluded from automatic result selection.
- Distinguish uncalibrated OOR scores from calibrated empirical P values with
  status and calibration-sample-count fields.

# EpiDeconvHub 0.2.0

- Separate registered identifiers, supported methods, aliases, independent
  backends and methods runnable in the current environment.
- Add `method_support_summary()` for auditable non-duplicated support counts.
- Add stable minimal test data under `inst/extdata`.
- Add tested optional adapters for bounded-variable least squares, lasso and
  elastic-net regression with deterministic CpG-fold assignment.
- Clarify that current OOR and marker-bootstrap outputs are diagnostics and are
  not yet externally calibrated confidence statements.
- Clarify development benchmark contexts and uncertainty interpretation.
