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
