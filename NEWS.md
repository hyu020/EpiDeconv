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
