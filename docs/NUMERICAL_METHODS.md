# Numerical methods and uncertainty

## CBS bootstrap

`bootstrap_deconvolution()` now reports completed/total replicates, percentage,
elapsed time, ETA and failures when `progress = TRUE`. A callback function may
be supplied for Shiny or batch logging. For `method = "epidish_cbs"`, the CBS
`nu` selected by the point fit is reused by default in bootstrap replicates.
This avoids repeated grid selection and is recorded in `reused_cbs_nu`.

```r
boot <- bootstrap_deconvolution(
  input, reference,
  method = "epidish_cbs",
  n_boot = 500,
  progress = TRUE,
  reuse_cbs_nu = TRUE
)
```

Use `reuse_cbs_nu = FALSE` only when uncertainty from reselecting `nu` in every
replicate is part of the estimand and the additional runtime is acceptable.

## pGNNLS convergence

Convergence is now assessed using the projected-gradient stationarity residual,
which is appropriate for non-negative/simplex-constrained optimization. The
previous accelerated-iterate difference could remain above tolerance in
collinear references even when the returned solution was stationary. Each
sample records `converged`, `iterations`, and `projected_gradient`.

## OLS and ridge coefficients

OLS and ridge are unconstrained sensitivity baselines and can legitimately
return negative coefficients. The default retains those values and diagnostics
flag them. They are excluded from automatic result selection when the output is
not a valid composition. For biological cell proportions, use pGNNLS/BVLS or
another constrained method. An explicitly labelled post-fit projection is
available when needed for visualization or sensitivity analysis:

```r
fit_raw <- deconvolve(input, reference, method = "ridge")
fit_plot <- deconvolve(
  input, reference,
  method = "ridge",
  coefficient_policy = "simplex"
)

fit_plot$raw_estimates  # unchanged ridge coefficients
fit_plot$estimates      # explicitly projected composition
```

The projected values must not be described as the original OLS/ridge estimator.

## EpiDISH CP and Houseman compatibility name

When `sum_to_one = TRUE`, the EpiDISH adapter now requests the backend equality
constraint and applies a numerical simplex closure. Backend-raw estimates remain
in `raw_estimates`, and the actual constraint is recorded in
`backend_constraint`. `houseman_cp` is explicitly labelled and warned as a
compatibility alias of `epidish_cp`; it is not an independent algorithm.

## OOR empirical P values

An OOR score is computable from a fitted sample, but an empirical P value
requires compatible in-reference calibration scores generated with the same
platform, preprocessing, reference and scoring pipeline. Without them,
`empirical_upper_p = NA` is statistically correct. The result now reports
`calibration_status = "not_calibrated"` and `calibration_n = 0` rather than an
unexplained NA.

```r
oor_uncalibrated <- diagnose_oor(input, fit, reference)
oor_calibrated <- diagnose_oor(
  input, fit, reference,
  calibration = validation_oor_scores
)
```

The empirical upper-tail P value uses the finite-sample correction
`(1 + number of calibration scores >= observed score) / (n + 1)`. Calibration
scores should come from independent known in-reference samples; reusing the
analysis cohort would produce an optimistic and circular P value.


## Residual comparators

`cetygo_rmse` is reconstruction RMSE on each sample's observed signature probes.
`one_minus_partial_r2` compares the residual sums of squares of the full model
`predicted ~ reference_mean + observed` and the reduced model
`predicted ~ reference_mean`, both with intercepts. Undefined reduced variance
returns NA. This follows the regression definition used by deconvR:
https://github.com/BIMSBbioinfo/deconvR/blob/master/R/findPartialRsquared.R
Versions through 0.5.1 used ordinary unexplained variance under this field name;
published comparisons using it require recalculation.

Reference-correlation KNN uses cell-reference correlation, without genomic
coordinates. It is a distinct baseline and does not implement OSMI.

## Ensemble outputs

Top-compatible ensembles use near-tie configurations when at least two exist;
otherwise they use the leading reference only. Parent-cell aggregation requires
all defined children. Constituents must share finite target estimates for a
sample to receive an ensemble estimate. Other samples remain NA. Constituents'
diagnostics are retained separately. A single-reference residual or OOR score
is undefined for a general cross-reference or partial-taxonomy ensemble.
