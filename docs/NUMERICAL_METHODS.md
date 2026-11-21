# Numerical methods, invariance, and uncertainty

## Compiled observed-subspace pGNNLS and convergence

`deconvolve(..., method = "pgnnls", na_action = "sample_subspace")` partitions
samples into exact observation-mask equivalence classes (`group_masks = TRUE` by
default) and solves each finite probe subspace in compiled C++17 via accelerated
projected-gradient descent (FISTA). Setting `group_masks = FALSE` disables mask
coalescing while preserving identical per-sample solutions to machine precision,
separating C++17 linear-algebra vectorization from bitmask Gram-matrix reuse.

Convergence is assessed per sample via the projected-gradient stationarity
residual on the simplex or non-negative orthant rather than raw iterate
differences, recording `converged`, `iterations`, and `projected_gradient`.

## Deterministic `glmnet` cross-validation and frozen deployment

Inside `lasso` and `elastic_net`, `cv.glmnet` assigns cross-validation folds
deterministically by modular index on sorted aligned probe identifiers rather
than R's global RNG state, guaranteeing seed- and row-order-invariant estimates.

While cohort-level `select_best_configuration()` and `"diagnostic_weighted"`
ensembles aggregate diagnostics across the evaluated batch, locking a policy via
`freeze_deconv_policy()` and scoring new arrays via `deconvolve_frozen()`
guarantees strict end-to-end single-sample invariance (`0.0000` drift across
growing cohorts, permuted columns, or unrelated failed arrays), including under
per-sample `"sample_diagnostic"` ensemble weighting.

## OLS, ridge, and EpiDISH constraints

`ols` and `ridge` are unconstrained sensitivity baselines and retain signed
coefficients by default (`coefficient_policy = "auto"`), excluding negative
compositions from automatic selection. Explicit post-fit simplex closure
(`coefficient_policy = "simplex"`) retains unmodified coefficients in
`raw_estimates`.

For `epidish_cp`, `sum_to_one = TRUE` requests the backend equality constraint
plus numerical simplex closure while recording `backend_constraint`.
`houseman_cp` is labelled and warned as a compatibility alias of `epidish_cp`.

## OOR empirical P values and residual comparators

`diagnose_oor()` computes the dimensionless reference-mean-normalized residual
`oor_score`. Without compatible in-reference calibration scores,
`empirical_upper_p = NA` is returned alongside `calibration_status = "not_calibrated"`.
When independent compatible calibration scores are supplied, finite-sample
empirical upper-tail P values use `(1 + sum(calibration >= score)) / (n + 1)`.

`diagnose_oor_comparators()` evaluates four residual scores on identical
per-sample observed probe sets:
- `oor_score`: reference-mean-normalized RMSE;
- `cetygo_rmse`: reconstruction RMSE across observed signature probes;
- `one_minus_partial_r2`: residual sum-of-squares ratio of the linear regression
  `predicted ~ 1 + reference_mean + observed` relative to `predicted ~ 1 + reference_mean`
  (matching `deconvR::findPartialRsquared`);
- `one_minus_r2`: unconditioned unexplained variance `SSE / TSS`.

`impute_single_sample_reference_knn()` uses cell-reference correlation within a
single sample and does not invoke genome-wide co-methylation models such as OSMI.

## Conformal prediction intervals and tumour ploidy stoichiometry

`calibrate_point_intervals_conformal()` builds zero-bootstrap participant-clustered
split-conformal intervals directly from calibration point estimates and ground
truth (`scale_cal = NULL` for unscaled absolute residuals, or
`scale_cal = sqrt(cii_matrix)` for CII-scaled intervals). `calibrate_intervals_conformal()`
applies analogous finite-sample clustered scaling to `bootstrap_deconvolution()`
draws (where `reuse_cbs_nu = TRUE` reuses each sample's point-fit CBS `nu` by
default). Whenever `ceiling((n_units + 1) * conf) > n_units` (fewer than 19
independent units at 95% nominal coverage), quantiles evaluate to `Inf` and
compositional intervals abstain conservatively to `[0, 1]`.

`adjust_purity_for_ploidy()` implements the exact zero-parameter biophysical
stoichiometry equation mapping diploid-referenced cellular tumour purity (`p`)
and chromosomal tumour ploidy (`psi_t`, vs `normal_ploidy = 2`) to expected DNA
methylation mass fraction `(p * psi_t) / (p * psi_t + (1 - p) * normal_ploidy)`
and its exact inverse.

## Admissible ensembles

`top_compatible` ensembles combine near-tie configurations when at least two
exist and otherwise restrict to the leading reference. Parent-lineage aggregation
requires all defined children. Usable samples with finite mapped estimates across
constituent configurations receive ensemble estimates while failed arrays retain
`NA` and explicit `sample_eligible` flags. Constituent diagnostics are stored
separately in `constituent_diagnostics`.
