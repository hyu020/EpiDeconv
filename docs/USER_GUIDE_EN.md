# EpiDeconvHub Step-by-Step User Guide (English)

This guide is for first-time EpiDeconvHub users. Its goal is not merely to make the functions finish, but to produce an auditable cell-composition analysis that is not silently invalidated by solver behavior. The worked example uses an Illumina 450K cord-blood beta matrix. Adult blood, tumour, and other tissues require a matching reference and tissue setting.

## Step 0: Confirm that your input is in scope

EpiDeconvHub accepts:

- a beta matrix with CpG probes in rows and samples in columns; or
- paired IDAT files, with optional dependencies such as `minfi`.

It is not a bisulfite-sequencing, RNA-expression, or clinical-diagnostic tool. The reference must match the tissue, array platform, and intended cell types.

## Step 1: Install the package and optional dependencies

To install the 0.2 development branch:

```r
install.packages("remotes")
remotes::install_github(
  "hyu020/EpiDeconvHub",
  ref = "main",
  dependencies = TRUE,
  build_vignettes = FALSE
)
```

To install the local 0.2.1 source tarball:

```r
install.packages("EpiDeconvHub_0.2.1.tar.gz",
                 repos = NULL, type = "source")
```

Source installation on Windows requires the Rtools release that matches R. EpiDISH methods and data require a separate `EpiDISH` installation. BVLS, lasso, elastic net, and other adapters also require their suggested packages.

Record the installed version and inspect what is genuinely runnable in the current environment:

```r
library(EpiDeconvHub)

packageVersion("EpiDeconvHub")
method_support_summary()

method_table <- list_methods(refresh_availability = TRUE)
method_table[method_table$runnable %in% TRUE,
             c("method", "family", "dependency")]
```

Do not treat the number of registered identifiers as the number of independent runnable algorithms. Some identifiers are aliases, and some methods need optional dependencies or specialised inputs.

## Step 2: Load `.rda` data safely

Load an unfamiliar `.rda` into an isolated environment instead of the global environment:

```r
data_file <- "GSE62924.rda"
e <- new.env(parent = emptyenv())
loaded <- load(data_file, envir = e)

stopifnot(all(c("data.beta", "data.pheno") %in% loaded))
beta <- e$data.beta
pheno <- e$data.pheno
```

For a smoke test only, subset the matrix and phenotype together before any downstream checks:

```r
beta <- beta[, seq_len(min(5L, ncol(beta))), drop = FALSE]
stopifnot(all(colnames(beta) %in% rownames(pheno)))
pheno <- pheno[colnames(beta), , drop = FALSE]
```

A final analysis should use a pre-specified cohort rather than samples selected after looking at results.

## Step 3: Audit matrix orientation, samples, and values

```r
stopifnot(is.matrix(beta), is.numeric(beta))
stopifnot(!is.null(rownames(beta)), !is.null(colnames(beta)))
stopifnot(!anyDuplicated(rownames(beta)))
stopifnot(all(colnames(beta) %in% rownames(pheno)))

pheno <- pheno[colnames(beta), , drop = FALSE]
stopifnot(identical(colnames(beta), rownames(pheno)))

range(beta, na.rm = TRUE)
sum(!is.finite(beta))
colMeans(!is.finite(beta))
```

Beta values should usually be between 0 and 1. Do not pass M values, detection P values, or another transformed matrix as beta values. Remove all-missing samples or return to upstream preprocessing.

## Step 4: Create the standard input and confirm the platform

Specify the known platform explicitly when possible:

```r
input <- read_methylation(beta, platform = "450K", metadata = pheno)
detect_platform(beta)
```

The main supported platforms are `450K`, `EPICv1`, and `EPICv2`. Investigate probe identifiers and annotation versions if detection disagrees with the experimental record.

## Step 5: Choose a tissue-matched reference

For cord blood, the EpiDISH `centUniLIFE.m` data can be used as follows:

```r
stopifnot(requireNamespace("EpiDISH", quietly = TRUE))

ref_env <- new.env(parent = emptyenv())
utils::data("centUniLIFE.m", package = "EpiDISH", envir = ref_env)
reference_matrix <- as.matrix(ref_env$centUniLIFE.m)

reference <- create_reference(
  reference_matrix,
  id = "EpiDISH::centUniLIFE.m",
  tissue = "blood of any age",
  platform = c("450K", "EPICv1"),
  metadata = list(source_package = "EpiDISH")
)
```

Do not reuse this reference mechanically for adult peripheral blood, tumours, or unrelated tissues. Reference columns should be labelled cell types and rows should be CpG probe identifiers.

## Step 6: Check input/reference compatibility

```r
compat <- check_compatibility(
  input, reference,
  min_probes = 50L,
  min_retention = 0.5
)

compat$compatible
compat$reasons
compat$n_common
compat$retention
stopifnot(isTRUE(compat$compatible))
```

Do not lower thresholds simply to force the analysis to continue. Too few common probes or poor retention usually indicates a platform, probe-naming, or reference-selection problem.

## Step 7: Apply one missing-value policy across methods

Backends may handle missing values differently. For a fair multi-method comparison, create a common complete-case probe set within the matched reference probes:

```r
common <- compat$common_probes
beta_common <- input$beta[common, , drop = FALSE]
complete_probes <- common[rowSums(!is.finite(beta_common)) == 0L]

reference_cc <- create_reference(
  reference$matrix[complete_probes, , drop = FALSE],
  id = paste0(reference$id, "::complete_case"),
  tissue = reference$tissue,
  platform = reference$platform,
  metadata = reference$metadata
)

input_cc <- read_methylation(
  input$beta[complete_probes, , drop = FALSE],
  platform = input$platform,
  metadata = pheno
)
```

Record probe counts before and after filtering. In the five-sample GSE62924 test, 1,900 of 1,906 matched reference probes remained.

## Step 8: Ask the recommender for candidate methods

```r
recommendations <- recommend_deconvolution(
  input_cc,
  tissue = "cord blood",
  tumour = FALSE,
  high_resolution = TRUE,
  reference = reference_cc,
  benchmark_model = load_frozen_recommender()
)

recommendations[, c("method", "rank", "reason", "warning", "runnable")]
```

The recommendation is an evidence- and compatibility-aware candidate order, not an accuracy guarantee. The tissue string must honestly represent the specimens.

## Step 9: Run a smoke test, then the candidate methods

Start with a few samples to confirm dependencies, reference compatibility, and output structure. Then run complementary methods:

```r
methods <- c(
  "pgnnls", "bvls", "lasso", "elastic_net",
  "epidish_rpc", "epidish_cp", "epidish_cbs",
  "ols", "ridge"
)

available <- list_methods(refresh_availability = TRUE)
methods <- intersect(methods, available$method[available$runnable %in% TRUE])

fits <- deconvolve_many(
  input_cc,
  reference_cc,
  methods = methods,
  continue_on_error = TRUE,
  min_probes = 50L,
  min_retention = 0.5
)
```

Save the complete objects for audit and reproduction:

```r
saveRDS(fits, "all_deconvolution_results.rds")
```

`houseman_cp` is a compatibility alias of `epidish_cp`; do not compare or count them as two independent algorithms. OLS and ridge are unconstrained sensitivity baselines and may return negative coefficients. Prefer pGNNLS, BVLS, or another non-negative constrained method for biological cell fractions.

## Step 10: Apply hard quality gates after automatic selection

```r
selection <- select_best_result(
  fits,
  recommendations = recommendations,
  tie_band = 0.05,
  min_probe_retention = 0.5
)

selection
selected_method <- selection$method[selection$selected][1L]
stopifnot(length(selected_method) == 1L, !is.na(selected_method))
fit <- fits[[selected_method]]
```

Inspect the selected fit explicitly:

```r
stopifnot(inherits(fit, "MethDeconvResult"))

converged <- vapply(fit$convergence,
                    function(x) isTRUE(x$converged), logical(1))
fraction_sums <- colSums(fit$estimates, na.rm = TRUE)

data.frame(
  sample_id = colnames(fit$estimates),
  converged = converged,
  fraction_sum = fraction_sums,
  residual_rmse = fit$residual_rmse
)

min(fit$estimates, na.rm = TRUE)
max(abs(fraction_sums - 1), na.rm = TRUE)
fit$diagnostics$warnings
```

Treat these as warnings rather than silently accepting the matrix:

- `converged = FALSE`, even when numeric estimates were returned;
- materially negative fractions;
- composition sums materially different from one;
- poor reference-probe retention;
- extreme residuals or severe OOR behavior; and
- a tissue/reference mismatch.

From version 0.2.1, pGNNLS uses a projected-gradient stationarity test, and EpiDISH uses an equality constraint plus numerical closure when `sum_to_one = TRUE`. OLS/ridge outputs that still contain negative coefficients are marked as invalid compositions by the automatic selector and cannot become the recommended primary result. These automatic safeguards do not replace the manual audit above.

If an OLS/ridge simplex projection is needed for plotting or sensitivity analysis, request it explicitly and retain the raw coefficients:

```r
ridge_projected <- deconvolve(
  input_cc, reference_cc,
  method = "ridge",
  coefficient_policy = "simplex"
)

ridge_projected$raw_estimates  # unchanged ridge coefficients
ridge_projected$estimates      # explicitly projected composition
```

Do not describe the projected values as the original ridge estimator.

## Step 11: Run out-of-reference diagnostics

```r
oor <- diagnose_oor(input_cc, fit, reference_cc)
oor
unique(oor$calibration_status)
unique(oor$calibration_n)
```

Without an in-reference calibration distribution generated with the same platform, reference, and processing workflow, `empirical_upper_p` is `NA`, with `calibration_status = "not_calibrated"` and `calibration_n = 0`. In that case, use raw OOR scores descriptively; do not present them as thresholded P values. Once valid independent calibration scores are available, calculate empirical upper-tail P values as follows:

```r
oor_calibrated <- diagnose_oor(
  input_cc, fit, reference_cc,
  calibration = independent_in_reference_oor_scores
)
```

Do not derive the calibration scores circularly from the same analysis cohort.

## Step 12: Assess marker-set sensitivity with bootstrap

Estimate runtime with a small run first:

```r
system.time({
  bootstrap_smoke <- bootstrap_deconvolution(
    input_cc, reference_cc,
    method = selected_method,
    n_boot = 20L,
    seed = 1L,
    progress = TRUE,
    min_probes = 50L
  )
})
```

Then run the planned analysis:

```r
bootstrap <- bootstrap_deconvolution(
  input_cc, reference_cc,
  method = selected_method,
  n_boot = 200L,
  seed = 20260823L,
  progress = TRUE,
  reuse_cbs_nu = TRUE,
  min_probes = 50L
)

bootstrap$n_success
bootstrap$failures
bootstrap$runtime_seconds
bootstrap$reused_cbs_nu
```

Version 0.2.1 reports percentage complete, elapsed time, ETA, and failures. CBS reuses the `nu` selected by the point fit by default, avoiding a full tuning-grid search in every replicate; this usually reduces runtime substantially and is recorded in `bootstrap$reused_cbs_nu`. Set `reuse_cbs_nu = FALSE` only when reselecting `nu` in every replicate is part of the scientific estimand, and expect a much longer run. Time a pilot first and use a recoverable batch environment for larger cohorts.

These intervals measure sensitivity to the selected marker set. The default `calibration_factor = 1` is uncalibrated and must not automatically be interpreted as a frequentist confidence interval with validated coverage.

## Step 13: Export results

`fit$estimates` is a cell-type-by-sample matrix. Transpose it for a conventional sample-by-cell-type table:

```r
fractions <- data.frame(
  sample_id = colnames(fit$estimates),
  t(fit$estimates),
  check.names = FALSE
)

utils::write.table(
  fractions,
  "selected_cell_fractions.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE
)

utils::write.table(
  oor,
  "selected_method_oor.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE
)

saveRDS(fit, "selected_deconvolution_result.rds")
saveRDS(bootstrap, "selected_method_bootstrap.rds")
```

Do not retain only the final fraction table. Also preserve the method, reference ID, common probes, convergence flags, residuals, OOR output, package versions, and session information.

## Step 14: Generate the QC report

```r
write_qc_report(
  fit,
  reference_cc,
  "deconvolution_QC.html",
  input = input_cc,
  recommendations = recommendations
)

writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
```

Open the HTML and confirm that the method, samples, fractions, residuals, OOR diagnostics, and recommendation table are complete. The report is an audit entry point, not a substitute for evaluating reference applicability or external validity.

## Step 15: Start from IDAT files

Each sample must have a matched Red/Grn IDAT pair. Run the stages separately first so detection P values and preprocessing QC remain auditable:

```r
rg <- read_idat("path/to/idat_directory")
prep <- preprocess_idat(
  rg,
  method = "noob",
  detection_cutoff = 0.01,
  filter_failed = TRUE
)

head(prep$qc)
fit_idat <- deconvolve(
  prep$input, reference,
  method = "pgnnls"
)
```

Once validated, use the one-call wrapper if desired:

```r
idat_run <- deconvolve_idat(
  "path/to/idat_directory",
  reference,
  preprocessing = "noob",
  methods = c("pgnnls", "epidish_rpc", "epidish_cp")
)

idat_run$preprocessing$qc
idat_run$results$pgnnls$estimates
```

Retain `detection_p`, `qc`, the preprocessing method, and the original sample sheet. `read_idat()` can stage `.idat.gz` pairs. For the native FlowSorted/IDOL workflow, use `deconvolve_houseman_idat()` and preferably pass a locally cached `referenceset` to avoid an implicit download.

## Step 16: Use tissue-specific and reference-free methods carefully

HiTIMED, HiBED, EpiSCORE, MethylResolver, and methylCC require their own upstream packages, reference resources, and applicable tissues. ReFACTor returns unlabelled latent components, not named cell fractions. Before running an adapter, inspect its input type, dependency, support level, and licence requirements with `method_info()` and `list_methods()`.

```r
method_info("hitimed")
method_info("refactor")

# Illustrative only: use the correct tissue and upstream resources
tumour_fit <- deconvolve_hitimed(beta, tumour_type = "BRCA", layer = 6L)
latent_fit <- estimate_refactor(beta, k = 5L)
```

## Step 17: Respect the interpretation boundary

Without matched CBC, FACS, sorted-cell measurements, known-mixture fractions, or another independent ground truth, you may report successful execution and estimated fractions, but not validated accuracy. Phenotype correlations from very small smoke-test subsets are not suitable for inference.

## Troubleshooting quick reference

| Symptom | What the user should do |
|---|---|
| A method is not runnable | Inspect dependency fields in `list_methods()` and install the relevant optional package |
| Too few common probes | Check platform, probe-ID format, and reference source; do not blindly lower thresholds |
| pGNNLS returns values but is not converged | Inspect `projected_gradient` and reference conditioning; investigate collinearity before increasing iterations |
| OLS/ridge returns negative fractions | Retain the raw fit as sensitivity analysis; prefer a non-negative constrained primary method |
| EpiDISH fractions do not sum to one | Confirm version 0.2.1 and `sum_to_one = TRUE`; audit `raw_estimates` and `backend_constraint` |
| `houseman_cp` and `epidish_cp` are identical | This is the expected alias; do not count them as two algorithms |
| OOR P values are `NA` | Check `calibration_status`; supply a compatible independent calibration distribution or report raw scores only |
| CBS bootstrap is very slow | Keep `reuse_cbs_nu = TRUE`, use progress/ETA, and time 20 replicates first |
| Results look plausible but truth is unavailable | Label them as unvalidated estimates; do not claim accuracy |
