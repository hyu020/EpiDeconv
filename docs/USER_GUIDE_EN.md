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

To install a local source tarball:

```r
install.packages("EpiDeconvHub_0.2.0.tar.gz",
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
  "epidish_rpc", "epidish_cp", "epidish_cbs", "houseman_cp",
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

In the GSE62924 test, `pgnnls` returned estimates but was marked non-converged for all five samples. OLS and ridge produced negative fractions. `epidish_cp` and its `houseman_cp` alias did not sum to one. The selector chose `epidish_cbs`.

## Step 11: Run out-of-reference diagnostics

```r
oor <- diagnose_oor(input_cc, fit, reference_cc)
oor
```

Without an in-reference calibration distribution generated with the same platform, reference, and processing workflow, `empirical_upper_p` is `NA`. In that case, use raw OOR scores descriptively; do not present them as thresholded P values.

## Step 12: Assess marker-set sensitivity with bootstrap

Estimate runtime with a small run first:

```r
system.time({
  bootstrap_smoke <- bootstrap_deconvolution(
    input_cc, reference_cc,
    method = selected_method,
    n_boot = 20L,
    seed = 1L,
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
  min_probes = 50L
)

bootstrap$n_success
bootstrap$failures
```

CBS bootstrap can be slow. In the test with five samples, 1,900 probes, and a 19-cell reference, 200 CBS replicates took approximately 18.2 minutes. The current function does not provide a complete percentage progress bar. Time a pilot first and use a recoverable batch environment for larger cohorts.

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

## Step 15: Respect the interpretation boundary

Without matched CBC, FACS, sorted-cell measurements, known-mixture fractions, or another independent ground truth, you may report successful execution and estimated fractions, but not validated accuracy. Phenotype correlations from very small smoke-test subsets are not suitable for inference.

## Troubleshooting quick reference

| Symptom | What the user should do |
|---|---|
| A method is not runnable | Inspect dependency fields in `list_methods()` and install the relevant optional package |
| Too few common probes | Check platform, probe-ID format, and reference source; do not blindly lower thresholds |
| Numeric matrix returned but not converged | Exclude it from the primary result; use a constrained alternative or inspect reference conditioning |
| Negative fractions | Do not truncate and present them as the original solution; prefer a non-negative constrained method |
| Fractions do not sum to one | Review method semantics and diagnostic warnings; exclude the result if inappropriate |
| OOR P values are `NA` | Supply a compatible calibration distribution or report only raw scores |
| Bootstrap is very slow | Time 20 replicates first, then run the planned analysis in a batch environment |
| Results look plausible but truth is unavailable | Label them as unvalidated estimates; do not claim accuracy |
