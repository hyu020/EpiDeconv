# EpiDeconvHub Step-by-Step User Guide (English)

This guide is for first-time EpiDeconvHub users. Its goal is not merely to make the functions finish, but to produce an auditable cell-composition analysis that is not silently invalidated by solver behavior. The worked example uses an Illumina 450K cord-blood beta matrix. Adult blood, tumour, and other tissues require a matching reference and tissue setting.

## Choose your starting point

If you are new to R, first identify the files you have:

| Your data | Start at | Shortest route |
|---|---|---|
| `.csv`, `.tsv`, or `.txt` beta matrix | Step 2 | Read table → `read_methylation()` → create reference → deconvolve |
| `.rds` beta matrix | Step 2 | `readRDS()` → `read_methylation()` |
| `.rda`/`.RData` | Step 2 | Isolated `load()` → identify the beta matrix |
| Paired `_Red.idat`/`_Grn.idat` files | Step 15 | `read_idat()` → `preprocess_idat()` → deconvolve |
| An `RGChannelSet` or similar object | Step 15 | `preprocess_idat()` or a specialised adapter |
| No reference matrix | Step 16 | Use an adapter with an internal reference, or unlabelled ReFACTor components |

## Before the first run: create a project directory

Do not scatter outputs across the desktop. Change only the first line below:

```r
project_dir <- file.path(getwd(), "epideconv_project")

dir.create(project_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_dir, "input"), showWarnings = FALSE)
dir.create(file.path(project_dir, "reference"), showWarnings = FALSE)
dir.create(file.path(project_dir, "results"), showWarnings = FALSE)
dir.create(file.path(project_dir, "logs"), showWarnings = FALSE)
setwd(project_dir)

getwd()
list.files()
```

Build portable paths with `file.path("data", "input.tsv")`; relative paths are resolved from `getwd()`.

## Four objects you must understand

| Object | Common variable | Orientation | Purpose |
|---|---|---|---|
| Raw beta matrix | `beta` | CpG × sample | DNA methylation values from 0 to 1 |
| Standard input | `input` | contains `input$beta` | Validated by `read_methylation()` |
| Reference object | `reference` | contains CpG × cell-type matrix | Created by `create_reference()` |
| Result object | `fit` | `fit$estimates` is cell type × sample | Fractions, residuals, convergence, diagnostics |

If later code reports mismatched row names, first check whether a matrix was transposed incorrectly instead of immediately lowering quality thresholds.

## Rules for first-time R users

1. Run one code block at a time. Stop at the first red error instead of pasting later blocks.
2. After creating an object, inspect it with `class()`, `dim()`, or `str()`.
3. R is case-sensitive: `beta`, `Beta`, and `BETA` are different objects.
4. Text after `#` is a comment and is not executed.
5. `<-` stores the result on the right under the name on the left.
6. Open function help with `?function_name` and list arguments with `args()`:

```r
?deconvolve
args(deconvolve)
str(input, max.level = 1)
str(reference, max.level = 1)
```

If R says `could not find function`, first run `library(EpiDeconvHub)`. If it says `there is no package called ...`, install the optional dependency named in the error.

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
  ref = "v0.5.1",
  dependencies = c("Depends", "Imports"),
  build_vignettes = FALSE
)
```

To install the 0.5.1 source tarball:

```r
install.packages("EpiDeconvHub_0.5.1.tar.gz",
                 repos = NULL, type = "source")
```

Source installation on Windows requires the Rtools release that matches R. Check it from R:

```r
Sys.which("make")
if (!requireNamespace("pkgbuild", quietly = TRUE)) install.packages("pkgbuild")
pkgbuild::has_build_tools(debug = TRUE)
```

Install only the optional backends you plan to run. Typical Bioconductor and CRAN commands are:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# EpiDISH methods
BiocManager::install("EpiDISH")

# Optional constrained/regularised solvers
install.packages(c("bvls", "glmnet"))

# IDAT workflow
BiocManager::install("minfi")
```

HiTIMED, HiBED, EpiSCORE, methylCC, and MethylResolver may not be installed from CRAN. Follow their upstream projects; a registered identifier does not mean that the backend is runnable on your computer.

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

## Step 2: Load data safely by file type

Choose one reader according to the file type. For a TSV/TXT whose first column is the CpG ID:

```r
beta_file <- "input/beta_matrix.tsv"
beta <- as.matrix(utils::read.delim(
  beta_file,
  row.names = 1,
  check.names = FALSE
))
storage.mode(beta) <- "double"
```

For a CSV whose first column is the CpG ID:

```r
beta_file <- "input/beta_matrix.csv"
beta <- as.matrix(utils::read.csv(
  beta_file,
  row.names = 1,
  check.names = FALSE
))
storage.mode(beta) <- "double"
```

RDS is usually simplest, but inspect the object first:

```r
obj <- readRDS("input/beta_matrix.rds")
class(obj)
dim(obj)

beta <- if (is.matrix(obj)) obj else as_beta_matrix(obj)
```

Load an unfamiliar `.rda` into an isolated environment instead of the global environment:

```r
data_file <- "GSE62924.rda"
e <- new.env(parent = emptyenv())
loaded <- load(data_file, envir = e)

stopifnot(all(c("data.beta", "data.pheno") %in% loaded))
beta <- e$data.beta
pheno <- e$data.pheno
```

If you do not know the object names inside the `.rda`, inspect rather than guess:

```r
loaded
lapply(loaded, function(nm) {
  obj <- get(nm, envir = e)
  list(class = class(obj), dim = dim(obj))
})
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
bootstrap$n_success_by_sample
bootstrap$failures
bootstrap$sample_failures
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
| EpiDISH fractions do not sum to one | Confirm version 0.2.1 or later and `sum_to_one = TRUE`; audit `raw_estimates` and `backend_constraint` |
| `houseman_cp` and `epidish_cp` are identical | This is the expected alias; do not count them as two algorithms |
| OOR P values are `NA` | Check `calibration_status`; supply a compatible independent calibration distribution or report raw scores only |
| CBS bootstrap is very slow | Keep `reuse_cbs_nu = TRUE`, use progress/ETA, and time 20 replicates first |
| Results look plausible but truth is unavailable | Label them as unvalidated estimates; do not claim accuracy |

# Appendix A: all exported functions, arguments, and choices

This section is the beginner's API dictionary. “Required” means that you must supply the argument. A default is what the package uses when the argument is omitted. When a function has `...`, those values are forwarded only to the named backend; do not mix options from unrelated backends.

## A1. Input, probes, and reference matrices

### `read_methylation()`: create a standard input

```r
read_methylation(
  x,
  platform = NULL,
  metadata = NULL,
  harmonize = TRUE,
  duplicate_strategy = c("mean", "median")
)
```

| Argument | Choices/default | Beginner explanation |
|---|---|---|
| `x` | Required numeric beta matrix or supported Bioconductor object | Matrix orientation must be CpG rows × sample columns; finite values must be in [0,1] |
| `platform` | `NULL` to infer; or `"450K"`, `"EPICv1"`, `"EPICv2"`, `"unknown"` | Specify it when the array is known |
| `metadata` | `NULL` or a sample × variable `data.frame` | Row names must be alignable to sample names |
| `harmonize` | `TRUE` or `FALSE`; default `TRUE` | Normalise EPIC v2 suffixes and collapse duplicate probes |
| `duplicate_strategy` | `"mean"` or `"median"`; default `"mean"` | How duplicate beta rows are collapsed |

The return value is a `MethArrayInput`. Common fields are `input$beta`, `input$platform`, `input$metadata`, and `input$probe_harmonization`.

### `as_beta_matrix()`: extract a beta matrix

```r
as_beta_matrix(x)
```

`x` is a standard input, supported Bioconductor object, or existing matrix. There are no optional arguments. It returns an ordinary numeric matrix and does not choose a reference or deconvolve samples.

### `detect_platform()`: infer the array from probe IDs

```r
detect_platform(x)
```

`x` may be a matrix or probe-ID vector. There are no optional arguments. The result is `"450K"`, `"EPICv1"`, `"EPICv2"`, or `"unknown"`. This is heuristic; prefer the sample sheet and laboratory record when available.

### `normalize_probe_ids()`: remove EPIC v2 design suffixes

```r
normalize_probe_ids(ids)
```

`ids` is a character vector. The function removes only terminal design suffixes such as `_TC21`; it does not rewrite arbitrary text inside IDs.

### `harmonize_probes()`: collapse duplicate probes

```r
harmonize_probes(
  beta,
  strategy = c("mean", "median", "min", "best_detection"),
  detection_p = NULL,
  normalize_ids = TRUE
)
```

| Argument | All choices | Meaning |
|---|---|---|
| `beta` | Required CpG × sample matrix | Matrix to harmonise |
| `strategy` | `"mean"`, `"median"`, `"min"`, `"best_detection"` | Mean, median, minimum, or best design by detection P value |
| `detection_p` | `NULL` or matrix matching beta | Required for `best_detection`; `min` is commonly used to collapse detection P values |
| `normalize_ids` | `TRUE`/`FALSE`; default `TRUE` | Run probe-ID normalisation first |

### `create_reference()`: create a reference object

```r
create_reference(
  matrix, id, tissue,
  platform = "unknown",
  metadata = list(),
  harmonize = TRUE,
  duplicate_strategy = c("mean", "median")
)
```

| Argument | Choices/default | Meaning |
|---|---|---|
| `matrix` | Required CpG × cell-type matrix | Column names must be unique cell labels |
| `id` | Required non-empty string | Include source and version, for example `"EpiDISH_Blood_2026-08"` |
| `tissue` | Required tissue description | For example `"adult blood"` or `"BRCA tumour"` |
| `platform` | Default `"unknown"`; one or more labels | Declared compatible arrays |
| `metadata` | Empty `list()` by default | DOI, paper, download date, hash, preprocessing, and provenance |
| `harmonize` | Default `TRUE` | Normalise and collapse duplicate probes |
| `duplicate_strategy` | `"mean"` or `"median"` | How reference duplicates are collapsed |

### `check_compatibility()`: pre-fit compatibility check

```r
check_compatibility(
  input, reference,
  min_probes = 50L,
  min_retention = 0.5
)
```

| Argument | Valid range | Meaning |
|---|---|---|
| `input` | Required | Beta matrix or `MethArrayInput` |
| `reference` | Required `MethReference` | Reference to be fitted |
| `min_probes` | Positive integer; default 50 | Minimum common probe count |
| `min_retention` | 0 to 1; default 0.5 | Minimum fraction of reference probes retained |

The result contains `compatible`, `reasons`, `common_probes`, `n_common`, `retention`, and `platform_ok`.

## A2. Method inventory and recommendation

### `list_methods()`

```r
list_methods(refresh_availability = TRUE)
```

`TRUE` actively checks optional dependencies; `FALSE` returns registry information faster. Important columns are `implemented`, `support_level`, `alias_of`, `independent_backend`, `dependency_installed`, and `runnable`.

### `method_support_summary()`

```r
method_support_summary(refresh_availability = TRUE)
```

The argument has the same choices as `list_methods()`. The function reports deduplicated counts of registered identifiers, supported methods, independent backends, and currently runnable methods.

### `method_info()`

```r
method_info(method)
```

`method` must be one name from `list_methods()$method`. There are no other arguments. Use it to determine whether a name is an independent algorithm, alias, literature-only entry, or external service.

### `load_frozen_recommender()`

```r
model <- load_frozen_recommender()
```

`type = "method"` (default) loads the original method-ranking model.
`type = "configuration"` loads the platform-stratified reference/solver model.
Both use development data only. See the 0.5.1 workflow below for configuration use.

### `calibrate_recommender()`

```r
calibrate_recommender(
  metrics,
  error_metric = "rmse",
  context_columns = intersect(
    c("tissue", "platform", "resolution"), names(metrics)
  )
)
```

| Argument | Choices | Meaning |
|---|---|---|
| `metrics` | Required `data.frame` | Must contain `method` and an error column |
| `error_metric` | Default `"rmse"`; any lower-is-better column | For example `"mae"` |
| `context_columns` | Automatically uses present `tissue`, `platform`, `resolution` columns; may be `character()` | Defines application strata |

### `recommend_deconvolution()`

```r
recommend_deconvolution(
  input,
  tissue = "unknown",
  tumour = FALSE,
  high_resolution = FALSE,
  reference = NULL,
  benchmark_model = NULL
)
```

| Argument | Choices/default | Meaning |
|---|---|---|
| `input` | Required | Standard input or beta matrix |
| `tissue` | Free text; default `"unknown"` | Rules recognise terms such as cord/placenta/newborn and blood/leuk/PBMC |
| `tumour` | `TRUE`/`FALSE`; default `FALSE` | Whether the specimen is tumour tissue |
| `high_resolution` | `TRUE`/`FALSE`; default `FALSE` | Prefer finer immune subtypes |
| `reference` | `NULL` or `MethReference` | Adds reference-compatibility gating when supplied |
| `benchmark_model` | `NULL` or recommendation model | From `load_frozen_recommender()` or `calibrate_recommender()` |

## A3. Core deconvolution functions

### `deconvolve()`: unified main entry point

```r
deconvolve(
  input,
  reference = NULL,
  method = "pgnnls",
  sum_to_one = TRUE,
  min_probes = 50L,
  min_retention = 0.5,
  engine = c("auto", "R", "cpp"),
  coefficient_policy = c("auto", "raw", "truncate", "simplex"),
  na_action = c("sample_subspace", "cohort_complete", "fail"),
  ...
)
```

All `method` values are listed below:

| Method value | Type | Important note |
|---|---|---|
| `"pgnnls"` | Native non-negative/simplex solver | Recommended fast constrained baseline |
| `"pca_pgnnls"` | Reference-only PCA followed by constrained projection | Controls include `variance_explained` and `max_components` |
| `"hmd"` | Hierarchical mass-preserving solver | Requires an explicit hierarchy; see the HMD tutorial |
| `"ols"` | Unconstrained least squares | May be negative; sensitivity analysis only |
| `"ridge"` | Ridge regression | May be negative; `lambda` is passed through `...` |
| `"bvls"` | Bounded least squares | Requires package `bvls` |
| `"lasso"` | Non-negative lasso | Requires `glmnet` |
| `"elastic_net"` | Non-negative elastic net | Requires `glmnet` |
| `"epidish_rpc"` | EpiDISH RPC | Requires `EpiDISH` |
| `"epidish_cp"` | EpiDISH CP | Composition closure in version 0.2.1 |
| `"epidish_cbs"` | EpiDISH CBS | Slower; supports `nu.v` tuning |
| `"houseman_cp"` | Alias of `epidish_cp` | Never count twice |
| `"methylcc"` | methylCC adapter | Usually call `deconvolve_methylcc()` directly |
| `"refactor"` | ReFACTor latent components | Requires `k`; not named fractions |
| `"episcore"` | EpiSCORE | Requires a gene-level reference |
| `"hitimed"` | HiTIMED | Requires `tumour_type` |
| `"hibed"` | HiBED | Brain-specific |
| `"methylresolver"` | MethylResolver | Tumour-mixture adapter |

Other main arguments:

| Argument | All choices/range | Meaning |
|---|---|---|
| `reference` | `NULL` by default; `MethReference` for most methods | Specialised adapters may use internal or differently formatted references |
| `sum_to_one` | `TRUE`/`FALSE`; default `TRUE` | Require composition sums of one |
| `min_probes` | Positive integer; default 50 | Common-probe threshold |
| `min_retention` | 0 to 1; default 0.5 | Reference-retention threshold |
| `engine` | `"auto"`, `"R"`, `"cpp"` | Compiled pGNNLS supports observed subspaces; auto prefers C++ where available |
| `na_action` | `"sample_subspace"`, `"cohort_complete"`, `"fail"` | Per-sample observed probes, cohort intersection, or rejection of missing observations |
| `coefficient_policy` | `"auto"`, `"raw"`, `"truncate"`, `"simplex"` | Automatic/native, unchanged, set negatives to zero, or project to non-negative sum-one; raw values stay in `raw_estimates` |

All known package-level `...` choices:

| Method | `...` arguments | Defaults/range |
|---|---|---|
| pGNNLS | `tol`, `max_iter` | `1e-8`, `5000L`; tolerance >0, iterations positive integer |
| ridge | `lambda` | `1e-6`; any non-negative number |
| BVLS | `lower`, `upper` | 0 and 1; scalars or one value per cell type |
| lasso/elastic net | `lambda`, `nfolds` | `lambda = NULL` invokes CV; `nfolds = 5L` and at least 3 |
| EpiDISH methods | `maxit`, `nu.v`, `constraint`, `backend_verbose` | 50; `c(0.25,0.5,0.75)`; `"equality"`/`"inequality"`; backend output hidden by default |
| HiTIMED | `tumour_type`, `layer`, `tissue_type` | Tumour code; 1–6; `"tumor"` |
| HiBED | `layer` | 1 or 2; default 2 |
| ReFACTor | `k`, `sparsity`, `covariates`, TCA options | `k` required; 500 CpGs; covariates NULL |
| MethylResolver | `alpha`, `absolute`, upstream options | `seq(0.5,0.9,0.05)`; FALSE |
| EpiSCORE | `array_type`, `preaggregated`, `use_weights`, `weight_threshold` | See specialised function below |
| methylCC | `find_dmrs_object`, `demo`, `methylCC::estimatecc()` options | Version-dependent; prefer the direct wrapper |

Important result fields are `estimates`, `raw_estimates`, `method`, `reference_id`, `common_probes`, `probe_retention`, `residual_rmse`, `convergence`, `runtime_seconds`, and `diagnostics`.

### `deconvolve_many()`: run several methods

```r
deconvolve_many(
  input,
  reference = NULL,
  methods = c("pgnnls", "ols", "ridge", "epidish_rpc"),
  continue_on_error = TRUE,
  method_args = list(),
  ...
)
```

| Argument | Choices | Meaning |
|---|---|---|
| `methods` | One or more `deconvolve()` method names | Do not include both `epidish_cp` and alias `houseman_cp` |
| `continue_on_error` | `TRUE`/`FALSE`; default `TRUE` | TRUE stores a `MethDeconvFailure` and continues |
| `method_args` | Named `list()` | Method-specific argument lists |
| `...` | Shared arguments | Passed to every method, for example `min_probes` |

```r
fits <- deconvolve_many(
  input, reference,
  methods = c("pgnnls", "ridge", "epidish_cbs"),
  method_args = list(
    pgnnls = list(tol = 1e-8, max_iter = 10000L),
    ridge = list(lambda = 1e-4),
    epidish_cbs = list(nu.v = c(0.25, 0.5, 0.75))
  ),
  min_probes = 50L
)
```

### `select_best_result()`: select with hard gates

```r
select_best_result(
  results,
  recommendations = NULL,
  tie_band = 0.05,
  min_probe_retention = 0.5,
  severe_oor_methods = character()
)
```

| Argument | Default/range | Meaning |
|---|---|---|
| `results` | Required named result list | Usually from `deconvolve_many()` |
| `recommendations` | `NULL` or recommendation table | Adds development-error ranking |
| `tie_band` | Non-negative; default 0.05 | Relative development-error band treated as a near tie |
| `min_probe_retention` | 0 to 1; default 0.5 | Lower values are ineligible |
| `severe_oor_methods` | Empty character vector by default | Methods failed by an externally calibrated OOR rule |

The function abstains when no method passes convergence, composition validity, compatibility, retention, and OOR gates.

### `project_simplex()`: numerical projection helper

```r
project_simplex(x, z = 1)
```

`x` must be a finite numeric vector. `z` is the positive target sum, default 1. The output is non-negative and sums to `z`. Mathematical post-processing cannot repair a biologically inappropriate reference.

## A4. Diagnostics, uncertainty, and reports

### `diagnose_deconvolution()`

```r
diagnose_deconvolution(result, reference)
```

Both arguments are required; there are no optional arguments. It returns reference condition number, VIF, sum error, negative fraction, minimum estimate, residuals, cohort-relative OOR Z scores, and warnings.

### `diagnose_oor()`

```r
diagnose_oor(input, result, reference, calibration = NULL)
```

| Argument | Choices | Meaning |
|---|---|---|
| `input`, `result`, `reference` | Required | Must come from the same fitted workflow |
| `calibration` | `NULL` or finite numeric vector | Independent in-reference OOR scores from the same platform, preprocessing, reference, and scoring pipeline |

Without calibration, the raw `oor_score` is available but `empirical_upper_p` is NA. The empirical P value is `(1 + calibration scores >= observed)/(n + 1)`.

### `bootstrap_deconvolution()`

```r
bootstrap_deconvolution(
  input, reference,
  method = "pgnnls",
  n_boot = 200L,
  conf = 0.95,
  seed = 1L,
  calibration_factor = 1,
  progress = interactive(),
  progress_every = NULL,
  reuse_cbs_nu = TRUE,
  ...
)
```

| Argument | All choices/range | Meaning |
|---|---|---|
| `method` | Any compatible `deconvolve()` method; default pGNNLS | CBS is usually slowest |
| `n_boot` | At least 2; default 200 | Pre-specify the final replicate count |
| `conf` | Between 0 and 1; default 0.95 | Quantile interval level |
| `seed` | One integer; default 1 | Reproducible sampling |
| `calibration_factor` | ≥1; default 1 | Widen only when justified by external calibration |
| `progress` | `TRUE`, `FALSE`, or callback; interactive default | Callback receives completed, total, percent, elapsed, ETA, failures, method |
| `progress_every` | `NULL` for about every 1%, or positive integer | Replicates between updates |
| `reuse_cbs_nu` | `TRUE`/`FALSE`; default `TRUE` | Reuse point-fit CBS tuning value |
| `...` | Any `deconvolve()` arguments | For example `min_probes`, `engine`, and method-specific options |

The result contains `point`, `draws`, `lower`, `upper`, `n_success`, `n_success_by_sample`,
`failures`, `sample_failures`, `runtime_seconds`, and `reused_cbs_nu`.
`n_success` counts replicates finite and converged for every sample;
`n_success_by_sample` counts successful replicates separately per sample.
Non-converged or non-finite sample draws are excluded from intervals while valid samples remain.
Partially successful replicates are also recorded in `failures`; inspect the usable count for each sample.

### `write_qc_report()`

```r
write_qc_report(
  result, reference, file,
  input = NULL,
  recommendations = NULL,
  title = "EpiDeconvHub quality-control report"
)
```

`result`, `reference`, and `file` are required. `input` adds scale-free OOR diagnostics, `recommendations` adds the ranking table, and `title` accepts any non-empty report title. The output is a self-contained HTML file.

## A5. IDAT and native Houseman/IDOL workflow

### `read_idat()`

```r
read_idat(
  path,
  recursive = TRUE,
  decompress = TRUE,
  cache_dir = tempfile("epideconvhub_idat_"),
  extended = TRUE
)
```

| Argument | Choices | Meaning |
|---|---|---|
| `path` | Required directory | Contains uniquely paired Red/Grn IDATs |
| `recursive` | TRUE/FALSE; default TRUE | Search subdirectories |
| `decompress` | TRUE/FALSE; default TRUE | Stage `.idat.gz`; compressed input cannot use FALSE |
| `cache_dir` | Temporary default or persistent directory | Staging location |
| `extended` | TRUE/FALSE; default TRUE | Passed to `minfi::read.metharray.exp()` |

### `preprocess_idat()`

```r
preprocess_idat(
  rg,
  method = c("noob", "funnorm", "raw"),
  detection_cutoff = 0.01,
  filter_failed = TRUE
)
```

| Argument | All choices | Meaning |
|---|---|---|
| `rg` | Required RGChannelSet | Usually from `read_idat()` |
| `method` | `"noob"`, `"funnorm"`, `"raw"` | Noob background correction, functional normalisation, or raw preprocessing |
| `detection_cutoff` | Between 0 and 1; default 0.01 | Detection-P threshold |
| `filter_failed` | TRUE/FALSE; default TRUE | Set failed beta values to NA |

The result contains `input`, `detection_p`, `detection_p_raw`, `qc`, `processed`, `preprocessing`, `detection_cutoff`, and array annotation.

### `deconvolve_idat()`

```r
deconvolve_idat(
  path, reference,
  methods = c("pgnnls", "epidish_rpc", "epidish_cp"),
  preprocessing = c("noob", "funnorm", "raw"),
  ...
)
```

`path` and `reference` are required. `methods` accepts `deconvolve_many()` names; `preprocessing` is one of the three values shown; `...` is passed to `deconvolve_many()`.

### `deconvolve_houseman_idat()`

```r
deconvolve_houseman_idat(
  path,
  referenceset = NULL,
  allow_download = FALSE,
  composite_cell_type = "Blood",
  process_method = "preprocessNoob",
  probe_select = "IDOL",
  cell_types = c("CD8T", "CD4T", "NK", "Bcell", "Mono", "Neu"),
  reference_platform = "IlluminaHumanMethylationEPIC",
  cache_dir = tempfile("epideconvhub_houseman_idat_"),
  ...
)
```

| Argument | Default/choices | Meaning |
|---|---|---|
| `referenceset` | `NULL` | Prefer a locally cached FlowSorted reference RGChannelSet |
| `allow_download` | FALSE | Set TRUE only to explicitly allow ExperimentHub access |
| `composite_cell_type` | `"Blood"` | Upstream composite tissue type |
| `process_method` | `"preprocessNoob"` | Upstream-supported preprocessing name |
| `probe_select` | `"IDOL"` | Upstream-supported probe-selection mode |
| `cell_types` | Six blood types shown above | Modify only within upstream reference support |
| `reference_platform` | Full EPIC platform name | Must match the reference set |
| `cache_dir` | Temporary directory | Compressed-IDAT staging directory |
| `...` | Upstream `estimateCellCounts2()` arguments | Version-dependent; inspect upstream help first |

## A6. Tissue-specific and reference-free adapters

### `deconvolve_methylcc()` and `prepare_methylcc_dmrs()`

```r
deconvolve_methylcc(object, ...)
prepare_methylcc_dmrs(cache_file = NULL, overwrite = FALSE)
```

`object` must be a methylCC-supported `RGChannelSet`, `GenomicMethylSet`, or `BSseq`. `...` is passed to `methylCC::estimatecc()`; common values are `find_dmrs_object` for a precomputed model and `demo = TRUE` for upstream demo mode. `prepare_methylcc_dmrs()` accepts an optional RDS `cache_file`; `overwrite` controls rebuilding. The default model needs methylCC, minfi, and FlowSorted.Blood.450k.

### `estimate_refactor()`

```r
estimate_refactor(
  input, k,
  sparsity = 500L,
  covariates = NULL,
  ...
)
```

`k` is the pre-specified positive number of latent sources. `sparsity` is the number of signal CpGs. `covariates` is a sample × covariate matrix. `...` is passed to `TCA::refactor()`. Returned `scores` and `loadings` do not have cell-type labels.

### `deconvolve_hitimed()`

```r
deconvolve_hitimed(
  input, tumour_type,
  layer = 6L,
  tissue_type = "tumor"
)
```

`tumour_type` is one HiTIMED-supported TCGA-style code such as `"BRCA"`. `layer` is an integer from 1 through 6. `tissue_type` defaults to `"tumor"`; non-tumour labels must be recognised by upstream HiTIMED.

### `deconvolve_hibed()`

```r
deconvolve_hibed(input, layer = 2L)
```

`layer` is 1 or 2, default 2. Use only for biological contexts supported by HiBED brain references.

### `deconvolve_methylresolver()`

```r
deconvolve_methylresolver(
  input,
  reference = NULL,
  alpha = seq(0.5, 0.9, by = 0.05),
  absolute = FALSE,
  ...
)
```

`reference = NULL` uses the upstream signature; a CpG × cell-type matrix may be supplied. `alpha` is the least-trimmed-squares grid. `absolute` requests purity-scaled absolute fractions. `...` is forwarded to MethylResolver. The adapter controls temporary output, serial execution, and sample-name auditing; do not duplicate core input names in `...`.

### `deconvolve_episcore()`

```r
deconvolve_episcore(
  input, reference,
  array_type = NULL,
  preaggregated = FALSE,
  use_weights = TRUE,
  weight_threshold = 0.4
)
```

| Argument | All choices | Meaning |
|---|---|---|
| `reference` | Required gene × cell matrix with weights in final column | At least ten matching genes |
| `array_type` | `NULL` to infer; `"450k"`, `"850k"`, `"EPICv2"` | Required manually for unknown platforms |
| `preaggregated` | TRUE/FALSE; default FALSE | TRUE means input is already gene × sample |
| `use_weights` | TRUE/FALSE; default TRUE | Use final reference weight column |
| `weight_threshold` | Default 0.4 | Informative-gene weight threshold |

### `hierarchical_deconvolution()`

```r
hierarchical_deconvolution(
  input,
  broad_reference,
  fine_reference,
  compartment = "Immune",
  method = "pgnnls",
  min_compartment = 1e-4,
  clip = TRUE,
  ...
)
```

| Argument | Choices | Meaning |
|---|---|---|
| `broad_reference` | Required | Must contain the target broad class and at least one other class |
| `fine_reference` | Required | Subtype reference within the target class |
| `compartment` | `"Immune"` default | Must exactly match a broad-reference column |
| `method` | Any compatible `deconvolve()` method; pGNNLS default | Same method is used in both stages |
| `min_compartment` | Between 0 and 1; default `1e-4` | Samples below threshold skip stage two |
| `clip` | TRUE/FALSE; default TRUE | Clip reconstructed conditional beta to [0,1] |
| `...` | `deconvolve()` arguments | For example `min_probes`, `engine`, `tol` |

## A7. Simulation and benchmarking

### `simulate_mixtures()`

```r
simulate_mixtures(
  reference,
  proportions,
  noise_sd = 0,
  seed = 1L
)
```

`proportions` is a cell-type × sample matrix whose row names exactly match reference columns; each column must be non-negative and sum to one. `noise_sd` is a non-negative Gaussian standard deviation. `seed` is one integer. The returned standard input stores truth in the `truth` attribute.

### `benchmark_deconvolution()`

```r
benchmark_deconvolution(estimate, truth)
```

`estimate` is a `MethDeconvResult` or estimate matrix. `truth` is a cell-type × sample truth matrix. There are no optional arguments. Output includes per-cell MAE, RMSE, bias, Pearson, Spearman, and overall metrics.

# Appendix B: complete template with only paths to edit

```r
library(EpiDeconvHub)

# 1. Edit these three paths
beta_file <- "input/beta_matrix.tsv"
reference_file <- "reference/reference_matrix.tsv"
output_dir <- "results/run_001"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Read files; the first column must be CpG IDs
beta <- as.matrix(utils::read.delim(
  beta_file, row.names = 1, check.names = FALSE
))
reference_matrix <- as.matrix(utils::read.delim(
  reference_file, row.names = 1, check.names = FALSE
))
storage.mode(beta) <- "double"
storage.mode(reference_matrix) <- "double"

# 3. Basic audit
stopifnot(nrow(beta) > ncol(beta))
stopifnot(all(is.finite(beta) | is.na(beta)))
stopifnot(min(beta, na.rm = TRUE) >= 0, max(beta, na.rm = TRUE) <= 1)
stopifnot(!anyDuplicated(colnames(beta)))

# 4. Create objects; replace platform and tissue with the truth
input <- read_methylation(beta, platform = "EPICv1")
reference <- create_reference(
  reference_matrix,
  id = "my_reference_v1",
  tissue = "adult blood",
  platform = c("450K", "EPICv1")
)

# 5. Compatibility
compat <- check_compatibility(input, reference)
print(compat)
stopifnot(isTRUE(compat$compatible))

# 6. Recommendation and multiple methods
recommendations <- recommend_deconvolution(
  input,
  tissue = "adult blood",
  tumour = FALSE,
  high_resolution = FALSE,
  reference = reference,
  benchmark_model = load_frozen_recommender()
)
fits <- deconvolve_many(
  input, reference,
  methods = c("pgnnls", "ridge", "epidish_rpc", "epidish_cp"),
  continue_on_error = TRUE
)

# 7. Selection may legitimately abstain
selection <- select_best_result(fits, recommendations)
utils::write.table(
  selection, file.path(output_dir, "method_selection.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
if (!any(selection$selected)) {
  stop("No method passed all hard gates; inspect failures and diagnostics.")
}
selected_method <- selection$method[selection$selected][1]
fit <- fits[[selected_method]]

# 8. OOR and bootstrap
oor <- diagnose_oor(input, fit, reference)
boot <- bootstrap_deconvolution(
  input, reference,
  method = selected_method,
  n_boot = 200L,
  seed = 20260823L,
  progress = TRUE,
  reuse_cbs_nu = TRUE
)

# 9. Export
fractions <- data.frame(
  sample_id = colnames(fit$estimates),
  t(fit$estimates),
  check.names = FALSE
)
utils::write.table(
  fractions, file.path(output_dir, "cell_fractions.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
utils::write.table(
  oor, file.path(output_dir, "oor.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
saveRDS(fits, file.path(output_dir, "all_fits.rds"))
saveRDS(boot, file.path(output_dir, "bootstrap.rds"))
write_qc_report(
  fit, reference,
  file.path(output_dir, "QC_report.html"),
  input = input,
  recommendations = recommendations
)
writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo.txt")
)
```

# HMD: complete hierarchical workflow (0.3.1)

## The model and its units

HMD estimates model contributions from DNA methylation beta values using an
explicit child-to-parent hierarchy. Stage 1 defaults to non-negative least
squares on child reference profiles followed by closure and parent aggregation
(`child_cone`). Stage 2 solves one global quadratic program with non-negative
children and exact fixed-parent mass constraints. `centroid` is an alternative
parent-centroid strategy. Optional weights apply to Stage 2, not Stage 1.

For the scaled weighted Gram matrix `D` and target `d`, Stage 2 minimizes
`z' D z / 2 - d' z` subject to `z >= 0` and `G z = p`, where `G` maps each child
to one parent and `p` contains the fixed masses. The effective numerical ridge
is `max(lambda, 1e-10)`. The active-set QP backend has a projected-gradient
fallback solving the same constrained problem.

Raw contributions, threshold-based reports and physically calibrated quantities
are different outputs. A closed reference-model allocation is not automatically
a physical cell-count fraction. Reference composition, DNA contribution and
cell-count denominators must be distinguished.

## Run the bundled example

The bundled matrices are synthetic, with known contributions and an explicit
hierarchy. They illustrate interfaces and accounting; they are not biological
reference data or physical calibration materials.

```r
library(EpiDeconvHub)
read_example <- function(name) {
  as.matrix(read.delim(
    system.file("extdata", name, package = "EpiDeconvHub"),
    row.names = 1, check.names = FALSE
  ))
}
X <- read_example("hmd_example_reference.tsv")
beta <- read_example("hmd_example_beta.tsv")
truth <- read_example("hmd_example_truth.tsv")
mapping <- read.delim(system.file(
  "extdata", "hmd_example_groups.tsv", package = "EpiDeconvHub"
))
groups <- setNames(mapping$parent, mapping$child)
reference <- create_reference(X, "hmd_synthetic_v1", "synthetic")
reference <- create_hierarchical_reference(reference, groups)
input <- read_methylation(beta, platform = "unknown")
fit <- deconvolve(input, reference, method = "hmd")
fit
fit$numerical_diagnostics
```

The mapping is matched by child names, not vector position. A parent may share
a label with a child; long outputs distinguish them using `node_level`.

```r
fit$parent_estimates
fit$reported_contributions
fit$unresolved_mass
head(fit$node_results)
stopifnot(max(fit$numerical_diagnostics$mass_error) <= 1e-8)
```

Without reporting calibration, the reporting ledger leaves all model mass
unreported within its parent. `estimates` still contains the ungated model
allocations. `quantitative_estimates` remains `NA` without matching physical
calibration. Missing reports do not establish a biological absence.

## Training-only reporting thresholds

```r
calibration <- calibrate_hmd_reporting(
  input, reference, truth, probability = .95, specimen = "synthetic"
)
fit_reported <- deconvolve_hmd(
  input, reference, reporting_calibration = calibration, specimen = "synthetic"
)
calibration$thresholds
fit_reported$reported_contributions
fit_reported$unresolved_mass
```

This tiny demonstration reuses the example to explain the API. In a real
analysis, construct thresholds from designated training/calibration mixtures
and evaluate reporting on separate material. Exact zeros in `truth` define
null allocations; a child without usable nulls receives an infinite threshold.
The quantile uses type 1. These thresholds are not physical LoD or LoQ.
Reference values, groups, platform, preprocessing metadata, specimen,
denominator, parent strategy, ridge and weights must match the calibration.
Sample-specific weight matrices cannot silently transfer to a differently
weighted cohort. Set `reference$metadata$preprocessing` to the protocol label.

## A real twelve-subtype blood reference

EpiDISH supplies the published Salas-derived twelve-subtype references:
`cent12CT.m` for EPIC and `cent12CT450k.m` for 450K. Load them from the installed
upstream package instead of copying a local research file. Consult
`help("cent12CT.m", package = "EpiDISH")`, `citation("EpiDISH")` and its source
references. EpiDISH is an optional dependency for this resource workflow;
HMD itself uses nnls and quadprog.

```r
if (!requireNamespace("EpiDISH", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("EpiDISH")
}
resource <- new.env(parent = baseenv())
data("cent12CT.m", package = "EpiDISH", envir = resource)
X_blood <- resource$cent12CT.m
groups_blood <- c(
  CD4Tnv = "T", Baso = "Granulocyte", CD4Tmem = "T", Bmem = "B",
  Bnv = "B", Treg = "T", CD8Tmem = "T", CD8Tnv = "T",
  Eos = "Granulocyte", NK = "NK", Neu = "Granulocyte", Mono = "Monocyte_DC"
)
reference_blood <- create_hierarchical_reference(
  create_reference(X_blood, "EpiDISH_cent12CT", "adult blood",
                   platform = "EPICv1",
                   metadata = list(source = "EpiDISH::cent12CT.m")),
  groups_blood
)
beta_blood <- as.matrix(read.delim(
  file.path("data", "blood_beta.tsv"), row.names = 1, check.names = FALSE
))
input_blood <- read_methylation(beta_blood, platform = "EPICv1")
check_compatibility(input_blood, reference_blood)
fit_blood <- deconvolve(input_blood, reference_blood, method = "hmd", specimen = "whole_blood")
```

For 450K, load `cent12CT450k.m` and declare `platform = "450K"`. EPIC v2 probe-ID
harmonization does not establish biological or technical transfer validation;
declare compatibility only with appropriate evidence. The twelve mutually
exclusive identity profiles in this example are not twenty-eight independently
quantifiable cell states. PBMC, whole-blood and buffy-coat denominators differ.
Resource details: [EpiDISH](https://bioconductor.org/packages/EpiDISH/),
[twelve-subtype reference study](https://doi.org/10.1186/s13073-023-01211-5).

## Full HMD controls

Use `help("deconvolve_hmd")` for every argument. The defaults are
`parent_strategy = "child_cone"`, `parent_estimates = NULL`, `weights = NULL`,
`lambda = 0`, `reporting_calibration = NULL`, `capability = NULL`,
`specimen = "unspecified"`, `denominator = "within_reference"`,
`min_probes = 50`, `min_retention = .5`, `tol = 1e-8`, `max_iter = 20000`,
`solver = "auto"`, `ood_cutoff = Inf`, and `progress = FALSE`.
`groups = NULL` uses the mapping in the reference.

`parent_estimates` must name every parent and sample. Column sums may be below
one; these masses are preserved without closure. `solver = "projected_gradient"`
directly selects the fallback for sensitivity analysis. Numerical diagnostics
report feasibility and KKT stationarity; they do not demonstrate identifiability.
An unsuccessful or insufficiently covered sample does not stop other samples.
No arbitrary small-parent fraction gate is imposed.

## Physical calibration and machine-readable states

`capability` is an optional data frame with `node`, `reference_id`, `specimen`,
`platform`, `denominator`, `status`, `physical_validated`, `lod` and `loq`.
Matching is exact to the analysis context. Use logical `physical_validated` and
numeric limits. Fine quantitative output requires `QUANTITATIVE_FINE`,
`physical_validated = TRUE`, and `0 <= lod <= loq <= 1`. Values below LoQ are
withheld in `quantitative_estimates`, while raw allocations are retained.
Parent quantitative output requires `QUANTITATIVE_PARENT`, matching physical
validation, and valid limits `0 <= lod <= loq <= 1`. Parent values below LoQ
remain available as raw model mass but have an `NA` quantitative value and a
`BELOW_LOQ` flag; values below LoD also have `BELOW_LOD`.
This table describes evidence supplied by the user; setting a flag
does not generate that evidence. Add `node_level = "fine"` or `"parent"` when
labels overlap. Duplicate rows for the same context and level are rejected.

HMD uses `QUANTITATIVE_FINE`, `QUANTITATIVE_PARENT`, `FINE_FINGERPRINT_SCORE`,
`UNRESOLVED_PARENT_FALLBACK` and `FULL_ABSTAIN_OOD`. The wider vocabulary reserves
`FUNCTIONAL_STATE_SCORE` for independently defined state assays; HMD does not
derive RNA states from mixture fractions. `BELOW_LOD` and `BELOW_LOQ` are flags.
An explicit externally calibrated `ood_cutoff` can withhold node reports while
preserving raw allocations. The default performs no calibrated OOD rejection.

## Compare methods and inspect sensitivity

```r
fits <- deconvolve_many(
  input, reference, methods = c("hmd", "pgnnls"),
  method_args = list(hmd = list(lambda = .001))
)
select_best_result(fits)
boot <- bootstrap_deconvolution(
  input, reference, method = "hmd", n_boot = 5, seed = 7, progress = FALSE
)
boot$interval_target
```

HMD counts as one independent backend. Recommendations require an explicit
hierarchy; they do not automatically rank HMD first. Compare the same reference,
nodes, denominator and output target. A partial-mass or abstained HMD result
requires a separate matched-target comparison. Selection uses ungated allocations,
not thresholded reports. Bootstrap refits both stages unless parent masses are
explicitly fixed; fixed-parent runs measure conditional sensitivity. Report
calibration is not retrained inside replicates. Bootstrap intervals target
ungated contributions and are not automatically calibrated confidence intervals.

## Save the different outputs

```r
dir.create("results", showWarnings = FALSE)
write.csv(fit$estimates, file.path("results", "hmd_model_contributions.csv"))
write.csv(fit_reported$reported_contributions, file.path("results", "hmd_reported_contributions.csv"))
write.csv(fit_reported$unresolved_mass, file.path("results", "hmd_unresolved_mass.csv"))
write.csv(fit$quantitative_estimates, file.path("results", "hmd_physical_quantities.csv"))
write.csv(fit$node_results, file.path("results", "hmd_nodes.csv"), row.names = FALSE)
write_qc_report(fit, reference, file.path("results", "hmd_report.html"), input = input)
```

Mass conservation does not eliminate statistical misallocation. Performance
depends on reference, material, resolution and calibration design. Finite
numerical outputs, structural-zero false positives, reporting sensitivity and
physical quantification must be evaluated separately.

## Complete HMD API options

`deconvolve_hmd()` and `deconvolve(..., method = "hmd")` use the following HMD controls.
Pass method-specific controls through `method_args$hmd` in `deconvolve_many()`.
The old `hierarchical_deconvolution()` remains a separate conditional-beta method.

| Parameter | Default / options | Meaning |
|---|---|---|
| `input` | `required` | CpG-by-sample beta matrix or MethArrayInput. |
| `reference` | `required` | MethReference, preferably a hierarchical reference. |
| `groups` | `NULL` | Named child-to-parent mapping; NULL uses reference$groups. |
| `parent_strategy` | `"child_cone"; "centroid"` | Normalized child NNLS aggregation, or constrained parent-centroid fit. |
| `parent_estimates` | `NULL` | Optional named parent×sample matrix; preserves supplied totals at or below one. |
| `weights` | `NULL` | Non-negative probe vector or probe×sample matrix; applies only to Stage 2. |
| `lambda` | `0` | Non-negative scaled ridge; numerical floor 1e-10. |
| `reporting_calibration` | `NULL; FALSE; calibration object` | NULL inherits reference calibration; FALSE disables gating calibration. |
| `capability` | `NULL` | Physical evidence table with exact node/reference/specimen/platform/denominator matching. |
| `specimen` | `"unspecified"` | One specimen label; must match calibration. |
| `denominator` | `"within_reference"` | One denominator label; state any cell-count or DNA-contribution interpretation explicitly. |
| `min_probes` | `50` | Positive minimum number of complete probes in each sample. |
| `min_retention` | `0.5` | Minimum retained proportion of the reference, between zero and one. |
| `tol` | `1e-8` | Positive feasibility tolerance; KKT validity uses 1e-6. |
| `max_iter` | `20000` | Positive integer maximum iterations for the projected-gradient fallback. |
| `solver` | `"auto"; "projected_gradient"` | QP with fallback, or direct projected-gradient solution of the same constraints. |
| `ood_cutoff` | `Inf` | Externally calibrated residual-RMSE cutoff; Inf disables OOD rejection. |
| `progress` | `FALSE; TRUE` | Print sample-level progress when TRUE. |

`create_hierarchical_reference(reference, groups, reporting_calibration = NULL, metadata = list())`
requires the base reference and named groups; calibration is optional and metadata is a list.
It returns a MethHierarchicalReference inheriting from MethReference.

`calibrate_hmd_reporting(input, reference, truth, groups = NULL, probability = .95,
specimen = "unspecified", denominator = "within_reference", ...)` requires known
child×sample contribution truth. `probability` must be strictly between zero and one.
Additional options are the HMD solver controls listed above; reporting_calibration,
capability and ood_cutoff cannot be passed during threshold fitting.
The return object contains thresholds, n_null, probability, n_calibration, context,
fit_settings and scope. Cells without usable zero-truth calibration examples have Inf thresholds.

In the generic entry, `engine` is `auto` or `R` for HMD; `cpp` is unavailable.
`coefficient_policy` is `auto` or `raw`; truncate/simplex postprocessing would break
the fixed-parent contract. Use explicit parent_estimates for partial modeled mass.

Troubleshooting: first check named mapping, actual platform and probe coverage.
Inspect numerical_diagnostics for per-sample failures. Missing physical quantities
can coexist with useful model contribution trends. All-unreported gate output
leaves the original estimates intact and transfers mass into unresolved_mass.
Inspect raw allocations and reported sensitivity together rather than calling
an unreported node a true zero. For non-identifiable children, emphasize parent
estimates and the observed uncertainty instead of forcing a fine-cell claim.

## Platform-aware workflows in 0.5.1

### Missing probes and fixed-fit invariance

The ten common-input solvers (`pgnnls`, `pca_pgnnls`, `ols`, `ridge`, `bvls`,
`lasso`, `elastic_net`, `epidish_rpc`, `epidish_cp`, `epidish_cbs`) accept
`na_action = "sample_subspace"` by default. Each sample is fitted on its finite
signature probes, with `min_probes = 50` and `min_retention = 0.5` by default.
Identical masks share calculations. Failed samples remain missing with reasons.
`cohort_complete` uses a cohort-wide intersection and `fail` rejects missing data.
Specialised IDAT, tissue and hierarchical adapters retain their own contracts.

`pca_pgnnls` uses reference-only PCA (`variance_explained = 0.99` and optional
`max_components`). `diagnose_missingness(input, reference, cii_warn_threshold = 4)`
returns `sample_summary`, `cii_matrix` and warning flags. FIR describes geometric
information retention; CII describes cell-specific inverse-information inflation.
The standard-error interpretation assumes an interior full-rank homoscedastic
linear model; inspect observed performance for constrained or robust estimators.

### Executable configuration selection and ensembling

```r
library(EpiDeconvHub)
read_example <- function(name) as.matrix(read.delim(
  system.file("extdata", name, package = "EpiDeconvHub"),
  row.names = 1, check.names = FALSE
))
ref <- create_reference(read_example("example_reference.tsv"), "example", "synthetic")
inp <- read_methylation(read_example("example_beta.tsv"), platform = "unknown")
refs <- list(example = ref)
rec <- recommend_configuration(inp, refs, methods = c("pgnnls", "pca_pgnnls"),
                               tissue = "synthetic", min_probes = 10)
sel <- select_best_configuration(inp, refs, rec, min_probes = 10)
sel$ranking
if (!sel$abstained) {
  ens <- ensemble_admissible_configurations(sel, weighting = "diagnostic_weighted")
  partial <- ensemble_admissible_configurations(sel,
    user_target_cells = rownames(sel$selected_result$estimates)[1:2])
  partial$estimates
}
model <- load_frozen_recommender("configuration")
model$development_datasets
```

The bundled configuration model uses GSE167998, GSE182379, GSE77797, GSE127824
and GSE180970 only. Its reproducible summary table is installed as
`extdata/configuration_development_metrics.tsv`. Supply it as `benchmark_model`
for matching blood references, using the reference IDs in its tables. External
cohorts do not supply ranking labels. The default loader retains the original
method-only model. References and optional algorithms are supplied separately.

`recommend_configuration()` accepts `methods`, `tissue`, `tumour`,
`high_resolution`, `benchmark_model`, `min_probes`, `min_retention`,
`max_condition_number = 2000`, and `match_platform = TRUE`. Known platforms use
matched error priors, with a labelled EPICv1 proxy for EPICv2 when needed; an
unmatched known platform has no error prior. Unknown platforms or explicit
`match_platform = FALSE` can use pooled priors.

`select_best_configuration()` accepts the candidate table as its third argument.
Without one, it builds candidates using `tissue`, `high_resolution`,
`benchmark_model` and `match_platform`. Controls include `calibration_oor` (a list
of independent compatible score vectors keyed by reference ID), `oor_alpha = .01`,
`max_oor_reject_fraction = .25`, `cii_gate = 6`, `tie_band = .05`, and
`min_probe_retention = .5`. Extra arguments go to `deconvolve()`.
It returns `ranking`, `selected_config`, `selected_result`, `all_results` and
`abstained`. Check `abstained` before using the selected fit. Configuration
selection currently requires finite compositions throughout the evaluated cohort;
review and separate failed arrays before applying it to quality-filtered samples.

With `ensemble = TRUE`, selection also returns `ensemble_result` and passes
`user_target_cells` through. The ensemble supports `weighting = "equal"` or
`"diagnostic_weighted"` and `reference_scope = "top_compatible"` or
`"all_eligible"`. Its default weights are proportional to retention times FIR,
divided by residual RMSE times the square root of CII, with numerical floors.
`ensemble_weights` and `constituent_configs` identify contributing fits.
Explicit `target_cells` or `user_target_cells` preserve absolute subset mass;
they must agree if both are supplied. Cell aliases are aligned while requested
output labels are retained. Inspect lineage coverage before aggregating across
reference resolutions. Weights and selection use cohort summaries, so they can
change when samples are added; fixed-reference, fixed-solver subspace fits have
the single-sample invariance property.

### Imputation and residual comparators

`impute_single_sample_reference_knn(input, reference, k = 5L)` returns a
`MethArrayInput`. Missing aligned entries use positively correlated observed
reference probes in the same sample, with a reference-mean fallback. Observed
entries remain unchanged; a sample with no observations remains missing. This
is an OSMI-style comparator rather than execution of the external OSMI package.

`diagnose_oor_comparators(input, result, reference, calibration = NULL)` reports
`observed_probes`, `oor_score`, `cetygo_rmse` and `one_minus_partial_r2` on the same
finite loci. A numeric calibration vector supplies OOR calibration only; a named
list can separately supply all three score distributions. Empirical upper-tail
P values use `(1 + sum(calibration >= score)) / (n + 1)`. The scores implement
reconstruction-error definitions and do not invoke CETYGO or deconvR packages.

### Conformal intervals and EWAS stability

`calibrate_intervals_conformal(boot_cal, truth_cal, conf = .95, cluster_id = NULL,
boot_test = NULL)` uses independent labelled calibration units. `truth_cal` is a
cell-by-sample matrix; participant IDs align to its columns. Keep all visits from
a participant in the same calibration or evaluation split. The returned object
contains `cell_factors`, `global_factor`, `n_calibration_units` and, if requested,
`calibrated_test`. Fewer than 19 independent units at 95% coverage give infinite
factors; closed-composition test bounds are then clipped to [0, 1]. Cell factors
target marginal coverage. The global factor summarizes simultaneous scores but
is not automatically applied to `calibrated_test`.

`evaluate_ewas_missingness_stability(methylation, exposure, base_covariates,
baseline_cell_covariates, alternative_cell_covariates, fdr_level = .05,
familywise_level = .05)` compares fixed outcomes under alternative cellular
adjustments. Outcomes are probe-by-sample; covariates are sample-by-column;
alternatives form a named list. Align every sample explicitly and omit one cell
column for a closed composition to avoid singularity. Only outcome probes finite
in every sample enter the fixed testing universe. Output includes maximum
covariate drift, FDR flip counts and percentages, discovery counts, Bonferroni
Jaccard similarity and maximum P-value change; attributes hold P values and probe
IDs. Flip percentages use all tested probes as denominator. A union-of-discoveries
percentage must be calculated separately if needed. A zero-flip result compares
the supplied covariates; it does not itself prove invariance of an upstream fit.
