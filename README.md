# EpiDeconvHub

EpiDeconvHub is an array-only R framework for cell-composition deconvolution of Illumina 450K, EPIC v1 and EPIC v2 DNA methylation data. It combines a C++ constrained solver with adapters for established R methods, reference/platform compatibility checks, evidence-aware routing, out-of-reference diagnostics, marker-set sensitivity intervals and self-contained HTML reports.

The development version separates literature inventory entries, supported
method identifiers, independent backends and methods that are runnable in the
current environment. Use `method_support_summary()` rather than treating every
registered identifier as an implemented algorithm.

## HMD: hierarchical mass-preserving deconvolution

Version 0.3.0 adds HMD as an independent native backend. It fixes parent masses
and solves one global non-negative quadratic program under exact parent constraints.
Raw model contributions, training-threshold reports, physical quantities and
unresolved parent mass are returned separately. Existing methods and the
conditional-beta hierarchical interface remain available.

```r
library(EpiDeconvHub)
read_example <- function(name) as.matrix(read.delim(
  system.file("extdata", name, package = "EpiDeconvHub"),
  row.names = 1, check.names = FALSE
))
X <- read_example("hmd_example_reference.tsv")
beta <- read_example("hmd_example_beta.tsv")
mapping <- read.delim(system.file("extdata", "hmd_example_groups.tsv", package = "EpiDeconvHub"))
reference <- create_hierarchical_reference(
  create_reference(X, "hmd_synthetic_v1", "synthetic"),
  setNames(mapping$parent, mapping$child)
)
fit <- deconvolve(beta, reference, method = "hmd")
fit$parent_estimates
fit$numerical_diagnostics
fit$node_results
```

The example is synthetic and needs no downloaded reference. See the bilingual
guides for a complete twelve-subtype blood workflow using EpiDISH references,
all HMD parameters, reporting calibration, bootstrap and separate output exports.
The installed tutorial is available with `vignette("hmd", package = "EpiDeconvHub")`.

Without matching physical calibration, `estimates` remains a model profile
allocation and `quantitative_estimates` is `NA`. Without reporting thresholds,
all gated mass remains unresolved within its parent; raw allocations remain
available. Mass conservation does not establish zero false positives.

## What it does

- reads beta matrices or paired IDAT files;
- preprocesses IDATs with minfi (`noob`, `funnorm` or raw beta extraction);
- detects array platforms, normalizes EPIC v2 suffixes and deterministically collapses duplicate probe identifiers;
- runs native pGNNLS, ridge and OLS plus optional BVLS, lasso, elastic-net,
  EpiDISH, methylCC, ReFACTor, EpiSCORE, HiTIMED, HiBED and MethylResolver
  adapters;
- keeps reference-free components explicitly unlabelled;
- routes users to context-compatible method/reference combinations and exposes
  the evidence used for ranking;
- reports probe retention, condition number, VIF, residuals, OOR scores and
  marker-set bootstrap intervals;
- creates an auditable HTML QC report.

## HMD: hierarchical mass-preserving deconvolution

Version 0.3.0 adds HMD as an independent native backend. It fixes parent masses
and solves one global non-negative quadratic program under exact parent constraints.
Raw model contributions, training-threshold reports, physical quantities and
unresolved parent mass are returned separately. Existing methods and the
conditional-beta hierarchical interface remain available.

```r
library(EpiDeconvHub)
read_example <- function(name) as.matrix(read.delim(
  system.file("extdata", name, package = "EpiDeconvHub"),
  row.names = 1, check.names = FALSE
))
X <- read_example("hmd_example_reference.tsv")
beta <- read_example("hmd_example_beta.tsv")
mapping <- read.delim(system.file("extdata", "hmd_example_groups.tsv", package = "EpiDeconvHub"))
reference <- create_hierarchical_reference(
  create_reference(X, "hmd_synthetic_v1", "synthetic"),
  setNames(mapping$parent, mapping$child)
)
fit <- deconvolve(beta, reference, method = "hmd")
fit$parent_estimates
fit$numerical_diagnostics
fit$node_results
```

The example is synthetic and needs no downloaded reference. See the bilingual
guides for a complete twelve-subtype blood workflow using EpiDISH references,
all HMD parameters, reporting calibration, bootstrap and separate output exports.
The installed tutorial is available with `vignette("hmd", package = "EpiDeconvHub")`.

Without matching physical calibration, `estimates` remains a model profile
allocation and `quantitative_estimates` is `NA`. Without reporting thresholds,
all gated mass remains unresolved within its parent; raw allocations remain
available. Mass conservation does not establish zero false positives.

## What it does not do

EpiDeconvHub does not process bisulfite-sequencing reads, deconvolve transcriptomes, infer spatial composition or provide a clinical diagnostic. A fitted fraction is not considered valid merely because a solver converged: tissue/reference compatibility and OOR diagnostics must also be reviewed.

## Installation

```r
install.packages("EpiDeconvHub_0.3.0.tar.gz", repos = NULL, type = "source")
```

Or install the current GitHub version:

```r
remotes::install_github(
  "hyu020/EpiDeconvHub",
  ref = "v0.3.0"
)
```

Windows source installation requires the Rtools toolchain matching the installed R version. Optional upstream packages must be installed separately. EpiDeconvHub is GPL-3 licensed; restricted reference resources are not redistributed and third-party dependencies retain their own licences.

## Step-by-step user guides

- [中文版：EpiDeconvHub 用户逐步指南](docs/USER_GUIDE_ZH.md)
- [English: EpiDeconvHub Step-by-Step User Guide](docs/USER_GUIDE_EN.md)

## Minimal matrix workflow

```r
library(EpiDeconvHub)

reference_matrix <- as.matrix(read.delim(
  system.file("extdata", "example_reference.tsv", package = "EpiDeconvHub"),
  row.names = 1, check.names = FALSE
))
beta_matrix <- as.matrix(read.delim(
  system.file("extdata", "example_beta.tsv", package = "EpiDeconvHub"),
  row.names = 1, check.names = FALSE
))
input <- read_methylation(beta_matrix, platform = "unknown")
reference <- create_reference(reference_matrix,
                              id = "my_reference",
                              tissue = "adult blood",
                              platform = "unknown")

check_compatibility(input, reference)
recommend_deconvolution(
  input, tissue = "adult blood", reference = reference,
  benchmark_model = load_frozen_recommender()
)

fits <- deconvolve_many(input, reference,
                        methods = c("pgnnls", "ridge"), min_probes = 10)
select_best_result(fits)

fit <- fits$pgnnls
diagnose_oor(input, fit, reference)
uncertainty <- bootstrap_deconvolution(input, reference, n_boot = 200,
                                       min_probes = 10)
write_qc_report(fit, reference, "deconvolution_QC.html", input = input)
```

## IDAT workflow

```r
rg <- read_idat("path/to/idat_directory")
preprocessed <- preprocess_idat(rg, method = "noob")
fit <- deconvolve(preprocessed$input, reference, method = "pgnnls")

# Or use the one-call wrapper:
fit <- deconvolve_idat("path/to/idat_directory", reference,
                       preprocessing = "noob", methods = "pgnnls")
```

`read_idat()` can stage `.idat.gz` pairs automatically. Keep the returned preprocessing and detection-P audit artifacts with the final analysis.

## Optional tissue-specific adapters

```r
deconvolve_hitimed(beta_matrix, tumour_type = "BRCA")
deconvolve_episcore(beta_matrix, episcore_reference, array_type = "850k")
deconvolve_hibed(beta_matrix)
deconvolve_methylresolver(beta_matrix, reference_matrix)
deconvolve_methylcc(rg_channel_set)
estimate_refactor(beta_matrix, k = 5)
```

Availability depends on installed upstream packages and, for some reference libraries, separate licensing. Use `list_methods()` to inspect implementation, support level, dependency and runnable status, and `method_support_summary()` for non-duplicated counts.

## Reproducibility

The package includes self-contained examples and documented reference-resource
workflows. Raw GEO/TCGA data and patient-level clinical matrices are not bundled.
For each analysis, retain the reference version, source accession, preprocessing,
sample inclusion rules, key parameters and random seeds alongside the results.

The current probe bootstrap measures sensitivity to the selected marker set.
It showed undercoverage in the v0.1.1 simulation study and must not be
interpreted as a calibrated frequentist confidence interval without external
calibration.
