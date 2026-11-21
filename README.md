# EpiDeconvHub

EpiDeconvHub estimates cell-type composition from Illumina 450K, EPICv1, and
EPICv2 DNA methylation microarrays. It combines compiled C++17 observed-probe
subspace optimization, subspace Fisher information and empirical reference
mismatch diagnostics, platform-matched configuration selection and admissible
ensembling, strict end-to-end sample-invariant frozen deployment,
participant-clustered conformal intervals, and tumour ploidy stoichiometry in a
unified R/C++17 framework.

Version **0.6.0** implements the complete methodology described in the
accompanying study. There are 18 supported independent backends, including
optional third-party and companion adapters; the subset runnable in a local R
session depends on installed optional packages and reference resources. Use
`method_support_summary()` to inspect registered identifiers, independent
backends, aliases, literature entries, and locally runnable methods.

## Installation

```r
install.packages("remotes")
remotes::install_github("hyu020/EpiDeconvHub", ref = "v0.6.0")
```

Or install from the versioned source archive:

```r
install.packages("EpiDeconvHub_0.6.0.tar.gz", repos = NULL, type = "source")
```

R >= 4.3.0 and a C++17 compiler toolchain are required (on Windows, install the
matching Rtools release). Optional upstream packages and third-party reference
matrices are installed separately under their providers' licences.

## Quick start: observed-subspace deconvolution and diagnostics

The bundled synthetic fixture runs without external downloads:

```r
library(EpiDeconvHub)
read_example <- function(name) as.matrix(read.delim(
  system.file("extdata", name, package = "EpiDeconvHub"),
  row.names = 1, check.names = FALSE
))

reference <- create_reference(read_example("example_reference.tsv"),
                              id = "example", tissue = "synthetic")
beta <- read_example("example_beta.tsv")
input <- read_methylation(beta, platform = "unknown")

fit <- deconvolve(input, reference, method = "pgnnls", min_probes = 10,
                  na_action = "sample_subspace")
fit$estimates
diagnose_missingness(input, reference)$sample_summary
diagnose_oor(input, fit, reference)
diagnose_oor_comparators(input, fit, reference)
```

Across the ten common-input solvers, `na_action = "sample_subspace"` fits each
array on its own finite aligned probes via byte-packed observation bitmasks
without probe imputation or cohort-wide complete-case deletion. Samples below
`min_probes` or `min_retention` retain `NA` estimates and explicit status
records without invalidating usable arrays.

## Platform-matched selection and end-to-end frozen deployment

```r
references <- list(example = reference)
candidates <- recommend_configuration(
  input, references, methods = c("pgnnls", "pca_pgnnls"),
  tissue = "synthetic", min_probes = 10, match_platform = TRUE
)
selection <- select_best_configuration(
  input, references, candidates, min_probes = 10
)
if (!selection$abstained) {
  ensemble <- ensemble_admissible_configurations(
    selection, weighting = "sample_diagnostic"
  )
  policy <- freeze_deconv_policy(
    selection, references = references, weights = "sample_diagnostic",
    min_probes = 10
  )
  deployed <- deconvolve_frozen(input, policy)
  deployed$estimates
}
```

- `load_frozen_recommender()` loads the platform-stratified development model
  rebuilt deterministically from `inst/extdata/configuration_development_metrics.tsv`
  (five development cohorts only; EPICv2 requests can use an explicitly labelled
  EPICv1 proxy).
- While cohort-level selection (`select_best_configuration()`) summarizes
  diagnostics across a batch, locking a policy with `freeze_deconv_policy()` and
  evaluating new arrays via `deconvolve_frozen()` guarantees **strict end-to-end
  single-sample invariance** regardless of batch size, sample order, or failed
  arrays.

## Conformal uncertainty, tumour ploidy stoichiometry, and EWAS stability

- `calibrate_point_intervals_conformal()` builds zero-bootstrap
  participant-clustered split-conformal intervals (unscaled residual or
  `sqrt(CII)`-scaled) directly from labelled calibration point estimates, while
  `calibrate_intervals_conformal()` calibrates probe-bootstrap intervals. Small
  calibration sets automatically abstain to `[0, 1]` when the finite-sample rank
  exceeds available units.
- `adjust_purity_for_ploidy()` applies the exact zero-parameter biophysical
  DNA-mass stoichiometry conversion between diploid-referenced cell-count purity
  and DNA methylation fraction under tumour aneuploidy.
- `impute_single_sample_reference_knn()` provides a single-sample
  reference-correlation baseline, and `evaluate_ewas_missingness_stability()`
  quantifies covariate drift and discovery-status flips (`fdr_gained`,
  `fdr_lost`) across fixed EWAS probe universes.
- Specialised adapters expose offline-safe Houseman/IDOL (`FlowSorted.Blood.EPIC`),
  `EpiDISH`, `methylCC`, `EpiSCORE`, `HiTIMED`, `HiBED`, `MethylResolver`,
  `ReFACTor` (`TCA`), and fixed-parent hierarchical deconvolution through the
  optional companion package `EpiDeconvHMD`.

## Documentation and reproducibility

- [English user guide](docs/USER_GUIDE_EN.md)
- [中文用户指南](docs/USER_GUIDE_ZH.md)
- [Numerical methods and diagnostics](docs/NUMERICAL_METHODS.md)
- [Reproducibility and package checks](REPRODUCIBILITY.md)
- [Release history](NEWS.md)
- [Peer-review access](REVIEWER_ACCESS.md)

```r
vignette("getting-started", package = "EpiDeconvHub")
vignette("missingness-and-configuration", package = "EpiDeconvHub")
citation("EpiDeconvHub")
```

Patient-level clinical data and third-party restricted reference matrices are not
redistributed inside the package. EpiDeconvHub is licensed under GPL-3.
