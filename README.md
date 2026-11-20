# EpiDeconvHub

EpiDeconvHub estimates cell composition from Illumina 450K, EPICv1 and EPICv2
DNA methylation arrays. It combines observed-probe subspace fitting, compatible
reference and solver selection, missingness diagnostics, empirical reference
mismatch assessment and calibrated interval workflows in an R/C++17 package.

Version **0.5.2** includes the methods described in the accompanying article.
There are 18 supported independent backends, including optional adapters; the
number available in an installation depends on its dependencies and resources.
Use `method_support_summary()` to distinguish independent backends, aliases,
literature entries and methods runnable in your environment.

## Installation

```r
install.packages("remotes")
remotes::install_github("hyu020/EpiDeconvHub", ref = "v0.5.2")
```

Or install the source archive from the matching GitHub release:

```r
install.packages("EpiDeconvHub_0.5.2.tar.gz", repos = NULL, type = "source")
```

R >= 4.3 and a C++17 toolchain are required. On Windows, install the Rtools
version matching your R installation. Optional upstream packages and reference
matrices are installed separately and retain their original licences. The
package does not redistribute the article's full collection of reference assets.

## Fit a beta matrix

The bundled synthetic example runs without downloading study data:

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
```

For ten common-input solvers, `sample_subspace` fits each sample using its own
observed probes. Adding unrelated samples therefore preserves the existing
sample's fit. `cohort_complete` instead uses the cohort-wide complete-probe
intersection; `fail` rejects missing aligned measurements. Samples below the
coverage thresholds retain missing estimates and recorded failure reasons.

Native `pca_pgnnls` learns its projection from the reference alone. FIR and CII
describe information loss under a regularized linear reference model; their
values help identify weakly resolved cell types.

## Select a reference and solver

```r
references <- list(example = reference)
candidates <- recommend_configuration(
  input, references, methods = c("pgnnls", "pca_pgnnls"),
  tissue = "synthetic", min_probes = 10, match_platform = TRUE
)
selection <- select_best_configuration(input, references, candidates,
                                        min_probes = 10)
selection$ranking
if (!selection$abstained) {
  ensemble <- ensemble_admissible_configurations(selection)
  ensemble$estimates
}
```

For the study's blood contexts, load the platform-stratified development model
with `load_frozen_recommender("configuration")` and pass it as `benchmark_model`
to `recommend_configuration()`. It uses five development cohorts only. EPICv2
requests can use an explicitly labelled EPICv1 prior; a known platform without
a matched prior uses diagnostic ranking. `load_frozen_recommender()` retains the
original method-only model for compatibility.

Selection and ensemble weights use cohort summaries of outcome-blind
diagnostics. Their rankings and weights can change with cohort composition;
the single-sample invariance property applies to fixed reference/solver fits.
For a partial cell taxonomy, pass `user_target_cells` to the ensemble to preserve
absolute subset mass. Selection can abstain when all candidates fail its
compatibility, convergence, composition or calibrated mismatch criteria.

## IDATs, uncertainty and additional methods

```r
# Requires minfi and the appropriate array annotation packages:
# rg <- read_idat("data/idat")
# processed <- preprocess_idat(rg, method = "noob")
# fit <- deconvolve(processed$input, reference, method = "pgnnls")
```

`impute_single_sample_reference_knn()` is a reference-based single-sample
comparator inspired by co-methylation imputation. `diagnose_oor_comparators()`
evaluates three residual scores on the same observed probes.
`evaluate_ewas_missingness_stability()` compares discoveries over a fixed outcome
universe. These functions do not call the standalone OSMI, CETYGO or deconvR packages.

Probe bootstrap intervals measure marker-set sensitivity. Use independent,
labelled calibration samples with `calibrate_intervals_conformal()` for empirical
coverage assessment, keeping every participant's visits in the same split.
Small calibration sets may yield uninformative bounds. Reference mismatch scores
require compatible in-reference calibration to produce empirical P values.

Specialised interfaces include offline Houseman/IDOL, EpiDISH, methylCC,
EpiSCORE, HiTIMED, HiBED, MethylResolver, ReFACTor and hierarchical
deconvolution through the separate optional EpiDeconvHMD extension. See the guides for their input requirements.

## Documentation and reproducibility

- [English user guide](https://github.com/hyu020/EpiDeconvHub/blob/v0.5.2/docs/USER_GUIDE_EN.md)
- [中文用户指南](https://github.com/hyu020/EpiDeconvHub/blob/v0.5.2/docs/USER_GUIDE_ZH.md)
- [Reproducibility and package checks](REPRODUCIBILITY.md)
- [Release history](NEWS.md)

```r
vignette("getting-started", package = "EpiDeconvHub")
vignette("missingness-and-configuration", package = "EpiDeconvHub")
citation("EpiDeconvHub")
```

Study matrices and patient-level clinical data are not bundled. For each analysis,
record the source and reference versions, preprocessing, included samples, key
parameters, seed and package version. EpiDeconvHub is licensed under GPL-3.

For confidential peer-review access and matching software archives, see [reviewer access](https://github.com/hyu020/EpiDeconvHub/blob/v0.5.2/REVIEWER_ACCESS.md).
