# Reproducibility

## Core package build and verification

The core package requires `R (>= 4.3.0)`, a C++17 compiler toolchain, `Rcpp`, and
`RcppArmadillo`. Install check and vignette dependencies before building from
source:

```r
install.packages(c("Rcpp", "RcppArmadillo", "testthat", "knitr", "rmarkdown"))
```

```sh
R CMD build EpiDeconv
R CMD check --no-manual EpiDeconv_2.0.0.tar.gz
```

Optional third-party backends and companion packages are declared in `Suggests`;
their integration tests run automatically when the corresponding upstream
packages and reference assets are installed. GitHub Actions runs `R CMD check`
across Windows (`release`), macOS (`release`), Ubuntu (`release`), and Ubuntu
(`devel`).

## Rebuilding the bundled development priors from plain text

`load_frozen_recommender()` loads `inst/extdata/frozen_recommender_model.rds`,
which is deterministically generated from the bundled plain-text development
summary `inst/extdata/configuration_development_metrics.tsv` (180 rows across the
five development cohorts `GSE167998`, `GSE182379`, `GSE77797`, `GSE127824`, and
`GSE180970`):

```r
library(EpiDeconv)
path <- system.file("extdata", "configuration_development_metrics.tsv",
                    package = "EpiDeconv")
rebuilt <- calibrate_configuration_recommender(read.delim(path))
```

Locked external validation cohorts (`GSE110554`, `GSE112618`, `GSE180683`, and
`HCV59`) are excluded from prior calibration and checked by unit tests.
Researchers can also calibrate custom models on their own development datasets
using `calibrate_configuration_recommender()`.

## Optional adapter environment

`renv.lock` records the R 4.6.1 / Bioconductor 3.23 package environment used for
full multi-adapter benchmarking (`EpiSCORE`, `MethylResolver`, `HiBED`,
`HiTIMED`, and Bioconductor reference packages). Restoring the full optional
environment requires network access:

```r
install.packages("renv")
renv::restore(lockfile = "renv.lock")
```

Third-party reference matrices retain their original provider licences. For
reproducible empirical analyses, record the package version (`2.0.0`), reference
identifier and checksum, preprocessing method, detection-P threshold, frozen
policy object (`MethFrozenPolicy`), and random seed.

## Scope of bundled tests and invariance guarantees

The unit-test suite verifies:
- Exact observed-probe subspace optimization, bitmask grouping (`group_masks`),
  and machine-precision equivalence between C++17 and R solvers;
- Strict end-to-end single-sample invariance under `freeze_deconv_policy()` +
  `deconvolve_frozen()`, `"sample_diagnostic"` weighting, and deterministic
  probe-ordered `glmnet` cross-validation folds;
- Preservation of usable cohort samples when individual arrays fail quality
  thresholds during `select_best_configuration()` and
  `ensemble_admissible_configurations()`;
- Exact identity of observed-subspace OOR comparators (`oor_score`,
  `cetygo_rmse`, `one_minus_partial_r2`, `one_minus_r2`), participant-clustered
  conformal intervals (`calibrate_point_intervals_conformal()` and
  `calibrate_intervals_conformal()`), biophysical ploidy conversion
  (`adjust_purity_for_ploidy()` and `adjust_tme_for_ploidy()`), and sample-aligned EWAS stability metrics.
