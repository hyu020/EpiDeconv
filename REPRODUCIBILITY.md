# Reproducibility

## Core package checks

The core package requires Rcpp, RcppArmadillo, nnls and quadprog. Install test
and vignette dependencies before building:

```r
install.packages(c("Rcpp", "RcppArmadillo", "nnls", "quadprog", "testthat", "knitr", "rmarkdown"))
```

```sh
R CMD build EpiDeconvHub
R CMD check --no-manual EpiDeconvHub_0.5.2.tar.gz
```

Optional algorithms are declared in `Suggests`. Their integration tests require
the upstream packages and compatible reference resources. GitHub Actions defines
checks on Windows, macOS and Ubuntu, including development R on Ubuntu. Consult
the run for the exact commit to distinguish configured jobs from completed checks.

## Development configuration priors

`load_frozen_recommender("configuration")` reads the platform-stratified model.
Rebuild its lookup tables from the installed summary data:

```r
library(EpiDeconvHub)
path <- system.file("extdata", "configuration_development_metrics.tsv", package = "EpiDeconvHub")
model <- calibrate_configuration_recommender(read.delim(path))
```

Only GSE167998, GSE182379, GSE77797, GSE127824 and GSE180970 contribute.
No external validation truth contributes to rankings or ensemble weights.
`inst/extdata/configuration_README.txt` describes the summary's scope.
The original method-only model remains available through the default loader.

## Optional adapter environment

`renv.lock` records the R 4.6.1/Bioconductor 3.23 environment used for full adapter
testing. EpiSCORE, MethylResolver, HiBED, HiTIMED and presto are pinned to public
GitHub commits. Restoring this environment requires network access:

```r
install.packages("renv")
renv::restore(lockfile = "renv.lock")
```

Reference data are supplied separately under their providers' licences. Record
the source version, sample inclusion, preprocessing, reference and mask versions,
key parameters, seed and package version with each analysis.

## Numerical scope

The tests cover observed-subspace solver invariance, platform matching,
development-only calibration, partial-taxonomy mass preservation, residual
comparators, EWAS stability and compatibility with the separate legacy extension. The bundled
examples are synthetic and do not establish biological accuracy in a new cohort.

For fixed reference and solver settings, observed-subspace fitting is independent
of unrelated samples. Configuration rankings and ensemble weights use cohort
summaries and may change with sample membership. Probe bootstrap measures marker
sensitivity; independent labelled calibration is required for empirical coverage
claims. Keep repeated measurements from a participant in the same split.


## Article reproduction

The package release contains software examples and development summaries, not
the article's complete analytical collection. The study Source Data, benchmark
scripts and figure sources must be deposited as a separate versioned companion
archive and linked here before submission. Study-level reproduction is pending
until that archive is accessible. Package CI checks hard dependencies; optional
adapters and protected reference resources require separate integration checks.

The original method-only prior is retained for compatibility. Its historical
45-row training input is not included in this release; use the reproducible
configuration prior for the article workflows. No external evaluation outcomes
may be used to choose revised ranking rules or ensemble parameters.
