# Reproducibility

## Minimal package check

The core package requires only Rcpp and RcppArmadillo. Optional algorithms are
declared in `Suggests` and tests skip cleanly when an upstream package is not
installed.

```r
install.packages(c("Rcpp", "RcppArmadillo", "testthat", "knitr", "rmarkdown"))
```

```sh
R CMD build EpiDeconvHub
R CMD check --no-manual EpiDeconvHub_0.2.0.tar.gz
```

## Frozen full adapter environment

`renv.lock` records the R 4.6.1/Bioconductor 3.23 environment used for the
full local adapter tests. EpiSCORE, MethylResolver, HiBED, HiTIMED and presto
are pinned to exact public GitHub commits because the tested versions are not
all recoverable from the current mainstream repositories.

```r
install.packages("renv")
renv::restore(lockfile = "renv.lock")
```

Restoration requires network access to CRAN, Bioconductor, R-universe and
GitHub. Reference data are deliberately not stored in the package. Their
version, provenance and license must be recorded separately for each analysis.

## Verification status

On the frozen Windows environment, package build, installation, compiled-code
checks, examples, tests and vignette rebuild complete with `Status: OK`.
GitHub Actions checks the hard-dependency core on Windows, macOS and Linux;
optional-adapter integration is a separate, version-pinned validation track.
