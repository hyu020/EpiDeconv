# Local IDAT integration test

The standard package tests contain no patient data. To exercise compressed-IDAT
staging, minfi noob preprocessing and two solvers on a locally authorized EPIC
sample, set:

```text
EPIDECONV_IDAT_TEST_DIR=<directory containing one or more complete IDAT pairs>
EPIDECONV_IDAT_TEST_REFERENCE=<compatible CpG-by-cell TSV reference>
```

Install EpiDeconv and run `Rscript tests/integration/test-idat-local.R`.
No ground-truth outcome is read by this engineering test.
