# EpiDeconvHub

EpiDeconvHub is an array-only R framework for cell-composition deconvolution of Illumina 450K, EPIC v1 and EPIC v2 DNA methylation data. It combines a fast C++ constrained solver with adapters for established R methods, reference/platform compatibility checks, benchmark-informed recommendations, out-of-reference diagnostics, bootstrap intervals and self-contained HTML reports.

## What it does

- reads beta matrices or paired IDAT files;
- preprocesses IDATs with minfi (`noob`, `funnorm` or raw beta extraction);
- detects array platforms, normalizes EPIC v2 suffixes and deterministically collapses duplicate probe identifiers;
- runs native pGNNLS, ridge and OLS plus available EpiDISH, methylCC, ReFACTor, EpiSCORE, HiTIMED, HiBED and MethylResolver adapters;
- keeps reference-free components explicitly unlabelled;
- recommends context-appropriate method/reference combinations;
- reports probe retention, condition number, VIF, residuals, OOR scores and bootstrap intervals;
- creates an auditable HTML QC report.

## What it does not do

EpiDeconvHub does not process bisulfite-sequencing reads, deconvolve transcriptomes, infer spatial composition or provide a clinical diagnostic. A fitted fraction is not considered valid merely because a solver converged: tissue/reference compatibility and OOR diagnostics must also be reviewed.

## Installation

```r
install.packages("EpiDeconvHub_0.1.1.tar.gz", repos = NULL, type = "source")
```

Or install the current GitHub version:

```r
remotes::install_github("hyu020/EpiDeconvHub")
```

Windows source installation requires the Rtools toolchain matching the installed R version. Optional upstream packages must be installed separately. EpiDeconvHub is GPL-3 licensed; restricted reference resources are not redistributed and third-party dependencies retain their own licences.

## Minimal matrix workflow

```r
library(EpiDeconvHub)

input <- read_methylation(beta_matrix, platform = "EPICv1")
reference <- create_reference(reference_matrix,
                              id = "my_reference",
                              tissue = "adult blood",
                              platform = c("450K", "EPICv1"))

check_compatibility(input, reference)
recommend_deconvolution(input, tissue = "adult blood", reference = reference)

fits <- deconvolve_many(input, reference,
                        methods = c("pgnnls", "epidish_rpc", "epidish_cbs"))
select_best_result(fits)

fit <- fits$pgnnls
diagnose_oor(input, fit, reference)
uncertainty <- bootstrap_deconvolution(input, reference, n_boot = 200)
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

Availability depends on installed upstream packages and, for some reference libraries, separate licensing. Use `list_methods()` to inspect implementation, dependency and runnable status.

## Reproducibility

The accompanying project archive contains frozen algorithm/reference registries, RAW and processed benchmark scripts, gold-standard metrics, TCGA validation summaries, simulation stress tests, paper figures/tables and package-check logs. Raw GEO/TCGA data are intentionally not bundled.
