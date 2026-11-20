# Optional legacy extension adapters. The implementation is distributed separately.
.hmd_weights <- function(...) {
  pkg <- "EpiDeconvHMD"
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("Install the separate EpiDeconvHMD extension.", call. = FALSE)
  utils::getFromNamespace(".hmd_weights", pkg)(...)
}
.legacy_hmd_call <- function(name, args) {
  pkg <- "EpiDeconvHMD"
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("Install the separate EpiDeconvHMD extension to use this legacy adapter.", call. = FALSE)
  do.call(getExportedValue(pkg, name), args)
}

create_hierarchical_reference <- function (reference, groups, reporting_calibration = NULL, metadata = list())   {
  mc <- match.call(expand.dots = TRUE)
  values <- lapply(as.list(mc)[-1L], eval, envir = parent.frame())
  .legacy_hmd_call("create_hierarchical_reference", values)
}

deconvolve_hmd <- function (input, reference, groups = NULL, parent_strategy = c("child_cone",      "centroid"), parent_estimates = NULL, weights = NULL, lambda = 0,      reporting_calibration = NULL, capability = NULL, specimen = "unspecified",      denominator = "within_reference", min_probes = 50L, min_retention = 0.5,      tol = 1e-08, max_iter = 20000L, solver = c("auto", "projected_gradient"),      ood_cutoff = Inf, progress = FALSE)   {
  mc <- match.call(expand.dots = TRUE)
  values <- lapply(as.list(mc)[-1L], eval, envir = parent.frame())
  .legacy_hmd_call("deconvolve_hmd", values)
}

calibrate_hmd_reporting <- function (input, reference, truth, groups = NULL, probability = 0.95,      specimen = "unspecified", denominator = "within_reference",      ...)   {
  mc <- match.call(expand.dots = TRUE)
  values <- lapply(as.list(mc)[-1L], eval, envir = parent.frame())
  .legacy_hmd_call("calibrate_hmd_reporting", values)
}

