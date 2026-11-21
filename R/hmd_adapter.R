# Optional companion extension adapters for EpiDeconvHMD.

.hmd_weights <- function(...) {
  pkg <- "EpiDeconvHMD"
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Install the optional companion package 'EpiDeconvHMD' to use HMD workflows.",
         call. = FALSE)
  }
  utils::getFromNamespace(".hmd_weights", pkg)(...)
}

.hmd_extension_call <- function(name, args) {
  pkg <- "EpiDeconvHMD"
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Install the optional companion package 'EpiDeconvHMD' to use ", name, "().",
         call. = FALSE)
  }
  do.call(getExportedValue(pkg, name), args)
}

#' Create a hierarchical reference through the companion EpiDeconvHMD package
#'
#' Compatibility adapter delegating fixed-parent hierarchical reference
#' construction to the optional `EpiDeconvHMD` extension package.
#'
#' @param reference A `MethReference` created by [create_reference()].
#' @param groups Named child-to-parent mapping vector matching reference columns.
#' @param reporting_calibration Optional reporting threshold calibration object.
#' @param metadata Optional metadata list.
#' @return A `MethHierarchicalReference` object produced by `EpiDeconvHMD`.
#' @examples
#' if (requireNamespace("EpiDeconvHMD", quietly = TRUE)) {
#'   A <- matrix(runif(120), nrow = 60, ncol = 2,
#'               dimnames = list(paste0("cg", seq_len(60)), c("Bnv", "Bmem")))
#'   ref <- create_reference(A, id = "toy_hmd", tissue = "synthetic")
#'   create_hierarchical_reference(ref, groups = c(Bnv = "Bcell", Bmem = "Bcell"))
#' }
#' @export
create_hierarchical_reference <- function(reference, groups,
                                          reporting_calibration = NULL,
                                          metadata = list()) {
  mc <- match.call(expand.dots = TRUE)
  values <- lapply(as.list(mc)[-1L], eval, envir = parent.frame())
  .hmd_extension_call("create_hierarchical_reference", values)
}

#' Hierarchical mass-preserving deconvolution adapter (`EpiDeconvHMD`)
#'
#' Compatibility adapter delegating fixed-parent quadratic-programming
#' deconvolution to the optional companion package `EpiDeconvHMD`. For two-stage
#' conditional compartment reconstruction in core `EpiDeconvHub`, see
#' [hierarchical_deconvolution()].
#'
#' @param input A `MethArrayInput` or CpG-by-sample beta matrix.
#' @param reference A `MethReference` or `MethHierarchicalReference`.
#' @param groups Named child-to-parent mapping; defaults to `reference$groups`.
#' @param parent_strategy Stage-1 parent strategy (`"child_cone"` or `"centroid"`).
#' @param parent_estimates Optional named parent-by-sample matrix of fixed masses.
#' @param weights Optional non-negative probe weights.
#' @param lambda Non-negative Stage-2 ridge stabilization coefficient.
#' @param reporting_calibration Optional calibration from [calibrate_hmd_reporting()].
#' @param capability Optional physical calibration capability table.
#' @param specimen Specimen label used for calibration matching.
#' @param denominator Denominator label (default `"within_reference"`).
#' @param min_probes Minimum observed probes per sample (default `50L`).
#' @param min_retention Minimum reference probe retention per sample (default `0.5`).
#' @param tol Numerical feasibility tolerance (default `1e-8`).
#' @param max_iter Maximum solver iterations (default `20000L`).
#' @param solver Solver mode (`"auto"` or `"projected_gradient"`).
#' @param ood_cutoff Optional residual-RMSE abstention cutoff (default `Inf`).
#' @param progress Logical; print per-sample progress when `TRUE`.
#' @return A `MethDeconvResult` returned by `EpiDeconvHMD`.
#' @examples
#' if (requireNamespace("EpiDeconvHMD", quietly = TRUE)) {
#'   A <- matrix(runif(180), nrow = 60, ncol = 3,
#'               dimnames = list(paste0("cg", seq_len(60)), c("Bnv", "Bmem", "Mono")))
#'   ref <- create_reference(A, id = "toy_hmd", tissue = "synthetic")
#'   href <- create_hierarchical_reference(ref, c(Bnv = "B", Bmem = "B", Mono = "M"))
#'   deconvolve_hmd(A[, 1, drop = FALSE], href)
#' }
#' @export
deconvolve_hmd <- function(
    input, reference, groups = NULL,
    parent_strategy = c("child_cone", "centroid"),
    parent_estimates = NULL, weights = NULL, lambda = 0,
    reporting_calibration = NULL, capability = NULL,
    specimen = "unspecified", denominator = "within_reference",
    min_probes = 50L, min_retention = 0.5,
    tol = 1e-08, max_iter = 20000L,
    solver = c("auto", "projected_gradient"),
    ood_cutoff = Inf, progress = FALSE) {
  mc <- match.call(expand.dots = TRUE)
  values <- lapply(as.list(mc)[-1L], eval, envir = parent.frame())
  .hmd_extension_call("deconvolve_hmd", values)
}

#' Calibrate HMD reporting thresholds through `EpiDeconvHMD`
#'
#' Compatibility adapter delegating reporting-limit calibration to the optional
#' companion package `EpiDeconvHMD`.
#'
#' @param input Calibration `MethArrayInput` or beta matrix.
#' @param reference `MethReference` or `MethHierarchicalReference`.
#' @param truth Known cell-by-sample matrix on calibration samples.
#' @param groups Optional child-to-parent mapping vector.
#' @param probability Nominal reporting probability in `(0, 1)` (default `0.95`).
#' @param specimen Specimen label.
#' @param denominator Denominator label (default `"within_reference"`).
#' @param ... Additional arguments passed to `EpiDeconvHMD::calibrate_hmd_reporting()`.
#' @return Reporting calibration object produced by `EpiDeconvHMD`.
#' @export
calibrate_hmd_reporting <- function(
    input, reference, truth, groups = NULL, probability = 0.95,
    specimen = "unspecified", denominator = "within_reference", ...) {
  mc <- match.call(expand.dots = TRUE)
  values <- lapply(as.list(mc)[-1L], eval, envir = parent.frame())
  .hmd_extension_call("calibrate_hmd_reporting", values)
}
