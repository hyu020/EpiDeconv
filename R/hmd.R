#' Hierarchical mass-preserving methylation deconvolution
#'
#' Stage 1 fixes parent masses. Stage 2 solves one global non-negative
#' quadratic program subject to those masses. Weights apply to Stage 2 only.
#' Raw allocations, reporting gates and physical quantitative values are distinct.
#' @param input A MethArrayInput or CpG-by-sample beta matrix.
#' @param reference A MethReference or MethHierarchicalReference.
#' @param groups Named child-to-parent mapping; defaults to reference$groups.
#' @param parent_strategy Stage 1 strategy: `child_cone` (normalized child NNLS
#'   aggregated to parents) or `centroid` (parent-centroid constrained fit).
#' @param parent_estimates Optional named parent-by-sample matrix. Its values
#'   must be non-negative and each column sum at most one. Supplied masses are
#'   preserved, including a total below one; Stage 1 is then bypassed.
#' @param weights Optional non-negative probe weights, either a named vector
#'   or probe-by-sample matrix. Unnamed rows must match the reference.
#' @param lambda Non-negative Stage 2 ridge coefficient after Gram scaling.
#'   The numerical floor is 1e-10.
#' @param reporting_calibration Calibration from [calibrate_hmd_reporting()].
#'   `NULL` uses reference$reporting_calibration; `FALSE` disables report gating.
#'   Without calibration all model mass remains unreported in the gate ledger.
#' @param capability Optional data frame describing physical calibration. See
#'   the HMD vignette for required fields and exact context matching.
#' @param specimen One specimen label used for calibration matching.
#' @param denominator One denominator label, default `within_reference`.
#' @param min_probes Minimum complete probes per sample, default 50.
#' @param min_retention Minimum reference-probe retention per sample, default .5.
#' @param tol Non-negative feasibility tolerance, default 1e-8 (strictly positive).
#' @param max_iter Maximum projected-gradient iterations, default 20000.
#' @param solver `auto` uses quadprog with a projected-gradient fallback;
#'   `projected_gradient` directly uses the same constrained fallback problem.
#' @param ood_cutoff Externally calibrated residual-RMSE cutoff. Default `Inf`
#'   performs no OOD abstention and implies no calibrated OOD claim.
#' @param progress Logical; print sample progress when TRUE.
#' @return A MethDeconvResult with raw estimates, parent estimates, reported
#'   contributions, quantitative estimates, two unresolved-mass ledgers,
#'   node_results and numerical_diagnostics. Raw estimates are model profile
#'   contributions, not automatically physically validated cell-count fractions.
#' @export
deconvolve_hmd <- function(input, reference, groups = NULL,
                            parent_strategy = c("child_cone", "centroid"),
                            parent_estimates = NULL, weights = NULL, lambda = 0,
                            reporting_calibration = NULL, capability = NULL,
                            specimen = "unspecified", denominator = "within_reference",
                            min_probes = 50L, min_retention = .5, tol = 1e-8,
                            max_iter = 20000L, solver = c("auto", "projected_gradient"),
                            ood_cutoff = Inf, progress = FALSE) {
  if (!inherits(reference, "MethReference")) stop("reference must be a MethReference.", call. = FALSE)
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  parent_strategy <- match.arg(parent_strategy)
  solver <- match.arg(solver)
  groups <- .hmd_groups(groups %||% reference$groups, colnames(reference$matrix))
  if (length(lambda) != 1L || !is.finite(lambda) || lambda < 0 ||
      length(tol) != 1L || !is.finite(tol) || tol <= 0 ||
      length(max_iter) != 1L || !is.finite(max_iter) || max_iter < 1 || max_iter != as.integer(max_iter)) {
    stop("lambda must be non-negative, tol positive, and max_iter a positive integer.", call. = FALSE)
  }
  if (length(ood_cutoff) != 1L || is.na(ood_cutoff) || ood_cutoff < 0) stop("ood_cutoff must be non-negative.", call. = FALSE)
  if (!is.logical(progress) || length(progress) != 1L || is.na(progress)) stop("progress must be TRUE or FALSE.", call. = FALSE)
  for (label in list(specimen, denominator)) {
    if (!is.character(label) || length(label) != 1L || is.na(label) || !nzchar(label)) stop("specimen and denominator must be single non-empty labels.", call. = FALSE)
  }
  compatibility <- check_compatibility(input, reference, min_probes, min_retention)
  if (!compatibility$platform_ok) stop("Input platform is incompatible with the reference.", call. = FALSE)
  probes <- compatibility$common_probes
  A <- reference$matrix[probes, , drop = FALSE]
  complete <- rowSums(is.finite(A)) == ncol(A)
  probes <- probes[complete]
  A <- A[complete, , drop = FALSE]
  B <- input$beta[probes, , drop = FALSE]
  samples <- colnames(B)
  parents <- unique(unname(groups))
  weights <- .hmd_weights(weights, reference, probes, samples)
  supplied <- !is.null(parent_estimates)
  if (supplied) {
    parent_estimates <- as.matrix(parent_estimates)
    if (!is.numeric(parent_estimates) || !setequal(rownames(parent_estimates), parents) ||
        !setequal(colnames(parent_estimates), samples) || anyDuplicated(rownames(parent_estimates)) ||
        anyDuplicated(colnames(parent_estimates)) || any(!is.finite(parent_estimates)) ||
        any(parent_estimates < 0) || any(colSums(parent_estimates) > 1 + tol)) {
      stop("parent_estimates must uniquely name all parents and samples, with finite non-negative masses summing to at most one.", call. = FALSE)
    }
    parent_estimates <- parent_estimates[parents, samples, drop = FALSE]
  }
  estimates <- matrix(NA_real_, ncol(A), ncol(B), dimnames = list(colnames(A), samples))
  pp <- matrix(NA_real_, length(parents), ncol(B), dimnames = list(parents, samples))
  residual <- stats::setNames(rep(NA_real_, ncol(B)), samples)
  coverage <- residual
  diagnostics <- convergence <- vector("list", ncol(B))
  start <- proc.time()[[3L]]
  for (j in seq_len(ncol(B))) {
    ok <- is.finite(B[, j])
    coverage[j] <- sum(ok) / nrow(reference$matrix)
    failure <- list(solver = "not_run", mass_error = NA_real_,
                    nonnegative_error = NA_real_, KKT_relative = NA_real_,
                    ridge = max(lambda, 1e-10), iterations = 0L, status = "INSUFFICIENT_PROBES")
    fit <- if (sum(ok) < min_probes || coverage[j] < min_retention) NULL else tryCatch({
      X <- A[ok, , drop = FALSE]
      y <- B[ok, j]
      p <- if (supplied) parent_estimates[, j] else .hmd_parent(X, y, groups, parent_strategy)
      w <- if (is.null(weights)) NULL else if (is.matrix(weights)) weights[ok, j] else weights[ok]
      ans <- .hmd_fixed_qp(X, y, groups, p, w, lambda, tol, as.integer(max_iter), solver)
      ans$parent <- p
      ans$residual <- sqrt(mean((as.vector(X %*% ans$estimate) - y)^2))
      ans
    }, error = function(e) {
      failure$status <<- "SOLVER_ERROR"
      failure$error <<- conditionMessage(e)
      NULL
    })
    if (!is.null(fit)) {
      estimates[, j] <- fit$estimate
      pp[, j] <- fit$parent
      residual[j] <- fit$residual
      failure <- fit$diagnostic
    }
    diagnostics[[j]] <- data.frame(sample = samples[j], failure, check.names = FALSE)
    convergence[[j]] <- list(converged = failure$status %in% c("VALID", "ZERO_MODELED_MASS"),
                             iterations = failure$iterations, engine = failure$solver,
                             projected_gradient = failure$KKT_relative, reason = failure$status)
    if (progress && (j == ncol(B) || j %% max(1L, ceiling(ncol(B) / 20)) == 0L)) {
      message(sprintf("HMD: %d/%d samples (%.1f%%)", j, ncol(B), 100 * j / ncol(B)))
    }
  }
  names(convergence) <- samples
  numeric_fields <- c("sample", "solver", "mass_error", "nonnegative_error", "KKT_relative", "ridge", "iterations", "status")
  numerical <- do.call(rbind, lapply(diagnostics, function(x) x[, numeric_fields, drop = FALSE]))
  numeric_error <- vapply(diagnostics, function(x) if ("error" %in% names(x)) x$error else "", character(1))
  numerical$error <- numeric_error
  result <- structure(list(estimates = estimates, raw_estimates = estimates,
    method = "hmd", reference_id = reference$id, platform = input$platform,
    common_probes = probes, probe_retention = length(probes) / nrow(reference$matrix),
    sample_probe_retention = coverage, residual_rmse = residual,
    convergence = convergence, runtime_seconds = proc.time()[[3L]] - start,
    sum_to_one = !supplied, expected_mass = colSums(pp),
    coefficient_policy = "native_fixed_parent", estimate_type = "profile_contribution",
    parent_estimates = pp, groups = groups, lambda = lambda,
    calibration_settings = list(parent_strategy = if (supplied) "supplied" else parent_strategy,
                                lambda = lambda, weights = weights),
    parent_strategy = if (supplied) "supplied" else parent_strategy,
    numerical_diagnostics = numerical, specimen = specimen, denominator = denominator,
    call = match.call(), diagnostics = NULL), class = "MethDeconvResult")
  calibration <- if (identical(reporting_calibration, FALSE)) NULL else
    reporting_calibration %||% reference$reporting_calibration
  result <- .hmd_reporting(result, reference, calibration, capability, ood_cutoff)
  result$diagnostics <- diagnose_deconvolution(result, reference)
  result
}
