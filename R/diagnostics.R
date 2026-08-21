#' Diagnose a deconvolution result
#' @param result MethDeconvResult.
#' @param reference MethReference used for fitting.
#' @return Diagnostic list.
#' @export
diagnose_deconvolution <- function(result, reference) {
  if (!inherits(result, "MethDeconvResult")) stop("result must be a MethDeconvResult.", call. = FALSE)
  if (!inherits(reference, "MethReference")) stop("reference must be a MethReference.", call. = FALSE)
  probes <- intersect(result$common_probes, rownames(reference$matrix))
  A <- reference$matrix[probes, , drop = FALSE]
  if (nrow(A) >= 2L && ncol(A) >= 2L) {
    s <- tryCatch(svd(scale(A, center = TRUE, scale = FALSE), nu = 0, nv = 0)$d,
                  error = function(e) numeric())
    condition_number <- if (!length(s)) NA_real_ else if (min(s) <= .Machine$double.eps) Inf else max(s) / min(s)
    correlation <- suppressWarnings(stats::cor(A, use = "pairwise.complete.obs"))
    vif <- tryCatch(diag(solve(correlation)), error = function(e) {
      stats::setNames(rep(Inf, ncol(A)), colnames(A))
    })
  } else {
    condition_number <- NA_real_
    vif <- stats::setNames(rep(NA_real_, ncol(reference$matrix)), colnames(reference$matrix))
  }
  est <- result$estimates
  sum_error <- apply(est, 2L, function(x) if (all(is.na(x))) NA_real_ else abs(sum(x, na.rm = TRUE) - 1))
  negative_fraction <- apply(est, 2L, function(x) {
    if (all(is.na(x))) NA_real_ else mean(x < -sqrt(.Machine$double.eps), na.rm = TRUE)
  })
  residual <- result$residual_rmse
  med <- stats::median(residual, na.rm = TRUE)
  madv <- stats::mad(residual, constant = 1.4826, na.rm = TRUE)
  oor_z <- if (is.finite(madv) && madv > 0) (residual - med) / madv else rep(0, length(residual))
  sum_expected <- isTRUE(result$sum_to_one %||% TRUE)
  list(
    reference_condition_number = condition_number,
    reference_vif = vif,
    sum_to_one_error = sum_error,
    negative_fraction = negative_fraction,
    reconstruction_rmse = residual,
    oor_residual_z = oor_z,
    warnings = unique(c(
      if (!is.na(condition_number) && condition_number > 1000) "ill_conditioned_reference" else NULL,
      if (sum_expected && any(sum_error > 1e-6, na.rm = TRUE)) "composition_sum_error" else NULL,
      if (any(negative_fraction > 0, na.rm = TRUE)) "negative_fraction_estimates" else NULL,
      if (!length(probes)) "reference_diagnostics_unavailable" else NULL,
      if (any(oor_z > 3, na.rm = TRUE)) "possible_out_of_reference_samples" else NULL
    ))
  )
}

#' Out-of-reference residual projection diagnostics
#'
#' @param input Methylation input or beta matrix used for fitting.
#' @param result A `MethDeconvResult`.
#' @param reference The `MethReference` used for fitting.
#' @param calibration Optional numeric OOR scores from compatible in-reference
#'   samples used to calculate empirical upper-tail probabilities.
#' @return Per-sample reconstruction and OOR diagnostics.
#' @export
diagnose_oor <- function(input, result, reference, calibration = NULL) {
  if (!inherits(result, "MethDeconvResult")) stop("result must be a MethDeconvResult.", call. = FALSE)
  if (!inherits(reference, "MethReference")) stop("reference must be a MethReference.", call. = FALSE)
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  probes <- Reduce(intersect, list(result$common_probes, rownames(input$beta), rownames(reference$matrix)))
  samples <- intersect(colnames(input$beta), colnames(result$estimates))
  if (!length(probes) || !length(samples)) stop("No common probes or samples.", call. = FALSE)
  x <- input$beta[probes, samples, drop = FALSE]
  A <- reference$matrix[probes, , drop = FALSE]
  p <- result$estimates[colnames(A), samples, drop = FALSE]
  residual <- x - A %*% p
  baseline <- sweep(x, 1L, rowMeans(A, na.rm = TRUE), `-`)
  score <- sqrt(colSums(residual^2, na.rm = TRUE) /
                  pmax(colSums(baseline^2, na.rm = TRUE), .Machine$double.eps))
  empirical_p <- rep(NA_real_, length(score))
  if (!is.null(calibration)) {
    calibration <- calibration[is.finite(calibration)]
    if (!length(calibration)) stop("calibration has no finite scores.", call. = FALSE)
    empirical_p <- vapply(score, function(z) (1 + sum(calibration >= z)) /
                            (length(calibration) + 1), numeric(1))
  }
  data.frame(sample_id = samples,
             reconstruction_rmse = sqrt(colMeans(residual^2, na.rm = TRUE)),
             oor_score = unname(score), empirical_upper_p = empirical_p,
             stringsAsFactors = FALSE)
}

#' Probe bootstrap confidence intervals for deconvolution
#'
#' @param input Methylation input or beta matrix.
#' @param reference MethReference.
#' @param method Deconvolution method.
#' @param n_boot Number of bootstrap replicates.
#' @param conf Confidence level.
#' @param seed Random seed.
#' @param calibration_factor Optional multiplicative widening of interval
#'   half-widths around the point estimate. The default, 1, is uncalibrated;
#'   values above 1 must be justified using independent calibration data.
#' @param ... Passed to `deconvolve()`.
#' @return Point estimate, bootstrap array and interval matrices.
#' @export
bootstrap_deconvolution <- function(input, reference, method = "pgnnls",
                                    n_boot = 200L, conf = 0.95, seed = 1L,
                                    calibration_factor = 1, ...) {
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  if (!inherits(reference, "MethReference")) stop("reference must be a MethReference.", call. = FALSE)
  n_boot <- as.integer(n_boot)
  if (n_boot < 2L) stop("n_boot must be at least 2.", call. = FALSE)
  if (!is.finite(conf) || conf <= 0 || conf >= 1) stop("conf must lie in (0, 1).", call. = FALSE)
  if (length(calibration_factor) != 1L || !is.finite(calibration_factor) ||
      calibration_factor < 1) {
    stop("calibration_factor must be one finite value greater than or equal to 1.",
         call. = FALSE)
  }
  point <- deconvolve(input, reference, method = method, ...)
  probes <- point$common_probes
  seed <- as.integer(seed)
  if (length(seed) != 1L || is.na(seed)) stop("seed must be one integer.", call. = FALSE)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)
  draws <- array(NA_real_, dim = c(nrow(point$estimates), ncol(point$estimates), n_boot),
                 dimnames = c(dimnames(point$estimates), list(paste0("boot", seq_len(n_boot)))))
  failures <- stats::setNames(rep(NA_character_, n_boot), dimnames(draws)[[3L]])
  for (b in seq_len(n_boot)) {
    idx <- sample.int(length(probes), length(probes), replace = TRUE)
    sampled <- probes[idx]
    ids <- paste0(sampled, "__", seq_along(sampled))
    xb <- input$beta[sampled, , drop = FALSE]
    Ab <- reference$matrix[sampled, , drop = FALSE]
    rownames(xb) <- rownames(Ab) <- ids
    rb <- create_reference(Ab, paste0(reference$id, "_bootstrap"),
                           reference$tissue, reference$platform)
    fit <- tryCatch(
      deconvolve(read_methylation(xb, input$platform), rb,
                 method = method, min_retention = 0, ...),
      error = function(e) e
    )
    if (inherits(fit, "error")) {
      failures[[b]] <- conditionMessage(fit)
    } else {
      draws[, , b] <- fit$estimates[rownames(point$estimates), colnames(point$estimates)]
    }
  }
  n_success <- sum(is.na(failures))
  if (!n_success) stop("Every bootstrap replicate failed.", call. = FALSE)
  alpha <- (1 - conf) / 2
  quantile_or_na <- function(x, probability) {
    x <- x[is.finite(x)]
    if (!length(x)) NA_real_ else unname(stats::quantile(x, probs = probability))
  }
  lower <- apply(draws, c(1L, 2L), quantile_or_na, probability = alpha)
  upper <- apply(draws, c(1L, 2L), quantile_or_na, probability = 1 - alpha)
  if (calibration_factor > 1) {
    half_width <- (upper - lower) / 2
    center <- (upper + lower) / 2
    lower <- pmax(0, center - calibration_factor * half_width)
    upper <- pmin(1, center + calibration_factor * half_width)
  }
  structure(list(point = point, draws = draws, lower = lower, upper = upper,
                 conf = conf, method = method, n_success = n_success,
                 calibration_factor = calibration_factor,
                 failures = failures), class = "MethDeconvBootstrap")
}
