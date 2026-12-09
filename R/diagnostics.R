#' Diagnose a deconvolution result
#' @param result MethDeconvResult.
#' @param reference MethReference used for fitting.
#' @return Diagnostic list.
#' @export
diagnose_deconvolution <- function(result, reference) {
  if (!is.null(result$constituent_configs))
    stop("Ensemble diagnostics require constituent reconstructions; use constituent_diagnostics.", call. = FALSE)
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
  minimum_estimate <- apply(est, 2L, function(x) {
    if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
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
    minimum_estimate = minimum_estimate,
    reconstruction_rmse = residual,
    parent_mass_error = result$numerical_diagnostics$mass_error %||% NULL,
    oor_residual_z = oor_z,
    warnings = unique(c(
      if (!is.na(condition_number) && condition_number > 1000) "ill_conditioned_reference" else NULL,
      if (sum_expected && any(sum_error > 1e-6, na.rm = TRUE)) "composition_sum_error" else NULL,
      if (any(negative_fraction > 0, na.rm = TRUE)) "negative_fraction_estimates" else NULL,
      if (!is.null(result$alias_of) && !is.na(result$alias_of)) "compatibility_alias_not_independent" else NULL,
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
#' @param centroid_ridge Non-negative reference-dispersion stabilizer forwarded
#'   to [simplex_oor_score()] (default `0.05`).
#' @return Per-sample reconstruction and OOR diagnostics.
#' @export
diagnose_oor <- function(input, result, reference, calibration = NULL, centroid_ridge = 0.05) {
  if (!is.null(result$constituent_configs))
    stop("Ensemble diagnostics require constituent reconstructions; use constituent_diagnostics.", call. = FALSE)
  if (!inherits(result, "MethDeconvResult")) stop("result must be a MethDeconvResult.", call. = FALSE)
  if (!inherits(reference, "MethReference")) stop("reference must be a MethReference.", call. = FALSE)
  raw_in <- input
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  probes <- Reduce(intersect, list(result$common_probes, rownames(input$beta), rownames(reference$matrix)))
  samples <- intersect(colnames(input$beta), colnames(result$estimates))
  if (!length(probes) || !length(samples)) stop("No common probes or samples.", call. = FALSE)
  x <- input$beta[probes, samples, drop = FALSE]
  A <- reference$matrix[probes, , drop = FALSE]
  p <- result$estimates[colnames(A), samples, drop = FALSE]
  residual <- x - A %*% p
  baseline <- sweep(x, 1L, rowMeans(A, na.rm = TRUE), `-`)
  ref_disp_full <- mean(colSums(sweep(A, 1L, rowMeans(A, na.rm = TRUE), `-`)^2, na.rm = TRUE))
  score <- sqrt(colSums(residual^2, na.rm = TRUE) /
                  pmax(colSums(baseline^2, na.rm = TRUE) + centroid_ridge * ref_disp_full, .Machine$double.eps))
  fitted_score <- score
  w_oor <- if (inherits(raw_in, "MethSeqInput") && !is.null(raw_in$weights) &&
               !identical(raw_in$weight_mode, "binary")) {
    raw_in$weights[probes, samples, drop = FALSE]
  } else NULL
  score <- simplex_oor_score(A, x, weights = w_oor, centroid_ridge = centroid_ridge)
  score[colSums(is.finite(residual)) == 0L] <- NA_real_
  empirical_p <- rep(NA_real_, length(score))
  if (!is.null(calibration)) {
    calibration <- calibration[is.finite(calibration)]
    if (!length(calibration)) stop("calibration has no finite scores.", call. = FALSE)
    empirical_p <- vapply(score, function(z) (1 + sum(calibration >= z)) /
                            (length(calibration) + 1), numeric(1))
  }
  calibration_n <- if (is.null(calibration)) 0L else length(calibration)
  calibration_status <- if (calibration_n) "calibrated" else "not_calibrated"
  out <- data.frame(sample_id = samples,
                    reconstruction_rmse = sqrt(colMeans(residual^2, na.rm = TRUE)),
                    oor_score = unname(score), fitted_oor_score = unname(fitted_score), empirical_upper_p = empirical_p,
                    calibration_status = calibration_status,
                    calibration_n = calibration_n,
                    stringsAsFactors = FALSE)
  attr(out, "empirical_p_note") <- if (calibration_n) {
    "Empirical upper-tail P values use the supplied compatible calibration scores."
  } else {
    "Empirical P values are unavailable until compatible in-reference calibration scores are supplied."
  }
  out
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
#' @param progress Logical or callback function. `TRUE` prints percentage,
#'   elapsed time and estimated time remaining; a function receives a named
#'   progress list after each reporting interval.
#' @param progress_every Number of replicates between progress updates.
#' @param reuse_cbs_nu Reuse the CBS tuning value selected by the point fit in
#'   bootstrap replicates. This avoids repeating the CBS tuning grid and can
#'   substantially reduce runtime; set `FALSE` for a full retuning bootstrap.
#' @param ... Passed to `deconvolve()`.
#' @return Point estimate, bootstrap array and interval matrices. `n_success`
#'   counts replicates valid for every sample; `n_success_by_sample` counts
#'   finite, converged replicates separately per sample. Invalid sample draws
#'   are excluded from intervals and recorded in `sample_failures`. A partially
#'   successful replicate retains valid samples and has a message in `failures`.
#' @export
bootstrap_deconvolution <- function(input, reference, method = "pgnnls",
                                    n_boot = 200L, conf = 0.95, seed = 1L,
                                    calibration_factor = 1,
                                    progress = interactive(), progress_every = NULL,
                                    reuse_cbs_nu = TRUE, ...) {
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
  if (!(is.logical(progress) && length(progress) == 1L && !is.na(progress)) &&
      !is.function(progress)) {
    stop("progress must be TRUE, FALSE, or a callback function.", call. = FALSE)
  }
  if (!is.logical(reuse_cbs_nu) || length(reuse_cbs_nu) != 1L || is.na(reuse_cbs_nu)) {
    stop("reuse_cbs_nu must be TRUE or FALSE.", call. = FALSE)
  }
  dots <- list(...)
  point <- do.call(deconvolve,
                   c(list(input = input, reference = reference, method = method), dots))
  probes <- point$common_probes
  bootstrap_dots <- dots
  reused_nu <- NA_real_
  reused_nu_by_sample <- NULL
  if (identical(method, "epidish_cbs") && reuse_cbs_nu) {
    chosen <- point$backend_nu_by_sample %||% point$backend_result$nu
    if (length(chosen) == ncol(point$estimates) && all(is.finite(chosen))) {
      names(chosen) <- colnames(point$estimates)
      reused_nu_by_sample <- chosen
      reused_nu <- as.numeric(chosen[[1L]])
      bootstrap_dots$cbs_nu_by_sample <- chosen
    }
  }
  if (is.null(progress_every)) progress_every <- max(1L, ceiling(n_boot / 100L))
  progress_every <- as.integer(progress_every)
  if (length(progress_every) != 1L || is.na(progress_every) || progress_every < 1L) {
    stop("progress_every must be a positive integer.", call. = FALSE)
  }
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
  sample_failures <- matrix(NA_character_, ncol(point$estimates), n_boot,
    dimnames = list(colnames(point$estimates), dimnames(draws)[[3L]]))
  bootstrap_start <- proc.time()[[3L]]
  report_progress <- function(completed) {
    elapsed <- proc.time()[[3L]] - bootstrap_start
    eta <- if (completed > 0L) elapsed * (n_boot - completed) / completed else NA_real_
    info <- list(completed = completed, total = n_boot,
                 percent = 100 * completed / n_boot, elapsed_seconds = elapsed,
                 eta_seconds = eta, failures = sum(!is.na(failures[seq_len(completed)])),
                 method = method)
    if (is.function(progress)) {
      progress(info)
    } else if (isTRUE(progress)) {
      message(sprintf("bootstrap %s: %d/%d (%.1f%%), elapsed %s, ETA %s, failures %d",
                      method, completed, n_boot, info$percent,
                      .format_duration(elapsed), .format_duration(eta), info$failures))
    }
    invisible(info)
  }
  for (b in seq_len(n_boot)) {
    idx <- sample.int(length(probes), length(probes), replace = TRUE)
    sampled <- probes[idx]
    ids <- paste0(sampled, "__", seq_along(sampled))
    xb <- input$beta[sampled, , drop = FALSE]
    Ab <- reference$matrix[sampled, , drop = FALSE]
    rownames(xb) <- rownames(Ab) <- ids
    rb <- create_reference(Ab, paste0(reference$id, "_bootstrap"),
                           reference$tissue, reference$platform)
    current_dots <- bootstrap_dots
    current_dots$min_retention <- 0
    if (identical(method, "hmd")) {
      rb <- create_hierarchical_reference(rb, point$groups)
      current_dots$reporting_calibration <- FALSE
      current_dots$capability <- NULL
      current_dots$ood_cutoff <- Inf
      current_dots$progress <- FALSE
      if (!is.null(bootstrap_dots$weights)) {
        w <- .hmd_weights(bootstrap_dots$weights, reference, probes, colnames(input$beta))
        if (is.matrix(w)) {
          w <- w[idx, , drop = FALSE]
          rownames(w) <- ids
        } else {
          w <- w[idx]
          names(w) <- ids
        }
        current_dots$weights <- w
      }
    }
    fit <- tryCatch(
      do.call(deconvolve,
              c(list(input = read_methylation(xb, input$platform), reference = rb,
                     method = method), current_dots)),
      error = function(e) e
    )
    if (inherits(fit, "error")) {
      failures[[b]] <- conditionMessage(fit)
      sample_failures[, b] <- conditionMessage(fit)
    } else {
      samples <- colnames(point$estimates)
      values <- fit$estimates[rownames(point$estimates), samples, drop = FALSE]
      converged <- vapply(samples, function(sample) {
        isTRUE(fit$convergence[[sample]]$converged)
      }, logical(1))
      valid <- converged & colSums(is.finite(values)) == nrow(values)
      if (any(valid)) draws[, valid, b] <- values[, valid, drop = FALSE]
      for (j in which(!valid)) {
        reason <- fit$convergence[[samples[j]]]$reason %||% "not_converged_or_nonfinite"
        if (length(reason) != 1L || is.na(reason) || !nzchar(reason)) reason <- "not_converged_or_nonfinite"
        sample_failures[j, b] <- as.character(reason)[1L]
      }
      if (any(!valid)) failures[[b]] <- paste0("Invalid sample draws: ",
        paste(samples[!valid], collapse = ", "))
    }
    if (b %% progress_every == 0L || b == n_boot) report_progress(b)
  }
  n_success <- sum(is.na(failures))
  n_success_by_sample <- rowSums(is.na(sample_failures))
  if (!any(n_success_by_sample > 0L)) {
    stop("No finite, converged sample draws in any bootstrap replicate.", call. = FALSE)
  }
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
                 n_success_by_sample = n_success_by_sample,
                 sample_failures = sample_failures,
                 calibration_factor = calibration_factor,
                 reused_cbs_nu = reused_nu,
                 reused_cbs_nu_by_sample = reused_nu_by_sample,
                 interval_target = if (identical(method, "hmd")) "ungated_profile_contribution" else "estimate",
                 runtime_seconds = proc.time()[[3L]] - bootstrap_start,
                 failures = failures), class = "MethDeconvBootstrap")
}

.format_duration <- function(seconds) {
  if (!is.finite(seconds)) return("pending")
  seconds <- max(0, round(seconds))
  if (seconds < 60) return(paste0(seconds, "s"))
  if (seconds < 3600) return(sprintf("%dm%02ds", seconds %/% 60, seconds %% 60))
  sprintf("%dh%02dm", seconds %/% 3600, (seconds %% 3600) %/% 60)
}
