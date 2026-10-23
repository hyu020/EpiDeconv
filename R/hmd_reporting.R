#' Calibrate HMD model-contribution reporting thresholds
#'
#' Estimates each child's threshold from its null allocations in explicitly
#' supplied calibration mixtures. These are reporting thresholds under that
#' calibration design, not physical assay detection or quantification limits.
#' @param input Calibration MethArrayInput or beta matrix.
#' @param reference A MethReference or MethHierarchicalReference.
#' @param truth Named child-by-sample matrix of non-negative known mixture
#'   contributions. Exact zeros define null allocations; no nulls gives Inf.
#' @param groups Named child-to-parent mapping; defaults to reference$groups.
#' @param probability Null quantile in (0,1), default .95; quantile type 1.
#' @param specimen Specimen label matching subsequent analyses.
#' @param denominator Denominator label matching subsequent analyses.
#' @param ... Additional [deconvolve_hmd()] arguments, such as min_probes,
#'   min_retention, weights, parent_strategy, lambda or solver.
#' @return HMDReportingCalibration with named thresholds, null sample counts,
#'   reference and analysis context. It contains no fitted patient data.
#' @export
calibrate_hmd_reporting <- function(input, reference, truth, groups = NULL,
                                     probability = .95, specimen = "unspecified",
                                     denominator = "within_reference", ...) {
  if (length(probability) != 1L || !is.finite(probability) || probability <= 0 || probability >= 1) {
    stop("probability must lie strictly between zero and one.", call. = FALSE)
  }
  dots <- list(...)
  if (any(names(dots) %in% c("reporting_calibration", "capability", "ood_cutoff"))) {
    stop("Reporting calibration fits ungated model contributions; do not supply reporting_calibration, capability or ood_cutoff.", call. = FALSE)
  }
  fit <- deconvolve_hmd(input, reference, groups = groups,
                       specimen = specimen, denominator = denominator,
                       reporting_calibration = FALSE, ...)
  truth <- as.matrix(truth)
  if (!is.numeric(truth) || any(!is.finite(truth)) || any(truth < 0) ||
      anyDuplicated(rownames(truth)) || anyDuplicated(colnames(truth)) ||
      !setequal(rownames(truth), rownames(fit$estimates)) ||
      !setequal(colnames(truth), colnames(fit$estimates)) || any(colSums(truth) > 1 + 1e-8)) {
    stop("truth must uniquely name all fitted children and samples and contain finite non-negative contributions summing to at most one.", call. = FALSE)
  }
  truth <- truth[rownames(fit$estimates), colnames(fit$estimates), drop = FALSE]
  valid <- vapply(fit$convergence, function(z) isTRUE(z$converged), logical(1))
  n_null <- stats::setNames(integer(nrow(truth)), rownames(truth))
  threshold <- stats::setNames(rep(Inf, nrow(truth)), rownames(truth))
  for (k in seq_len(nrow(truth))) {
    ix <- truth[k, ] == 0 & valid & is.finite(fit$estimates[k, ])
    n_null[k] <- sum(ix)
    if (any(ix)) threshold[k] <- max(1e-12, unname(stats::quantile(
      fit$estimates[k, ix], probability, type = 1)))
  }
  structure(list(thresholds = threshold, n_null = n_null, probability = probability,
    context = .hmd_context(reference, fit$groups, fit$platform, specimen, denominator,
                           fit$calibration_settings),
    fit_settings = dots, n_calibration = sum(valid),
    scope = "null-allocation reporting threshold; not physical LoD or LoQ"),
    class = "HMDReportingCalibration")
}

.hmd_quantitative_capability <- function(cap, status) {
  nrow(cap) == 1L && cap$status == status && isTRUE(cap$physical_validated) &&
    is.finite(cap$lod) && is.finite(cap$loq) && cap$lod >= 0 &&
    cap$loq >= cap$lod && cap$loq <= 1
}

.hmd_reporting <- function(result, reference, calibration, capability, ood_cutoff) {
  latent <- result$estimates
  G <- .hmd_group_matrix(result$groups)
  threshold <- stats::setNames(rep(Inf, nrow(latent)), rownames(latent))
  if (!is.null(calibration)) {
    if (!inherits(calibration, "HMDReportingCalibration") ||
        !identical(calibration$context, .hmd_context(reference, result$groups,
          result$platform, result$specimen, result$denominator, result$calibration_settings))) {
      stop("Reporting calibration does not match the reference, hierarchy, platform, preprocessing, specimen, denominator and model settings.", call. = FALSE)
    }
    threshold <- calibration$thresholds[rownames(latent)]
    if (length(threshold) != nrow(latent) || anyNA(threshold) || any(threshold < 0)) {
      stop("Invalid calibration thresholds.", call. = FALSE)
    }
  }
  if (!is.null(capability)) {
    required <- c("node", "reference_id", "specimen", "platform", "denominator",
                  "status", "physical_validated", "lod", "loq")
    if (!is.data.frame(capability) || !all(required %in% names(capability)) ||
        anyNA(capability[, c("node", "reference_id", "specimen", "platform", "denominator", "status")])) {
      stop("capability needs node, reference_id, specimen, platform, denominator, status, physical_validated, lod and loq.", call. = FALSE)
    }
    capability <- capability[capability$reference_id == reference$id &
      capability$specimen == result$specimen & capability$platform == result$platform &
      capability$denominator == result$denominator, , drop = FALSE]
    if (!"node_level" %in% names(capability)) {
      if (any(capability$node %in% intersect(rownames(latent), rownames(G)))) {
        stop("capability needs node_level ('fine' or 'parent') when parent and child names overlap.", call. = FALSE)
      }
      capability$node_level <- ifelse(capability$node %in% rownames(latent), "fine", "parent")
    }
    if (anyNA(capability$node_level) || any(!capability$node_level %in% c("fine", "parent"))) {
      stop("capability node_level must be 'fine' or 'parent'.", call. = FALSE)
    }
    if (anyDuplicated(paste(capability$node, capability$node_level))) stop("Duplicate capability rows for a node and context.", call. = FALSE)
    if (!is.logical(capability$physical_validated) || !is.numeric(capability$lod) || !is.numeric(capability$loq)) {
      stop("physical_validated must be logical; lod and loq must be numeric.", call. = FALSE)
    }
    if (any(!capability$status %in% c("QUANTITATIVE_FINE", "QUANTITATIVE_PARENT",
        "FINE_FINGERPRINT_SCORE", "UNRESOLVED_PARENT_FALLBACK"))) {
      stop("Unsupported capability status; functional-state scores are not mixture fractions.", call. = FALSE)
    }
  }
  reported <- latent
  reported[is.finite(reported) & !sweep(latent, 1L, threshold, `>=`)] <- 0
  quantitative <- matrix(NA_real_, nrow(latent), ncol(latent), dimnames = dimnames(latent))
  state <- matrix("FINE_FINGERPRINT_SCORE", nrow(latent), ncol(latent), dimnames = dimnames(latent))
  flags <- matrix(if (is.null(calibration)) "REPORTING_NOT_CALIBRATED;PHYSICAL_LOQ_NOT_CALIBRATED" else
                    "TRAINING_REPORT_THRESHOLD_ONLY;PHYSICAL_LOQ_NOT_CALIBRATED",
                  nrow(latent), ncol(latent), dimnames = dimnames(latent))
  if (!is.null(capability)) for (k in seq_len(nrow(latent))) {
    cap <- capability[capability$node == rownames(latent)[k] & capability$node_level == "fine", , drop = FALSE]
    if (!nrow(cap)) next
    if (cap$status == "UNRESOLVED_PARENT_FALLBACK") state[k, ] <- cap$status
    valid <- .hmd_quantitative_capability(cap, "QUANTITATIVE_FINE")
    if (valid) {
      state[k, ] <- "QUANTITATIVE_FINE"
      flags[k, ] <- "NODE_PHYSICAL_CALIBRATION"
      ok <- is.finite(latent[k, ]) & latent[k, ] >= cap$loq
      quantitative[k, ok] <- latent[k, ok]
      belowq <- is.finite(latent[k, ]) & latent[k, ] < cap$loq
      belowd <- is.finite(latent[k, ]) & latent[k, ] < cap$lod
      flags[k, belowq] <- "NODE_PHYSICAL_CALIBRATION;BELOW_LOQ"
      flags[k, belowd] <- "NODE_PHYSICAL_CALIBRATION;BELOW_LOQ;BELOW_LOD"
    }
  }
  abstain <- !vapply(result$convergence, function(x) isTRUE(x$converged), logical(1)) |
    (is.finite(result$residual_rmse) & result$residual_rmse > ood_cutoff)
  state[, abstain] <- "FULL_ABSTAIN_OOD"
  for (j in which(abstain)) {
    flags[, j] <- if (!isTRUE(result$convergence[[j]]$converged))
      result$convergence[[j]]$reason else "CALIBRATED_RESIDUAL_OOD"
  }
  quantitative[, abstain] <- NA_real_
  reported[, abstain] <- ifelse(is.finite(latent[, abstain, drop = FALSE]), 0, NA_real_)
  unresolved <- result$parent_estimates - G %*% reported
  qzero <- replace(quantitative, is.na(quantitative), 0)
  qunresolved <- result$parent_estimates - G %*% qzero
  result$reported_contributions <- reported
  result$unresolved_mass <- unresolved
  result$quantitative_estimates <- quantitative
  result$quantitative_unresolved_mass <- qunresolved
  result$reporting_thresholds <- threshold
  result$reporting_status <- if (is.null(calibration)) "not_calibrated" else "training_calibrated"
  result$abstained_samples <- colnames(latent)[abstain]
  result$ood_cutoff <- ood_cutoff
  rows <- lapply(seq_len(ncol(latent)), function(j) {
    raw <- latent[, j]
    value <- raw
    q <- state[, j] == "QUANTITATIVE_FINE"
    value[q] <- quantitative[q, j]
    value[state[, j] %in% c("FULL_ABSTAIN_OOD", "UNRESOLVED_PARENT_FALLBACK")] <- NA_real_
    child <- data.frame(sample = colnames(latent)[j], node = rownames(latent),
      parent = unname(result$groups), node_level = "fine", raw_estimate = raw,
      reported_value = value, reported_contribution = reported[, j],
      quantitative_estimate = quantitative[, j], unresolved_parent_mass = NA_real_,
      status = state[, j], flags = flags[, j],
      unit = ifelse(q, "physically_calibrated_fraction", "profile_contribution"))
    pstate <- rep("UNRESOLVED_PARENT_FALLBACK", nrow(G))
    pvalue <- rep(NA_real_, nrow(G))
    pflags <- rep("PARENT_QUANTIFICATION_NOT_CALIBRATED", nrow(G))
    pv <- result$parent_estimates[, j]
    if (!is.null(capability)) for (k in seq_len(nrow(G))) {
      cap <- capability[capability$node == rownames(G)[k] & capability$node_level == "parent", , drop = FALSE]
      if (.hmd_quantitative_capability(cap, "QUANTITATIVE_PARENT")) {
        pstate[k] <- "QUANTITATIVE_PARENT"
        pflags[k] <- "NODE_PHYSICAL_CALIBRATION"
        if (is.finite(pv[k])) {
          if (pv[k] >= cap$loq) pvalue[k] <- pv[k] else {
            pflags[k] <- paste0(pflags[k], ";BELOW_LOQ")
            if (pv[k] < cap$lod) pflags[k] <- paste0(pflags[k], ";BELOW_LOD")
          }
        }
      }
    }
    if (abstain[j]) {
      pstate[] <- "FULL_ABSTAIN_OOD"
      pvalue[] <- NA_real_
      pflags[] <- flags[1L, j]
    }
    parent <- data.frame(sample = colnames(latent)[j], node = rownames(G),
      parent = NA_character_, node_level = "parent", raw_estimate = pv,
      reported_value = pvalue,
      reported_contribution = NA_real_, quantitative_estimate = pvalue,
      unresolved_parent_mass = qunresolved[, j], status = pstate,
      flags = pflags,
      unit = ifelse(pstate == "QUANTITATIVE_PARENT", "physically_calibrated_fraction", "profile_contribution"))
    out <- rbind(child, parent)
    out$specimen <- result$specimen
    out$platform <- result$platform
    out$denominator <- result$denominator
    out$residual_RMSE <- result$residual_rmse[j]
    out$feature_coverage <- result$sample_probe_retention[j]
    out
  })
  result$node_results <- do.call(rbind, rows)
  rownames(result$node_results) <- NULL
  result
}
