#' Strict single-array out-of-band and bead-count mask
#'
#' Uses separate empirical red/green out-of-band backgrounds and the two-channel
#' Sidak tail probability. No reference retrieval or network operation occurs.
#' @param rgSet A locally available minfi RGChannelSet.
#' @param pval_thresh Detection P-value threshold.
#' @param min_beads Minimum bead count at every required address.
#' @return Logical probe-by-sample mask; TRUE means unusable. Detection
#'   probabilities are available in the `detection_p` attribute.
#' @export
compute_oob_strict_mask <- function(rgSet, pval_thresh = 0.05, min_beads = 3L) {
  if (!inherits(rgSet, "RGChannelSet")) stop("rgSet must be an RGChannelSet.", call. = FALSE)
  if (length(pval_thresh) != 1L || !is.finite(pval_thresh) || pval_thresh <= 0 || pval_thresh >= 1)
    stop("pval_thresh must lie in (0, 1).", call. = FALSE)
  if (length(min_beads) != 1L || !is.finite(min_beads) || min_beads < 1)
    stop("min_beads must be positive.", call. = FALSE)
  z <- .rg_oob_components(rgSet)
  .oob_mask_from_channels(z$grn, z$red, z$ig, z$ir, z$ii,
                          z$beads, pval_thresh, min_beads)
}

.rg_oob_components <- function(rgSet) {
  if (!requireNamespace("minfi", quietly = TRUE)) stop("minfi is required.", call. = FALSE)
  list(grn = minfi::getGreen(rgSet), red = minfi::getRed(rgSet),
       ig = minfi::getProbeInfo(rgSet, type = "I-Green"),
       ir = minfi::getProbeInfo(rgSet, type = "I-Red"),
       ii = minfi::getProbeInfo(rgSet, type = "II"),
       beads = if (inherits(rgSet, "RGChannelSetExtended")) minfi::getNBeads(rgSet) else NULL)
}

.oob_mask_from_channels <- function(grn, red, ig, ir, ii, beads = NULL,
                                    pval_thresh = 0.05, min_beads = 3L) {
  ids <- c(as.character(ig$Name), as.character(ir$Name), as.character(ii$Name))
  if (anyDuplicated(ids)) stop("Probe names must be unique before collapsing.", call. = FALSE)
  p <- matrix(NA_real_, length(ids), ncol(grn), dimnames = list(ids, colnames(grn)))
  at <- function(M, a, j) as.numeric(M[match(as.character(a), rownames(M)), j])
  for (j in seq_len(ncol(grn))) {
    bg_r <- c(at(red, ig$AddressA, j), at(red, ig$AddressB, j))
    bg_g <- c(at(grn, ir$AddressA, j), at(grn, ir$AddressB, j))
    bg_r <- bg_r[is.finite(bg_r)]; bg_g <- bg_g[is.finite(bg_g)]
    if (!length(bg_r) || !length(bg_g)) next
    Fr <- stats::ecdf(bg_r); Fg <- stats::ecdf(bg_g)
    if (nrow(ig)) p[as.character(ig$Name), j] <- 1 - pmax(Fg(at(grn, ig$AddressA, j)), Fg(at(grn, ig$AddressB, j)))^2
    if (nrow(ir)) p[as.character(ir$Name), j] <- 1 - pmax(Fr(at(red, ir$AddressA, j)), Fr(at(red, ir$AddressB, j)))^2
    if (nrow(ii)) p[as.character(ii$Name), j] <- 1 - pmax(Fg(at(grn, ii$AddressA, j)), Fr(at(red, ii$AddressA, j)))^2
  }
  mask <- !is.finite(p) | p > pval_thresh
  if (!is.null(beads)) {
    for (info in list(ig, ir, ii)) {
      if (!nrow(info)) next
      A <- match(as.character(info$AddressA), rownames(beads))
      bc <- beads[A, colnames(grn), drop = FALSE]
      if ("AddressB" %in% names(info) && !identical(info, ii)) {
        B <- match(as.character(info$AddressB), rownames(beads))
        bc <- pmin(bc, beads[B, colnames(grn), drop = FALSE])
      }
      mask[as.character(info$Name), ] <- mask[as.character(info$Name), , drop = FALSE] | !is.finite(bc) | bc < min_beads
    }
  }
  attr(mask, "detection_p") <- p
  attr(mask, "beadcount_available") <- !is.null(beads)
  mask
}

#' Deterministic batch-coupled nearest-array imputation comparator
#'
#' Missing values are replaced using correlated arrays in the supplied cohort.
#' Observed values, matrix dimensions, and names are preserved. Changing cohort
#' membership can change the imputed values of existing samples.
#' @param B Numeric beta matrix, probes by samples.
#' @param k Maximum number of other arrays per missing entry.
#' @return A complete beta matrix with the same dimensions as B.
#' @export
impute_batch_knn_matrix <- function(B, k = 5L) {
  B <- as.matrix(B)
  if (!is.numeric(B) || !nrow(B) || !ncol(B)) stop("B must be a nonempty numeric matrix.", call. = FALSE)
  if (length(k) != 1L || !is.finite(k) || k < 1 || k != as.integer(k)) stop("k must be a positive integer.", call. = FALSE)
  missing <- !is.finite(B)
  if (!any(missing)) return(B)
  if (any(B[!missing] < 0 | B[!missing] > 1)) stop("Observed beta values must lie in [0, 1].", call. = FALSE)
  B[missing] <- NA_real_
  row_means <- rowMeans(B, na.rm = TRUE)
  row_means[!is.finite(row_means)] <- 0.5
  init <- B
  ix <- which(missing, arr.ind = TRUE)
  init[ix] <- row_means[ix[, 1L]]
  S <- suppressWarnings(stats::cor(init))
  S[!is.finite(S)] <- 0
  diag(S) <- -Inf
  out <- B
  for (j in seq_len(ncol(B))) {
    # Lexical tie-breaking makes column permutations inconsequential.
    tie <- if (is.null(colnames(B))) seq_len(ncol(B)) else colnames(B)
    ord <- order(-S[, j], tie)
    ord <- ord[ord != j]
    for (i in which(missing[, j])) {
      nb <- utils::head(ord[is.finite(B[i, ord])], k)
      if (!length(nb)) out[i, j] <- row_means[i] else {
        w <- pmax(S[nb, j], 1e-4)
        out[i, j] <- sum(w * B[i, nb]) / sum(w)
      }
    }
  }
  out
}

#' Fit frozen per-probe cross-platform residual offsets on a calibration cohort
#'
#' Estimates baseline cell proportions on a reference or Wave-1 calibration
#' cohort and freezes the empirical per-probe residual across observed entries,
#' setting the offset to zero when fewer than `min_obs` calibration specimens
#' observe a probe. Passing the frozen vector to [deconvolve()] via
#' `probe_offset` forms unclipped residual-adjusted profiles on each disjoint
#' test specimen's observed subspace without cross-sample coupling.
#'
#' @param input Calibration `MethArrayInput` or beta matrix in `[0, 1]`.
#' @param reference `MethReference` object.
#' @param method Baseline subspace solver (default `"pca_pgnnls"`).
#' @param min_obs Minimum observed calibration samples required to estimate a
#'   nonzero probe residual (default `5L`).
#' @param min_probes Minimum common probes passed to [deconvolve()].
#' @param min_retention Minimum probe retention passed to [deconvolve()].
#' @param orthogonal Logical (default `TRUE`). When `TRUE`, projects the
#'   observed per-probe residuals onto the orthogonal complement of the
#'   reference column space across well-observed calibration probes
#'   (\eqn{\hat{r}^{\perp}_E = (I - P_{A_E})\hat{r}_E}), guaranteeing exact
#'   orthogonality (\eqn{A^\top \hat{r}^{\perp} = 0}) and zero full-probe
#'   cell-proportion mean shift while preserving exact mask-bias cancellation.
#' @param ... Additional solver arguments passed to [deconvolve()].
#' @return A named numeric vector of frozen per-probe offsets covering
#'   `rownames(reference$matrix)`, with `n_observed` and `orthogonal` stored as
#'   attributes.
#' @examples
#' set.seed(1)
#' A <- matrix(runif(90, 0.1, 0.9), nrow = 30, ncol = 3,
#'             dimnames = list(paste0("cg", 1:30), c("B", "CD4", "Mono")))
#' ref <- create_reference(A, id = "toy_ref", tissue = "synthetic")
#' P_cal <- matrix(runif(24), nrow = 3, ncol = 8,
#'                 dimnames = list(colnames(A), paste0("C", 1:8)))
#' P_cal <- sweep(P_cal, 2, colSums(P_cal), "/")
#' B_cal <- pmin(pmax(A %*% P_cal + 0.03, 0), 1)
#' r_hat <- fit_probe_offset(B_cal, ref, method = "pgnnls", min_probes = 10L)
#' head(r_hat)
#' @export
fit_probe_offset <- function(input, reference, method = "pca_pgnnls",
                             min_obs = 5L, min_probes = 50L,
                             min_retention = 0.5, orthogonal = TRUE, ...) {
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  if (!inherits(reference, "MethReference")) {
    stop("reference must be a MethReference object.", call. = FALSE)
  }
  if (length(min_obs) != 1L || !is.finite(min_obs) || min_obs < 1 || min_obs != as.integer(min_obs)) {
    stop("min_obs must be a positive integer.", call. = FALSE)
  }
  if (!is.logical(orthogonal) || length(orthogonal) != 1L || is.na(orthogonal)) {
    stop("orthogonal must be TRUE or FALSE.", call. = FALSE)
  }
  min_obs <- as.integer(min_obs)
  fit_cal <- deconvolve(input, reference, method = method,
                        min_probes = min_probes, min_retention = min_retention, ...)
  usable <- colSums(is.finite(fit_cal$estimates)) == nrow(fit_cal$estimates)
  if (!any(usable)) {
    stop("No converged calibration samples were available to estimate probe offsets.", call. = FALSE)
  }
  ref_probes <- rownames(reference$matrix)
  offsets <- stats::setNames(numeric(length(ref_probes)), ref_probes)
  n_obs_vec <- stats::setNames(integer(length(ref_probes)), ref_probes)
  common <- fit_cal$common_probes
  B_cal <- input$beta[common, usable, drop = FALSE]
  A_cal <- reference$matrix[common, , drop = FALSE]
  pred_cal <- A_cal %*% fit_cal$estimates[, usable, drop = FALSE]
  resid_cal <- B_cal - pred_cal
  obs_cnt <- rowSums(is.finite(resid_cal))
  rm_cal <- rowMeans(resid_cal, na.rm = TRUE)
  elig_e <- is.finite(rm_cal) & (obs_cnt >= min_obs)
  rm_cal[!elig_e] <- 0.0
  if (isTRUE(orthogonal) && sum(elig_e) > ncol(A_cal)) {
    A_e <- A_cal[elig_e, , drop = FALSE]
    qr_ae <- qr(A_e)
    if (qr_ae$rank > 0L) {
      Q_e <- qr.Q(qr_ae)[, seq_len(qr_ae$rank), drop = FALSE]
      r_e <- rm_cal[elig_e]
      rm_cal[elig_e] <- as.numeric(r_e - Q_e %*% crossprod(Q_e, r_e))
    }
  }
  offsets[common] <- rm_cal
  n_obs_vec[common] <- as.integer(obs_cnt)
  attr(offsets, "n_observed") <- n_obs_vec
  attr(offsets, "n_calibration_samples") <- sum(usable)
  attr(offsets, "reference_id") <- reference$id
  attr(offsets, "method") <- method
  attr(offsets, "orthogonal") <- isTRUE(orthogonal)
  offsets
}

.validate_probe_offset <- function(probe_offset, probes) {
  if (is.null(probe_offset)) return(NULL)
  if (!is.numeric(probe_offset) || is.null(names(probe_offset)) ||
      anyNA(names(probe_offset)) || any(names(probe_offset) == "") ||
      anyDuplicated(names(probe_offset))) {
    stop("probe_offset must be a uniquely named numeric vector.", call. = FALSE)
  }
  if (!all(probes %in% names(probe_offset))) {
    stop("probe_offset must contain every aligned reference probe.", call. = FALSE)
  }
  off <- as.numeric(probe_offset[probes])
  if (any(!is.finite(off))) {
    stop("probe_offset values on aligned probes must be finite.", call. = FALSE)
  }
  stats::setNames(off, probes)
}
