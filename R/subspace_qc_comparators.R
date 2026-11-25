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
