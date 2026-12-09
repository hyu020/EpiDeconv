#' Variational out-of-reference score on observed simplex subspaces
#'
#' The squared residual is minimized over the reference simplex. The reference
#' centroid is feasible, hence 0 <= min SSE / centroid SSE <= 1. Its square root
#' has the same bound. At the exact centroid the score is defined to be zero.
#' @param A Finite probe-by-cell reference matrix.
#' @param B Probe-by-sample matrix; unavailable probes are excluded per sample.
#' @param tol Projected-gradient tolerance.
#' @param weights Optional probe-by-sample non-negative observation precision
#'   weight matrix. `NULL` runs the exact unweighted bitmask path.
#' @param centroid_ridge Non-negative reference-dispersion stabilizer
#'   (default `0.05`) added to the centroid denominator
#'   \eqn{\|x_j - \bar{a}_j\|^2 + \tau V_{\mathrm{ref},j}} where
#'   \eqn{V_{\mathrm{ref},j} = K^{-1}\sum_{c=1}^K \|a_{O_j,c} - \bar{a}_j\|^2}.
#'   Eliminates the \eqn{0/0} noise discontinuity when a valid mixture lies near
#'   the reference centroid (`centroid_ridge = 0` recovers the unregularized ratio).
#' @return Named sample scores in `[0, 1]`, or NA for an empty observed subspace.
#' @export
simplex_oor_score <- function(A, B, tol = 1e-10, weights = NULL, centroid_ridge = 0.05) {
  A <- as.matrix(A); B <- as.matrix(B)
  if (nrow(A) != nrow(B) || any(!is.finite(A)) || ncol(A) < 1)
    stop("A must be finite and share B's probe rows.", call. = FALSE)
  if (length(centroid_ridge) != 1L || !is.finite(centroid_ridge) || centroid_ridge < 0)
    stop("centroid_ridge must be one finite non-negative number.", call. = FALSE)
  score <- stats::setNames(rep(NA_real_, ncol(B)), colnames(B))
  if (!is.null(weights)) {
    W <- as.matrix(weights)
    storage.mode(W) <- "double"
    if (!identical(dim(W), dim(B))) {
      stop("weights must share the exact dimensions of B.", call. = FALSE)
    }
    if (any(is.infinite(W)) || any(W[!is.na(W)] < 0)) {
      stop("Observation weights must be finite and non-negative.", call. = FALSE)
    }
    if (any(is.finite(B) & is.na(W))) {
      stop("Observation weights must not be NA on finite beta observations.", call. = FALSE)
    }
    for (j in seq_len(ncol(B))) {
      ii <- which(is.finite(B[, j]) & is.finite(W[, j]) & (W[, j] > 0))
      if (!length(ii)) next
      wj <- W[ii, j]
      uj <- wj / mean(wj)
      sj <- sqrt(uj)
      Ag_w <- A[ii, , drop = FALSE] * sj
      bj_w <- B[ii, j] * sj
      center_w <- rowMeans(Ag_w)
      den <- sum((bj_w - center_w)^2)
      if (den <= .Machine$double.eps * max(1, sum(bj_w^2))) { score[j] <- 0; next }
      ref_disp_w <- mean(colSums(sweep(Ag_w, 1L, center_w, `-`)^2))
      den_reg <- den + centroid_ridge * ref_disp_w
      if (ncol(A) == 1) score[j] <- sqrt(den / max(den_reg, .Machine$double.eps)) else {
        f <- cpp_pgnnls_batch(Ag_w, matrix(bj_w, ncol = 1L), sum_to_one = TRUE,
                              tol = tol, max_iter = 10000L)
        num <- sum((bj_w - as.vector(Ag_w %*% f$estimates[, 1L]))^2)
        score[j] <- sqrt(max(0, min(num, den)) / max(den_reg, .Machine$double.eps))
      }
    }
    return(score)
  }
  for (g in .group_samples_by_missingness(B)) {
    ii <- g$probe_indices
    if (!length(ii)) next
    Ag <- A[ii, , drop = FALSE]
    center <- rowMeans(Ag)
    ref_disp <- mean(colSums(sweep(Ag, 1L, center, `-`)^2))
    for (j in g$sample_indices) {
      b <- B[ii, j]; den <- sum((b - center)^2)
      if (den <= .Machine$double.eps * max(1, sum(b^2))) { score[j] <- 0; next }
      den_reg <- den + centroid_ridge * ref_disp
      if (ncol(A) == 1) score[j] <- sqrt(den / max(den_reg, .Machine$double.eps)) else {
        f <- cpp_pgnnls_batch(Ag, matrix(b, ncol = 1L), sum_to_one = TRUE,
                              tol = tol, max_iter = 10000L)
        num <- sum((b - as.vector(Ag %*% f$estimates[, 1L]))^2)
        # An unfinished optimization can always retain its feasible centroid start.
        score[j] <- sqrt(max(0, min(num, den)) / max(den_reg, .Machine$double.eps))
      }
    }
  }
  score
}
