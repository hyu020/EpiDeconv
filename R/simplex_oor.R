#' Variational out-of-reference score on observed simplex subspaces
#'
#' The squared residual is minimized over the reference simplex. The reference
#' centroid is feasible, hence 0 <= min SSE / centroid SSE <= 1. Its square root
#' has the same bound. At the exact centroid the score is defined to be zero.
#' @param A Finite probe-by-cell reference matrix.
#' @param B Probe-by-sample matrix; unavailable probes are excluded per sample.
#' @param tol Projected-gradient tolerance.
#' @return Named sample scores in `[0, 1]`, or NA for an empty observed subspace.
#' @export
simplex_oor_score <- function(A, B, tol = 1e-10) {
  A <- as.matrix(A); B <- as.matrix(B)
  if (nrow(A) != nrow(B) || any(!is.finite(A)) || ncol(A) < 1)
    stop("A must be finite and share B's probe rows.", call. = FALSE)
  score <- stats::setNames(rep(NA_real_, ncol(B)), colnames(B))
  for (g in .group_samples_by_missingness(B)) {
    ii <- g$probe_indices
    if (!length(ii)) next
    Ag <- A[ii, , drop = FALSE]
    center <- rowMeans(Ag)
    for (j in g$sample_indices) {
      b <- B[ii, j]; den <- sum((b - center)^2)
      if (den <= .Machine$double.eps * max(1, sum(b^2))) { score[j] <- 0; next }
      if (ncol(A) == 1) score[j] <- 1 else {
        f <- cpp_pgnnls_batch(Ag, matrix(b, ncol = 1L), sum_to_one = TRUE,
                              tol = tol, max_iter = 10000L)
        num <- sum((b - as.vector(Ag %*% f$estimates[, 1L]))^2)
        # An unfinished optimization can always retain its feasible centroid start.
        score[j] <- sqrt(max(0, min(num, den)) / den)
      }
    }
  }
  score
}
