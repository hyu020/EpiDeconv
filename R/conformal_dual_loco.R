.check_sample_cell_matrix <- function(x, label) {
  x <- as.matrix(x)
  if (!is.numeric(x) || !nrow(x) || !ncol(x) || is.null(colnames(x)) ||
      anyDuplicated(colnames(x))) stop(label, " must have unique cell column names.", call. = FALSE)
  x
}

.dual_conformal_scale <- function(cii, oor, mode, null_median) {
  if (mode == "residual") return(matrix(1, nrow(cii), ncol(cii), dimnames = dimnames(cii)))
  s <- sqrt(pmax(cii, 1))
  if (mode == "dual_cii_oor") s <- sweep(s, 1L, pmax(oor / max(null_median, 1e-4), 1), `*`)
  s
}

#' Fit a participant-clustered zero-bootstrap conformal calibrator
#'
#' Calibration samples must be disjoint from deployment participants. Cross-cohort
#' use needs the additional transportability assumption; finite-sample coverage
#' follows from exchangeability of calibration and deployment units, not merely
#' from leaving out a cohort. Scores maximize over each participant's arrays.
#' @param p_hat,y_true Numeric sample-by-cell predictions and observed fractions.
#' @param unit_id Participant identifiers, one per row.
#' @param cii_mat Sample-by-cell information inflation factors.
#' @param s_oor Sample-specific out-of-reference scores.
#' @param null_oor_median Pre-frozen positive OOR null median. Dual scaling requires
#'   it explicitly, so target-cohort data cannot redefine the deployment scale.
#' @param alpha Miscoverage probability.
#' @param scale_mode Dual CII/OOR, CII-only, or unscaled residual scores.
#' @return A MethConformalCalibrator. An unattainable order statistic has an
#'   infinite quantile and produces `[0, 1]` abstention intervals.
#' @export
fit_dual_conformal_calibrator <- function(p_hat, y_true, unit_id,
                                          cii_mat = NULL, s_oor = NULL,
                                          null_oor_median = NULL, alpha = 0.05,
                                          scale_mode = c("dual_cii_oor", "cii_only", "residual")) {
  scale_mode <- match.arg(scale_mode)
  P <- .check_sample_cell_matrix(p_hat, "p_hat")
  Y <- .check_sample_cell_matrix(y_true, "y_true")
  if (!identical(dimnames(P), dimnames(Y)) || !identical(dim(P), dim(Y)) || any(!is.finite(P) | !is.finite(Y)))
    stop("Predictions and truth must be finite and identically aligned.", call. = FALSE)
  if (length(unit_id) != nrow(P) || anyNA(unit_id) || any(!nzchar(as.character(unit_id))))
    stop("unit_id must identify every calibration row.", call. = FALSE)
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1) stop("alpha must lie in (0,1).", call. = FALSE)
  if (is.null(cii_mat)) cii_mat <- matrix(1, nrow(P), ncol(P), dimnames = dimnames(P))
  if (!identical(dim(cii_mat), dim(P))) stop("cii_mat dimensions differ.", call. = FALSE)
  if (!is.null(colnames(cii_mat))) cii_mat <- cii_mat[, colnames(P), drop = FALSE]
  if (is.null(s_oor)) s_oor <- rep(1, nrow(P))
  if (length(s_oor) != nrow(P)) stop("s_oor must match calibration rows.", call. = FALSE)
  if (is.null(null_oor_median) && scale_mode != "dual_cii_oor") null_oor_median <- 1
  if (length(null_oor_median) != 1L || !is.finite(null_oor_median) || null_oor_median <= 0)
    stop("Supply a positive pre-frozen null_oor_median.", call. = FALSE)
  if (any(!is.finite(cii_mat) | cii_mat < 0) || any(!is.finite(s_oor) | s_oor < 0))
    stop("Calibration diagnostics must be finite and nonnegative.", call. = FALSE)
  S <- .dual_conformal_scale(cii_mat, s_oor, scale_mode, null_oor_median)
  units <- unique(as.character(unit_id))
  err <- abs(Y - P) / S
  score_values <- vapply(units, function(u) apply(err[as.character(unit_id) == u, , drop = FALSE], 2L, max), numeric(ncol(P)))
  scores <- t(matrix(score_values, nrow = ncol(P), ncol = length(units)))
  dimnames(scores) <- list(units, colnames(P))
  # Subtract only round-off at an integer boundary, e.g. 20 * 0.95.
  k_star <- ceiling((length(units) + 1L) * (1 - alpha) - 1e-12)
  q <- if (k_star > length(units)) rep(Inf, ncol(P)) else apply(scores, 2L, function(x) sort(x)[k_star])
  q_joint <- if (k_star > length(units)) Inf else sort(apply(scores, 1L, max))[k_star]
  structure(list(q_hat = stats::setNames(q, colnames(P)), q_joint = q_joint,
    alpha = alpha, n_units = length(units), k_star = k_star,
    abstain_global = k_star > length(units), scale_mode = scale_mode,
    null_oor_median = null_oor_median, cell_names = colnames(P),
    calibration_units = units, unit_scores = scores), class = "MethConformalCalibrator")
}

#' Predict intervals from a pre-frozen conformal calibrator
#' @param calibrator A MethConformalCalibrator fitted independently of target truth.
#' @param p_hat_new Numeric sample-by-cell prediction matrix.
#' @param cii_new Sample-by-cell information inflation factors.
#' @param s_oor_new,p_oor_new Per-sample OOR score and calibrated upper-tail probability.
#' @param oor_alpha OOR abstention threshold.
#' @param cii_max CII abstention threshold.
#' @return Sample-by-cell lower, upper, width and abstained matrices. Missing
#'   diagnostics, failed predictions, OOR rejection and excessive CII give `[0, 1]`.
#' @export
predict_dual_conformal_intervals <- function(calibrator, p_hat_new,
                                             cii_new = NULL, s_oor_new = NULL,
                                             p_oor_new = NULL, oor_alpha = 0.01, cii_max = 6) {
  if (!inherits(calibrator, "MethConformalCalibrator")) stop("Invalid calibrator.", call. = FALSE)
  P <- .check_sample_cell_matrix(p_hat_new, "p_hat_new")
  if (!all(colnames(P) %in% calibrator$cell_names)) stop("Uncalibrated target cells.", call. = FALSE)
  if (length(oor_alpha) != 1L || !is.finite(oor_alpha) || oor_alpha <= 0 || oor_alpha >= 1 ||
      length(cii_max) != 1L || !is.finite(cii_max) || cii_max < 1) stop("Invalid diagnostic gates.", call. = FALSE)
  if (is.null(cii_new)) cii_new <- matrix(1, nrow(P), ncol(P), dimnames = dimnames(P))
  if (!identical(dim(cii_new), dim(P))) stop("cii_new dimensions differ.", call. = FALSE)
  if (!is.null(colnames(cii_new))) cii_new <- cii_new[, colnames(P), drop = FALSE]
  if (is.null(s_oor_new)) s_oor_new <- rep(calibrator$null_oor_median, nrow(P))
  if (is.null(p_oor_new)) p_oor_new <- rep(1, nrow(P))
  if (length(s_oor_new) != nrow(P) || length(p_oor_new) != nrow(P)) stop("OOR diagnostics must match rows.", call. = FALSE)
  S <- .dual_conformal_scale(cii_new, s_oor_new, calibrator$scale_mode, calibrator$null_oor_median)
  q <- calibrator$q_hat[colnames(P)]
  hw <- sweep(S, 2L, q, `*`)
  bad_sample <- !is.finite(s_oor_new) | s_oor_new < 0 | !is.finite(p_oor_new) | p_oor_new < oor_alpha | p_oor_new > 1
  abstain <- !is.finite(P) | P < 0 | P > 1 | !is.finite(hw) | !is.finite(cii_new) | cii_new < 0 | cii_new > cii_max |
    matrix(bad_sample, nrow(P), ncol(P))
  lo <- pmax(P - hw, 0); hi <- pmin(P + hw, 1)
  lo[abstain] <- 0; hi[abstain] <- 1
  dimnames(lo) <- dimnames(hi) <- dimnames(abstain) <- dimnames(P)
  list(lower = lo, upper = hi, width = hi - lo, abstained = abstain, q_hat = q)
}
