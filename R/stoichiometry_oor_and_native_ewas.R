#' Bidirectional full-composition DNA-mass and cell-count stoichiometry
#' @param estimates Numeric sample-by-compartment simplex matrix.
#' @param tumor_col Name of the malignant compartment.
#' @param tumor_ploidy Positive tumour ploidy, one per sample. Unavailable or
#'   invalid values produce an NA row rather than an uncorrected estimate.
#' @param normal_ploidy Positive normal-compartment ploidy, scalar or per sample.
#' @param direction Convert DNA mass to cell counts, or the inverse.
#' @return A sample-by-compartment matrix with exact compositional closure up
#'   to floating-point precision. Nonmalignant compartment ratios are preserved.
#' @export
adjust_tme_for_ploidy <- function(estimates, tumor_col = "Tumor", tumor_ploidy,
                                  normal_ploidy = 2, direction = c("dna_to_cell", "cell_to_dna")) {
  direction <- match.arg(direction); M <- as.matrix(estimates)
  if (!is.numeric(M) || !tumor_col %in% colnames(M) || length(tumor_ploidy) != nrow(M))
    stop("Supply a named composition and one tumour ploidy per row.", call. = FALSE)
  if (!length(normal_ploidy) %in% c(1L, nrow(M)) || any(!is.finite(normal_ploidy) | normal_ploidy <= 0))
    stop("normal_ploidy must be positive and scalar or sample-specific.", call. = FALSE)
  finite_rows <- rowSums(is.finite(M)) == ncol(M)
  if (any(M[is.finite(M)] < 0) || any(abs(rowSums(M[finite_rows, , drop = FALSE]) - 1) > 1e-8))
    stop("estimates must be nonnegative simplex compositions.", call. = FALSE)
  valid <- finite_rows & is.finite(tumor_ploidy) & tumor_ploidy > 0
  out <- M; out[!valid, ] <- NA_real_
  psi <- matrix(rep(normal_ploidy, length.out = nrow(M)), nrow(M), ncol(M))
  psi[, tumor_col == colnames(M)] <- tumor_ploidy
  if (direction == "dna_to_cell") out[valid, ] <- M[valid, , drop = FALSE] / psi[valid, , drop = FALSE]
  else out[valid, ] <- M[valid, , drop = FALSE] * psi[valid, , drop = FALSE]
  if (any(valid)) out[valid, ] <- out[valid, , drop = FALSE] / rowSums(out[valid, , drop = FALSE])
  out
}

#' Defined technical perturbations for a same-null OOR audit
#' @param B A probe-by-sample beta matrix.
#' @param mode Observed values, 15 percent stretching/compression, or washout plus offset.
#' @return A matrix of the same shape with missingness preserved.
#' @export
perturb_beta_for_oor_audit <- function(B, mode = c("observed", "stretch_pos15", "compress_neg15", "washout_offset")) {
  mode <- match.arg(mode)
  switch(mode, observed = B,
    stretch_pos15 = pmin(pmax(0.5 + 1.15 * (B - 0.5), 0), 1),
    compress_neg15 = pmin(pmax(0.5 + 0.85 * (B - 0.5), 0), 1),
    washout_offset = pmin(pmax(0.35 * B + 0.405, 0), 1))
}

#' QR-based genome-wide complete-case EWAS
#'
#' The caller supplies an autosomal, complete, probe-by-sample response matrix.
#' Collinear nuisance columns are removed after protecting intercept and target.
#' Runtime depends on matrix size, BLAS and hardware; no timing guarantee is made.
#' @param Y_complete Numeric complete probe-by-sample matrix.
#' @param target_vec Numeric target of interest, one per sample.
#' @param covar_mat Optional numeric sample-by-covariate matrix.
#' @return Target effects, standard errors, P and BH Q values, discoveries,
#'   genomic inflation, residual degrees of freedom and retained design columns.
#' @export
fast_qr_ewas <- function(Y_complete, target_vec, covar_mat = NULL) {
  Y <- as.matrix(Y_complete); N <- ncol(Y)
  if (!is.numeric(Y) || any(!is.finite(Y)) || length(target_vec) != N || any(!is.finite(target_vec)))
    stop("Y_complete and target_vec must be finite and aligned.", call. = FALSE)
  X <- cbind(Intercept = rep(1, N), Target = as.numeric(target_vec))
  if (qr(X)$rank != 2L) stop("Target has no variation.", call. = FALSE)
  dropped <- character()
  if (!is.null(covar_mat)) {
    C <- as.matrix(covar_mat)
    if (!is.numeric(C) || nrow(C) != N || any(!is.finite(C))) stop("Invalid covar_mat.", call. = FALSE)
    if (is.null(colnames(C))) colnames(C) <- paste0("Covariate", seq_len(ncol(C)))
    for (j in seq_len(ncol(C))) {
      candidate <- cbind(X, C[, j]); colnames(candidate)[ncol(candidate)] <- colnames(C)[j]
      if (qr(candidate)$rank > ncol(X)) X <- candidate else dropped <- c(dropped, colnames(C)[j])
    }
  }
  df <- N - ncol(X)
  if (df <= 0) stop("No residual degrees of freedom.", call. = FALSE)
  qrX <- qr(X); Q <- qr.Q(qrX); R <- qr.R(qrX)
  Qty <- Y %*% Q
  beta <- t(backsolve(R, t(Qty)))
  # Explicit residuals avoid catastrophic cancellation for nearly constant CpGs.
  residual <- Y - Qty %*% t(Q)
  rss <- rowSums(residual^2)
  se <- sqrt((rss / df) * chol2inv(R)[2L, 2L])
  t_stat <- beta[, 2L] / se
  t_stat[se == 0 & beta[, 2L] == 0] <- 0
  p <- 2 * stats::pt(-abs(t_stat), df)
  q <- stats::p.adjust(p, "BH")
  names(p) <- names(q) <- names(se) <- rownames(Y)
  list(beta = stats::setNames(beta[, 2L], rownames(Y)), se = se,
    p_value = p, q_value = q, fdr_hits = which(q < 0.05),
    lambda_gc = stats::median(t_stat^2, na.rm = TRUE) / stats::qchisq(0.5, 1),
    df_residual = df, design_columns = colnames(X), dropped_covariates = dropped)
}
