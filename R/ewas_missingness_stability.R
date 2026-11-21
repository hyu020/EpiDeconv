#' Evaluate EWAS discovery stability for alternative deconvolution covariates
#'
#' Fits the same exposure and background covariates to a fixed, complete set of
#' methylation outcomes under alternative cell-fraction adjustments. Named
#' covariates and exposures are aligned strictly by unique sample identifiers.
#'
#' @param methylation Probe-by-sample numeric outcome matrix.
#' @param exposure Numeric exposure vector aligned to samples.
#' @param base_covariates Sample-by-covariate matrix; may have zero columns.
#' @param baseline_cell_covariates Baseline sample-by-cell-covariate matrix.
#' @param alternative_cell_covariates Named list of aligned alternative matrices.
#' @param fdr_level Benjamini-Hochberg discovery threshold (default `0.05`).
#' @param familywise_level Bonferroni familywise error threshold (default `0.05`).
#' @return A `data.frame` with covariate drift, discovery-status flips (`fdr_flip_count`,
#'   `fdr_gained`, `fdr_lost`), and Jaccard indices; attributes contain aligned
#'   P values and the evaluated probe universe.
#' @examples
#' set.seed(1)
#' ids <- paste0("S", seq_len(30))
#' Y <- matrix(rnorm(300), nrow = 10, ncol = 30,
#'             dimnames = list(paste0("cg", seq_len(10)), ids))
#' ex <- stats::setNames(rnorm(30), ids)
#' base <- matrix(numeric(), nrow = 30, ncol = 0, dimnames = list(ids, NULL))
#' cells <- matrix(runif(30), nrow = 30, ncol = 1, dimnames = list(ids, "Bcell"))
#' evaluate_ewas_missingness_stability(Y, ex, base, cells, list(same = cells))
#' @export
evaluate_ewas_missingness_stability <- function(
    methylation, exposure, base_covariates, baseline_cell_covariates,
    alternative_cell_covariates, fdr_level = 0.05, familywise_level = 0.05) {
  Y <- as.matrix(methylation)
  base <- as.matrix(base_covariates)
  cells <- as.matrix(baseline_cell_covariates)
  ids <- colnames(Y)
  align_rows <- function(z, label) {
    z <- as.matrix(z)
    if (!is.null(ids) && !is.null(rownames(z))) {
      if (anyDuplicated(ids) || anyDuplicated(rownames(z)) || !setequal(ids, rownames(z)))
        stop(label, " sample identifiers must match the outcomes uniquely.", call. = FALSE)
      z <- z[ids, , drop = FALSE]
    }
    z
  }
  base <- align_rows(base, "Background covariates")
  cells <- align_rows(cells, "Cell covariates")
  alternative_cell_covariates <- lapply(alternative_cell_covariates, align_rows, label = "Alternative covariates")
  if (!is.null(ids) && !is.null(names(exposure))) {
    if (anyDuplicated(names(exposure)) || !setequal(ids, names(exposure)))
      stop("Exposure sample identifiers must match outcomes uniquely.", call. = FALSE)
    exposure <- exposure[ids]
  }
  n <- ncol(Y)
  if (!is.numeric(Y) || length(exposure) != n || nrow(base) != n || nrow(cells) != n)
    stop("Outcome samples, exposure and covariates must align.", call. = FALSE)
  if (!is.list(alternative_cell_covariates) || !length(alternative_cell_covariates) ||
      is.null(names(alternative_cell_covariates)))
    stop("alternative_cell_covariates must be a named non-empty list.", call. = FALSE)
  if (any(!is.finite(c(exposure, base, cells))))
    stop("Exposure and covariates must be finite.", call. = FALSE)
  if (any(!is.finite(c(fdr_level, familywise_level))) ||
      any(c(fdr_level, familywise_level) <= 0 | c(fdr_level, familywise_level) >= 1))
    stop("Discovery thresholds must lie in (0, 1).", call. = FALSE)
  keep <- rowSums(is.finite(Y)) == n
  Y <- t(Y[keep, , drop = FALSE])
  if (!ncol(Y)) stop("No complete outcome probes remain.", call. = FALSE)
  pvalues <- function(C) {
    C <- as.matrix(C)
    if (!identical(dim(C), dim(cells)) || any(!is.finite(C)))
      stop("Alternative covariates must have the baseline dimensions and be finite.", call. = FALSE)
    X <- cbind(1, base, C, exposure)
    q <- qr(X, tol = 1e-10)
    if (q$rank != ncol(X)) stop("EWAS design is rank deficient.", call. = FALSE)
    df <- nrow(X) - q$rank
    if (df < 1L) stop("EWAS design has no residual degrees of freedom.", call. = FALSE)
    coef <- qr.coef(q, Y)
    res <- qr.resid(q, Y)
    inv <- chol2inv(qr.R(q))
    pos <- match(ncol(X), q$pivot)
    se <- sqrt(pmax(inv[pos, pos] * colSums(res^2) / df, .Machine$double.xmin))
    2 * stats::pt(-abs(coef[nrow(coef), ] / se), df = df)
  }
  p0 <- pvalues(cells)
  f0 <- stats::p.adjust(p0, "BH") < fdr_level
  b0 <- p0 < familywise_level / ncol(Y)
  pv <- list(baseline = p0)
  jac <- function(a, b) if (!any(a | b)) 1 else sum(a & b) / sum(a | b)
  rows <- lapply(names(alternative_cell_covariates), function(policy) {
    alt <- as.matrix(alternative_cell_covariates[[policy]])
    p <- pvalues(alt)
    pv[[policy]] <<- p
    f <- stats::p.adjust(p, "BH") < fdr_level
    b <- p < familywise_level / ncol(Y)
    data.frame(
      policy = policy, n_samples = n, n_cpg_evaluated = ncol(Y),
      max_covariate_drift = max(abs(alt - cells)),
      fdr_flip_count = sum(f != f0),
      fdr_gained = sum(f & !f0),
      fdr_lost = sum(!f & f0),
      fdr_flip_pct = 100 * mean(f != f0),
      baseline_fdr_discoveries = sum(f0),
      alternative_fdr_discoveries = sum(f),
      fdr_jaccard = jac(f0, f),
      bonferroni_jaccard = jac(b0, b),
      max_delta_neglog10p = max(abs(log10(pmax(p, 1e-300)) - log10(pmax(p0, 1e-300))))
    )
  })
  out <- do.call(rbind, rows)
  attr(out, "p_values") <- pv
  attr(out, "probe_universe") <- colnames(Y)
  out
}
