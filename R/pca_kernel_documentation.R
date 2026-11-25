#' Compiled bitmask-grouped reference PCA and projected-gradient solver
#' @name cpp_pca_pgnnls_subspace_batch
#' @param A Finite probe-by-cell reference matrix.
#' @param B Probe-by-sample beta matrix.
#' @param var_thresh Reference variance fraction retained by PCA.
#' @param sum_to_one Constrain fractions to the simplex.
#' @param group_masks Cache reference SVD per exact observed-probe bitmask.
#' @param min_probes Minimum usable probes per sample.
#' @param tol Projected-gradient tolerance.
#' @param max_iter Maximum optimization iterations.
#' @param max_components Maximum PCA components, or zero for automatic.
#' @return A list containing sample-by-cell estimates and per-sample convergence,
#'   residual, retained-rank and observed-probe diagnostics.
#' @export
NULL
