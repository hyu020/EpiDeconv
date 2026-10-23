hmd_fixture <- function() {
  set.seed(2718)
  X <- matrix(runif(120 * 6, .03, .97), 120, 6,
              dimnames = list(sprintf("cg%08d", seq_len(120)), paste0("Cell", 1:6)))
  truth <- cbind(diag(6), rep(1 / 6, 6), c(.01, .09, .2, .2, .25, .25))
  dimnames(truth) <- list(colnames(X), paste0("Sample", seq_len(ncol(truth))))
  groups <- setNames(rep(c("ParentA", "ParentB", "ParentC"), each = 2), colnames(X))
  reference <- create_hierarchical_reference(create_reference(X, "synthetic_hmd", "synthetic"), groups)
  list(reference = reference, beta = X %*% truth, truth = truth, groups = groups)
}
