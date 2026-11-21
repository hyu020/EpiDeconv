synthetic_blood_fixture <- function() {
  set.seed(508)
  A <- matrix(
    runif(120 * 6, 0.05, 0.95), 120, 6,
    dimnames = list(
      paste0("cg", seq_len(120)),
      c("Bcell", "CD4T", "CD8T", "NK", "Mono", "Gran")
    )
  )
  P <- matrix(rexp(6 * 12), 6, 12,
              dimnames = list(colnames(A), paste0("s", 1:12)))
  P <- sweep(P, 2, colSums(P), "/")
  list(
    A = A, P = P, B = A %*% P,
    ref = create_reference(
      A, "IDOL", "adult blood",
      c("450K", "EPICv1", "EPICv2", "unknown")
    )
  )
}
