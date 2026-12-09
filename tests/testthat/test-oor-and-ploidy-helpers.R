test_that("perturb_beta_for_oor preserves missingness and applies expected shifts", {
  B <- matrix(c(0.2, NA, 0.5, 0.8, 0.3, 0.7), nrow = 3, ncol = 2)
  obs <- perturb_beta_for_oor(B, mode = "observed")
  expect_equal(obs, B)
  str_p <- perturb_beta_for_oor(B, mode = "stretch_pos15")
  expect_equal(is.na(str_p), is.na(B))
  expect_true(all(str_p[!is.na(str_p)] >= 0 & str_p[!is.na(str_p)] <= 1))
  wash <- perturb_beta_for_oor(B, mode = "washout_offset")
  expect_equal(dim(wash), dim(B))
})

test_that("adjust_tme_for_ploidy preserves simplex closure and non-malignant ratios", {
  P_dna <- matrix(
    c(0.60, 0.25, 0.15,
      0.50, 0.30, 0.20),
    nrow = 2, byrow = TRUE,
    dimnames = list(c("S1", "S2"), c("Tumor", "Tcell", "Stromal"))
  )
  P_diploid <- adjust_tme_for_ploidy(P_dna, tumor_col = "Tumor", tumor_ploidy = c(2, 2))
  expect_equal(P_diploid, P_dna, tolerance = 1e-12)
  P_hyper <- adjust_tme_for_ploidy(P_dna, tumor_col = "Tumor", tumor_ploidy = c(4, 3))
  expect_equal(as.numeric(rowSums(P_hyper)), c(1, 1), tolerance = 1e-12)
  expect_equal(
    as.numeric(P_hyper[, "Tcell"] / P_hyper[, "Stromal"]),
    as.numeric(P_dna[, "Tcell"] / P_dna[, "Stromal"]),
    tolerance = 1e-12
  )
})
