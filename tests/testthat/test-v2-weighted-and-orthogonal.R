test_that("v2.0 weighted C++17 engines preserve exact backward parity and R equivalence", {
  set.seed(20261209L)
  P <- 80L; K <- 5L; N <- 10L
  A <- matrix(runif(P * K, 0.05, 0.95), nrow = P, ncol = K,
              dimnames = list(sprintf("cg%06d", seq_len(P)), paste0("Cell", seq_len(K))))
  ref <- create_reference(A, id = "v2_ref", tissue = "blood")

  P_true <- matrix(rexp(K * N), nrow = K, ncol = N,
                   dimnames = list(colnames(A), paste0("S", seq_len(N))))
  P_true <- sweep(P_true, 2L, colSums(P_true), "/")
  B <- pmin(pmax(A %*% P_true + matrix(rnorm(P * N, sd = 0.015), P, N), 0), 1)
  dimnames(B) <- list(rownames(A), colnames(P_true))
  for (j in seq_len(N)) {
    drop_idx <- sample(seq_len(P), size = 12L)
    B[drop_idx, j] <- NA_real_
  }

  # 1. Exact bit-level / 1e-14 parity when all active weights equal 1
  W_ones <- ifelse(is.finite(B), 1.0, 0.0)
  f_pg_unw <- deconvolve(B, ref, method = "pgnnls", min_probes = 20L, min_retention = 0.2)
  f_pg_w1  <- deconvolve(B, ref, method = "pgnnls", weights = W_ones, min_probes = 20L, min_retention = 0.2)
  expect_lt(max(abs(f_pg_unw$estimates - f_pg_w1$estimates)), 1e-14)

  f_pca_unw <- deconvolve(B, ref, method = "pca_pgnnls", min_probes = 20L, min_retention = 0.2)
  f_pca_w1  <- deconvolve(B, ref, method = "pca_pgnnls", weights = W_ones, min_probes = 20L, min_retention = 0.2)
  expect_lt(max(abs(f_pca_unw$estimates - f_pca_w1$estimates)), 1e-13)

  # 2. Continuous random precision weights: C++17 vs pure R engine equivalence (< 1e-12)
  Cov <- matrix(sample(c(0L, 1L, 2L, 5L, 12L, 30L, 80L), P * N, replace = TRUE), P, N,
                dimnames = dimnames(B))
  Cov[!is.finite(B)] <- 0L
  # Ensure >= 30 covered loci per sample
  for (j in seq_len(N)) {
    ok <- which(is.finite(B[, j]))
    Cov[ok[1:40], j] <- sample(2:45, 40, replace = TRUE)
  }
  M_cnt <- matrix(0L, P, N, dimnames = dimnames(B))
  pos <- Cov > 0L & is.finite(B)
  M_cnt[pos] <- rbinom(sum(pos), size = Cov[pos], prob = pmin(pmax(B[pos], 0), 1))

  seq_eb <- as_meth_seq_input(M_cnt, Cov, weight_mode = "eb_var", phi = 0.03, ref_depth = 30)
  expect_s3_class(seq_eb, "MethSeqInput")
  expect_s3_class(seq_eb, "MethArrayInput")

  fit_pg_cpp <- deconvolve(seq_eb, ref, method = "pgnnls", engine = "cpp", min_probes = 15L, min_retention = 0.15)
  fit_pg_r   <- deconvolve(seq_eb, ref, method = "pgnnls", engine = "R",   min_probes = 15L, min_retention = 0.15)
  expect_lt(max(abs(fit_pg_cpp$estimates - fit_pg_r$estimates)), 1e-11)

  fit_pca_cpp <- deconvolve(seq_eb, ref, method = "pca_pgnnls", engine = "cpp", min_probes = 15L, min_retention = 0.15)
  fit_pca_r   <- deconvolve(seq_eb, ref, method = "pca_pgnnls", engine = "R",   min_probes = 15L, min_retention = 0.15)
  expect_lt(max(abs(fit_pca_cpp$estimates - fit_pca_r$estimates)), 1e-8)

  # 3. Scale invariance of estimates to multiplying a sample's weights by 0.01 or 1000
  W_scaled <- seq_eb$weights
  W_scaled[, 1] <- W_scaled[, 1] * 0.01
  W_scaled[, 2] <- W_scaled[, 2] * 1000.0
  fit_scaled <- deconvolve(seq_eb$beta, ref, method = "pgnnls", weights = W_scaled,
                           min_probes = 15L, min_retention = 0.15)
  expect_lt(max(abs(fit_scaled$estimates - fit_pg_cpp$estimates)), 1e-12)

  # 4. Zero cohort-expansion drift & permutation invariance
  perm <- rev(seq_len(N))
  seq_perm <- as_meth_seq_input(M_cnt[, perm], Cov[, perm], weight_mode = "eb_var")
  fit_perm <- deconvolve(seq_perm, ref, method = "pca_pgnnls", min_probes = 15L, min_retention = 0.15)
  expect_equal(fit_perm$estimates[, colnames(M_cnt)], fit_pca_cpp$estimates, tolerance = 1e-15)

  M_extra <- cbind(M_cnt, matrix(rbinom(P * 15L, 5L, 0.4), P, 15L,
                                 dimnames = list(rownames(M_cnt), paste0("EX", 1:15))))
  Cov_extra <- cbind(Cov, matrix(5L, P, 15L, dimnames = list(rownames(Cov), paste0("EX", 1:15))))
  seq_exp <- as_meth_seq_input(M_extra, Cov_extra, weight_mode = "eb_var")
  fit_exp <- deconvolve(seq_exp, ref, method = "pgnnls", min_probes = 15L, min_retention = 0.15)
  expect_identical(fit_exp$estimates[, seq_len(N)], fit_pg_cpp$estimates)
})

test_that("v2.0 weighted CII, shape CII, Kish P_eff, and boundary checks satisfy exact algebra", {
  set.seed(42L)
  P <- 60L; K <- 4L
  A <- matrix(runif(P * K, 0.05, 0.95), nrow = P, ncol = K,
              dimnames = list(sprintf("cg%06d", seq_len(P)), paste0("C", seq_len(K))))
  ref <- create_reference(A, id = "cii_w_ref", tissue = "blood")
  B_full <- cbind(S1 = A[, 1], S2 = A[, 2])

  # Binary 1 weights with ref_weight = 1 reproduce unweighted CII and P_eff = P
  W_full <- matrix(1.0, P, 2L, dimnames = dimnames(B_full))
  d_unw <- diagnose_missingness(B_full, ref)
  d_w1  <- diagnose_missingness(B_full, ref, weights = W_full, ref_weight = 1.0)
  expect_equal(d_w1$cii_matrix, d_unw$cii_matrix, tolerance = 1e-10)
  expect_equal(d_w1$sample_summary$effective_probes, c(P, P), tolerance = 1e-12)

  # Halving uniform weights doubles weighted CII (up to ridge 1e-10) while shape CII stays 1
  d_half <- diagnose_missingness(B_full, ref, weights = 0.5 * W_full, ref_weight = 1.0)
  expect_equal(unname(d_half$cii_matrix), matrix(2.0, K, 2L), tolerance = 1e-5)
  expect_equal(unname(d_half$cii_shape_matrix), matrix(1.0, K, 2L), tolerance = 1e-8)

  # Extreme single-locus dominating weight collapses Kish P_eff toward 1
  W_dom <- W_full
  W_dom[1, 1] <- 1e6
  d_dom <- diagnose_missingness(B_full, ref, weights = W_dom, ref_weight = 1.0)
  expect_lt(d_dom$sample_summary$effective_probes[1], 1.01)

  # C++ vs R fallback parity on weighted CII
  W_rand <- matrix(runif(P * 2L, 0.2, 3.0), P, 2L, dimnames = dimnames(B_full))
  B_part <- B_full; B_part[1:10, 2] <- NA_real_; W_rand[1:10, 2] <- 0.0
  d_cpp <- diagnose_missingness(B_part, ref, weights = W_rand, ref_weight = 2.0)
  d_r   <- EpiDeconv:::.r_weighted_subspace_identifiability_fallback(A, B_part, W_rand, ref_weight = 2.0)
  expect_equal(unname(d_cpp$cii_matrix), unname(d_r$cii_matrix), tolerance = 1e-7)
  expect_equal(d_cpp$sample_summary$effective_probes, d_r$p_eff, tolerance = 1e-10)

  # Boundary and invalid input interception
  expect_error(as_meth_seq_input(matrix(5, 2, 1, dimnames = list(c("a", "b"), "s")),
                                 matrix(3, 2, 1, dimnames = list(c("a", "b"), "s"))),
               "exceed")
  expect_error(compute_precision_weights(custom_weights = matrix(-1, 2, 1), weight_mode = "custom"),
               "non-negative")

  # All-zero coverage sample returns graceful NA estimate without crashing
  M_zero <- cbind(S_ok = round(A[, 1] * 20), S_zero = rep(0L, P))
  C_zero <- cbind(S_ok = rep(20L, P), S_zero = rep(0L, P))
  rownames(M_zero) <- rownames(C_zero) <- rownames(A)
  seq_z <- as_meth_seq_input(M_zero, C_zero, weight_mode = "capped_cov")
  fit_z <- deconvolve(seq_z, ref, method = "pgnnls", min_probes = 10L, min_retention = 0.1)
  expect_true(all(is.finite(fit_z$estimates[, "S_ok"])))
  expect_true(all(is.na(fit_z$estimates[, "S_zero"])))
})

test_that("v2.0 wgbstools .beta binary parser handles uint8 > 127 without signed overflow", {
  tmp1 <- tempfile(fileext = ".hg38.beta")
  tmp2 <- tempfile(fileext = ".hg38.beta")
  on.exit(unlink(c(tmp1, tmp2)), add = TRUE)

  # 5 CpG records (10 bytes): test cov = 200 and m = 185 (> 127 int8 boundary!) and cov = 0
  rec1 <- as.raw(c(2L, 10L,   0L, 0L,   185L, 200L,   15L, 30L,   250L, 255L))
  rec2 <- as.raw(c(8L, 10L,   1L, 1L,   10L,  200L,   0L,  0L,    128L, 250L))
  writeBin(rec1, tmp1)
  writeBin(rec2, tmp2)

  # Request out-of-order 1-based indices c(5, 1, 3, 2) to verify sort-seek restoration
  seq_b <- read_wgbstools_beta(
    files = c(tmp1, tmp2),
    cpg_indices = c(5L, 1L, 3L, 2L),
    feature_ids = c("cg_idx5", "cg_idx1", "cg_idx3", "cg_idx2"),
    sample_ids = c("DonorA", "DonorB"),
    weight_mode = "capped_cov",
    cov_cap = 30
  )
  expect_equal(unname(seq_b$methylated[, "DonorA"]), c(250, 2, 185, 0))
  expect_equal(unname(seq_b$coverage[, "DonorA"]),   c(255, 10, 200, 0))
  expect_equal(unname(seq_b$methylated[, "DonorB"]), c(128, 8, 10, 1))
  expect_equal(unname(seq_b$coverage[, "DonorB"]),   c(250, 10, 200, 1))
  expect_true(is.na(seq_b$beta["cg_idx2", "DonorA"]))
  expect_equal(seq_b$beta["cg_idx3", "DonorA"], 185 / 200, tolerance = 1e-12)
  expect_error(read_wgbstools_beta(tmp1, cpg_indices = 6L), "exceeds")
})

test_that("v2.0 orthogonal probe-offset calibration and WES-free ploidy bounds obey exact theorems", {
  set.seed(99L)
  P <- 50L; K <- 3L; N_cal <- 20L
  A <- matrix(runif(P * K, 0.15, 0.85), P, K,
              dimnames = list(paste0("cg", seq_len(P)), c("Tumor", "Tcell", "Stromal")))
  ref <- create_reference(A, id = "orth_ref", tissue = "tumour")
  P_cal <- matrix(rexp(K * N_cal), K, N_cal, dimnames = list(colnames(A), paste0("W1_", seq_len(N_cal))))
  P_cal <- sweep(P_cal, 2L, colSums(P_cal), "/")
  delta <- rnorm(P, mean = 0.02, sd = 0.03)
  B_cal <- pmin(pmax(sweep(A %*% P_cal, 1L, delta, "+"), 0), 1)
  B_cal[1, 3:N_cal] <- NA_real_ # Probe 1 < min_obs = 5 -> must remain 0

  r_orth <- fit_probe_offset(B_cal, ref, method = "pca_pgnnls", min_obs = 5L,
                             min_probes = 15L, min_retention = 0.2, orthogonal = TRUE)
  expect_true(isTRUE(attr(r_orth, "orthogonal")))
  expect_equal(unname(r_orth[1]), 0.0)
  # Exact full-reference column-space orthogonality: A^T r_perp == 0!
  expect_lt(max(abs(as.numeric(crossprod(A, r_orth)))), 1e-12)

  # Consequence: on complete unmasked profiles, unconstrained OLS proportions change by 0!
  B_new <- pmin(pmax(A %*% P_cal[, 1:4] + 0.01, 0), 1)
  f_ols_raw  <- deconvolve(B_new, ref, method = "ols", min_probes = 15L)
  f_ols_orth <- deconvolve(B_new, ref, method = "ols", probe_offset = r_orth, min_probes = 15L)
  expect_lt(max(abs(f_ols_raw$estimates - f_ols_orth$estimates)), 1e-12)

  # WES-free ploidy sensitivity bounds
  est_dna <- t(P_cal[, 1:5])
  bnd <- ploidy_sensitivity_bounds(est_dna, tumor_col = "Tumor", ploidy_range = c(2, 4))
  expect_true(all(bnd$lower <= bnd$midpoint + 1e-15))
  expect_true(all(bnd$midpoint <= bnd$upper + 1e-15))
  expect_equal(unname(rowSums(bnd$midpoint)), rep(1.0, 5L), tolerance = 1e-12)
  # Non-malignant Tcell / Stromal ratio is invariant across lower, midpoint, and upper bounds
  expect_equal(bnd$lower[, "Tcell"] / bnd$lower[, "Stromal"],
               bnd$upper[, "Tcell"] / bnd$upper[, "Stromal"], tolerance = 1e-12)

  # Dispersion-regularized simplex_oor_score eliminates noisy-centroid discontinuity
  set.seed(123L)
  B_noisy_cent <- pmin(pmax(matrix(rowMeans(A), nrow = P, ncol = 10L) +
                            matrix(rnorm(P * 10L, sd = 0.005), P, 10L), 0), 1)
  dimnames(B_noisy_cent) <- list(rownames(A), paste0("NC", 1:10))
  sc_unreg <- simplex_oor_score(A, B_noisy_cent, centroid_ridge = 0)
  sc_reg   <- simplex_oor_score(A, B_noisy_cent, centroid_ridge = 0.05)
  expect_gt(median(sc_unreg), 0.85)
  expect_lt(median(sc_reg), 0.25)
})
