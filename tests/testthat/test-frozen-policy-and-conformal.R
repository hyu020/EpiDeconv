test_that("cpp_pgnnls_subspace_batch group_masks=FALSE matches grouped output exactly", {
  x <- synthetic_blood_fixture()
  B <- x$B
  B[1:12, 1:4] <- NA_real_
  B[20:30, 5:6] <- NA_real_
  B[40:105, 12] <- NA_real_
  grp <- EpiDeconvHub:::cpp_pgnnls_subspace_batch(x$A, B, nrow(x$A), group_masks = TRUE)
  ungrp <- EpiDeconvHub:::cpp_pgnnls_subspace_batch(x$A, B, nrow(x$A), group_masks = FALSE)
  expect_lt(grp$unique_mask_groups, ungrp$unique_mask_groups)
  expect_equal(ungrp$unique_mask_groups, 11L)
  expect_true(all(is.na(grp$estimates[, 12])))
  expect_true(all(is.na(ungrp$estimates[, 12])))
  expect_lt(max(abs(grp$estimates[, 1:11] - ungrp$estimates[, 1:11])), 1e-13)
})

test_that("frozen policy and sample_diagnostic weighting provide strict end-to-end sample invariance", {
  x <- synthetic_blood_fixture()
  B_pilot <- x$B[, 1:6, drop = FALSE]
  cand_methods <- c("pgnnls", "pca_pgnnls", "ridge")
  if (requireNamespace("EpiDISH", quietly = TRUE)) {
    cand_methods <- c(cand_methods, "epidish_rpc")
  }
  sel <- select_best_configuration(
    B_pilot, list(IDOL = x$ref),
    methods = cand_methods,
    tissue = "adult blood", ensemble = TRUE
  )
  pol_fixed <- freeze_deconv_policy(sel, references = list(IDOL = x$ref))
  pol_local <- freeze_deconv_policy(
    paste0("IDOL::", cand_methods),
    references = list(IDOL = x$ref),
    weights = "sample_diagnostic"
  )

  B_test <- x$B[, 7:12, drop = FALSE]
  B_test[1:15, 2] <- NA_real_
  B_test[20:40, 4] <- NA_real_
  B_extra <- cbind(B_test, failed = rep(NA_real_, nrow(B_test)), corrupted = rep(0.95, nrow(B_test)))
  B_extra[1:80, "corrupted"] <- NA_real_

  for (pol in list(pol_fixed, pol_local)) {
    res_base <- deconvolve_frozen(B_test, pol)
    res_aug <- deconvolve_frozen(B_extra, pol)
    res_perm <- deconvolve_frozen(B_test[, 6:1, drop = FALSE], pol)
    expect_lt(max(abs(res_base$estimates - res_aug$estimates[, colnames(B_test)])), 1e-14)
    expect_lt(max(abs(res_base$estimates - res_perm$estimates[, colnames(B_test)])), 1e-14)
    for (j in seq_len(ncol(B_test))) {
      one <- deconvolve_frozen(B_test[, j, drop = FALSE], pol)
      expect_lt(max(abs(res_base$estimates[, j] - one$estimates[, 1])), 1e-14)
    }
    expect_true(all(is.na(res_aug$estimates[, "failed"])))
    expect_true(all(is.na(res_aug$estimates[, "corrupted"])))
  }

  sel2 <- select_best_configuration(
    B_test, list(IDOL = x$ref),
    methods = cand_methods,
    tissue = "adult blood"
  )
  ens_sd <- ensemble_admissible_configurations(sel2, weighting = "sample_diagnostic")
  expect_identical(ens_sd$weighting, "sample_diagnostic")
  expect_identical(dim(ens_sd$sample_weights), c(nrow(sel2$ranking[sel2$ranking$eligible, ]), ncol(B_test)))
  expect_equal(unname(colSums(ens_sd$sample_weights)), rep(1, ncol(B_test)), tolerance = 1e-12)
})

test_that("lasso and elastic_net are invariant to RNG seed state and probe row permutations", {
  skip_if_not_installed("glmnet")
  x <- synthetic_blood_fixture()
  set.seed(101)
  fit_l1 <- deconvolve(x$B[, 1:4], x$ref, method = "lasso")
  fit_e1 <- deconvolve(x$B[, 1:4], x$ref, method = "elastic_net")
  set.seed(99999)
  perm_rows <- sample(nrow(x$B))
  fit_l2 <- deconvolve(x$B[perm_rows, 1:4], x$ref, method = "lasso")
  fit_e2 <- deconvolve(x$B[perm_rows, 1:4], x$ref, method = "elastic_net")
  expect_equal(fit_l1$estimates, fit_l2$estimates, tolerance = 1e-14)
  expect_equal(fit_e1$estimates, fit_e2$estimates, tolerance = 1e-14)
})

test_that("calibrate_point_intervals_conformal handles absolute, CII-scaled, and small-n abstention", {
  set.seed(2026)
  cells <- c("Bcell", "CD4T", "CD8T")
  pred_cal <- matrix(runif(3 * 25, 0.1, 0.5), 3, 25, dimnames = list(cells, paste0("S", 1:25)))
  truth_cal <- pred_cal + matrix(rnorm(3 * 25, 0, 0.03), 3, 25, dimnames = dimnames(pred_cal))
  pred_test <- matrix(runif(3 * 10, 0.1, 0.5), 3, 10, dimnames = list(cells, paste0("T", 1:10)))

  small_cal <- calibrate_point_intervals_conformal(
    pred_cal[, 1:10], truth_cal[, 1:10], pred_test = pred_test, conf = 0.95
  )
  expect_true(all(is.infinite(small_cal$cell_quantiles)))
  expect_true(all(small_cal$calibrated_test$lower == 0))
  expect_true(all(small_cal$calibrated_test$upper == 1))

  abs_cal <- calibrate_point_intervals_conformal(
    pred_cal, truth_cal, pred_test = pred_test, conf = 0.95
  )
  expect_identical(abs_cal$calibration_mode, "absolute_residual")
  expect_true(all(is.finite(abs_cal$cell_quantiles)))
  expect_true(all(abs_cal$calibrated_test$lower >= 0 & abs_cal$calibrated_test$upper <= 1))

  scale_cal <- matrix(1.2, 3, 25, dimnames = dimnames(pred_cal))
  scale_test <- matrix(2.5, 3, 10, dimnames = dimnames(pred_test))
  scaled_cal <- calibrate_point_intervals_conformal(
    pred_cal, truth_cal, pred_test = pred_test, conf = 0.95,
    scale_cal = scale_cal, scale_test = scale_test, clip_unit = FALSE
  )
  expect_identical(scaled_cal$calibration_mode, "scaled_residual")
  w_abs <- abs_cal$calibrated_test$upper - abs_cal$calibrated_test$lower
  w_scaled <- scaled_cal$calibrated_test$upper - scaled_cal$calibrated_test$lower
  expect_true(mean(w_scaled) > mean(w_abs))
})

test_that("adjust_purity_for_ploidy is exact and invertible", {
  p_cell <- c(a = 0.2, b = 0.6, c = 0.9, d = NA_real_)
  psi <- c(3.5, 4.0, 2.0, 3.0)
  p_dna <- adjust_purity_for_ploidy(p_cell, psi, direction = "cell_to_dna")
  expect_true(p_dna[["a"]] > p_cell[["a"]])
  expect_true(p_dna[["b"]] > p_cell[["b"]])
  expect_equal(p_dna[["c"]], p_cell[["c"]], tolerance = 1e-15)
  expect_true(is.na(p_dna[["d"]]))
  p_back <- adjust_purity_for_ploidy(p_dna, psi, direction = "dna_to_cell")
  expect_equal(p_back[1:3], p_cell[1:3], tolerance = 1e-15)
  expect_true(is.na(adjust_purity_for_ploidy(0.5, 0)))
  expect_error(adjust_purity_for_ploidy(0.5, 2, normal_ploidy = 0), "positive")
})
