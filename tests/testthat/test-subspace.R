subspace_fixture <- function(p = 96L, n = 7L) {
  set.seed(44)
  A <- matrix(runif(p * 3, .05, .95), p, 3,
    dimnames = list(paste0("cg", seq_len(p)), c("A", "B", "C")))
  truth <- matrix(rexp(3 * n), 3, n,
    dimnames = list(colnames(A), paste0("S", seq_len(n))))
  truth <- sweep(truth, 2, colSums(truth), "/")
  B <- A %*% truth
  B[9:16, 2:3] <- NA_real_
  B[33:40, 4] <- NA_real_
  list(A = A, B = B, truth = truth,
    ref = create_reference(A, "toy", "synthetic"))
}

test_that("packed masks preserve NUL bytes and eight-probe boundaries", {
  x <- subspace_fixture(97)
  x$B[1:8, 1] <- NA
  x$B[9:16, 2] <- NA
  g <- EpiDeconv:::.group_samples_by_missingness(x$B)
  expect_equal(length(g), 4L)
  expect_identical(unname(g[[1]]$probe_indices), 9:97)
  expect_identical(sort(unlist(lapply(g, `[[`, "sample_indices"))), 1:7)
  for (z in g) expect_true(all(is.finite(x$B[z$probe_indices, z$sample_indices])))
})

test_that("sample subspaces isolate failures and preserve all ten backends", {
  x <- subspace_fixture()
  methods <- c("pgnnls", "pca_pgnnls", "ols", "ridge", "bvls", "lasso",
    "elastic_net", "epidish_rpc", "epidish_cp", "epidish_cbs")
  for (m in methods) {
    if (!isTRUE(method_info(m)$runnable)) next
    batch <- deconvolve(x$B, x$ref, method = m)
    for (j in c(1, 2, 4)) {
      one <- deconvolve(x$B[, j, drop = FALSE], x$ref, method = m)
      expect_true(max(abs(batch$estimates[, j] - one$estimates[, 1])) < 1e-15,
        info = paste(m, j))
    }
  }
  bad <- x$B
  bad[1:90, 1] <- NA
  fit <- deconvolve(bad, x$ref)
  expect_true(all(is.na(fit$estimates[, 1])))
  expect_true(all(is.finite(fit$estimates[, -1])))
  expect_error(deconvolve(x$B, x$ref, na_action = "fail"), "Missing")
  cc <- deconvolve(x$B, x$ref, na_action = "cohort_complete")
  expect_equal(length(cc$common_probes), 80L)
})

test_that("compiled subspaces match R and fixed-width chunks", {
  x <- subspace_fixture()
  cpp <- deconvolve(x$B, x$ref, engine = "cpp", tol = 1e-11)
  r <- deconvolve(x$B, x$ref, engine = "R", tol = 1e-11)
  expect_equal(cpp$estimates, r$estimates, tolerance = 1e-8)
  expect_true(all(vapply(cpp$convergence, `[[`, logical(1), "converged")))
  reversed <- deconvolve(x$B[, 7:1], x$ref)
  normal <- deconvolve(x$B, x$ref)
  expect_lt(max(abs(normal$estimates - reversed$estimates[, 7:1])), 1e-15)
})

test_that("FIR and CII obey nested information ordering and variance algebra", {
  x <- subspace_fixture()
  B <- x$B[, rep(1, 3), drop = FALSE]
  colnames(B) <- c("full", "partial", "less")
  B[1:8, 2:3] <- NA
  B[9:16, 3] <- NA
  d <- diagnose_missingness(B, x$ref)
  expect_true(all(diff(d$sample_summary$fir) <= 1e-10))
  expect_true(all(apply(d$cii_matrix, 1, function(z) all(diff(z) >= -1e-8))))
  expect_equal(unname(d$cii_matrix[, 1]), rep(1, 3), tolerance = 1e-8)
  sig <- function(A) crossprod(scale(A, scale = FALSE)) + diag(1e-10, 3)
  ratio <- diag(solve(sig(x$A[-(1:8), ]))) / diag(solve(sig(x$A)))
  expect_equal(unname(d$cii_matrix[, 2]), unname(ratio), tolerance = 1e-7)
  r <- EpiDeconv:::.r_subspace_identifiability_fallback(x$A, B)
  expect_equal(unname(d$cii_matrix), unname(r$cii_matrix), tolerance = 1e-6)
  structural <- diagnose_missingness(B[-(1:8), , drop = FALSE], x$ref)
  expect_equal(structural$sample_summary$fir[1], d$sample_summary$fir[2], tolerance = 1e-8)
})

test_that("PCA projection closes the simplex and decomposes residual energy", {
  x <- subspace_fixture()
  f <- deconvolve(x$B, x$ref, method = "pca_pgnnls", variance_explained = 1)
  expect_true(all(f$estimates >= 0))
  expect_equal(unname(colSums(f$estimates)), rep(1, 7), tolerance = 1e-12)
  expect_lt(max(abs(f$estimates - x$truth)), 1e-5)
  expect_error(deconvolve(x$B, x$ref, method = "pca_pgnnls", max_components = 0), "positive")
  expect_error(deconvolve(x$B, x$ref, method = "pca_pgnnls", variance_explained = 2), "variance")
  expect_equal(method_support_summary(FALSE)$supported_independent_backends, 18)
})

test_that("CBS frozen tuning is applied per sample and survives bootstrap", {
  skip_if_not_installed("EpiDISH")
  x <- subspace_fixture()
  nu <- stats::setNames(rep(c(.25, .75), length.out = ncol(x$B)), colnames(x$B))
  f <- deconvolve(x$B, x$ref, method = "epidish_cbs", cbs_nu_by_sample = nu)
  expect_equal(f$backend_nu_by_sample, nu)
  for (j in c(1, 2)) {
    one <- deconvolve(x$B[, j, drop = FALSE], x$ref, method = "epidish_cbs", nu.v = nu[[j]])
    expect_equal(f$estimates[, j], one$estimates[, 1], tolerance = 1e-15)
  }
  b <- bootstrap_deconvolution(x$B, x$ref, method = "epidish_cbs", n_boot = 3,
    progress = FALSE)
  expect_equal(b$reused_cbs_nu_by_sample, b$point$backend_nu_by_sample)
})

test_that("joint configuration selection gates OOR and invalid compositions", {
  x <- subspace_fixture()
  rec <- recommend_configuration(x$B, list(toy = x$ref), methods = c("pgnnls", "pca_pgnnls"))
  ans <- select_best_configuration(x$B, list(toy = x$ref), rec)
  expect_false(ans$abstained)
  oor <- select_best_configuration(x$B, list(toy = x$ref), rec,
    calibration_oor = list(toy = rep(-1, 200)))
  expect_true(oor$abstained)
  expect_true(all(grepl("oor", oor$ranking$reason)))
  wrong <- x$ref
  wrong$tissue <- "adult blood"
  pre <- recommend_configuration(x$B, list(wrong), methods = "pgnnls", tumour = TRUE)
  expect_false(any(pre$pre_gate_pass))
  expect_error(select_best_configuration(x$B, list(toy = x$ref), rec, oor_alpha = 2), "oor_alpha")
})

test_that("conformal calibration uses finite-sample ranks and disjoint held-out truth", {
  set.seed(8)
  make_boot <- function(n) {
    mid <- matrix(runif(2*n, .2, .8), 2, n,
      dimnames = list(c("A", "B"), paste0("S", seq_len(n))))
    structure(list(lower = mid - .01, upper = mid + .01,
      point = list(sum_to_one = TRUE)), class = "MethDeconvBootstrap")
  }
  b <- make_boot(400)
  y <- (b$lower + b$upper)/2 + matrix(rnorm(800, sd = .03), 2)
  out <- calibrate_intervals_conformal(b, y, boot_test = b)
  expect_gt(min(out$cell_factors), 1)
  expect_identical(dimnames(out$calibrated_test$lower), dimnames(b$lower))
  expect_gte(mean(y >= out$calibrated_test$lower & y <= out$calibrated_test$upper), .94)
  little <- make_boot(3)
  small <- calibrate_intervals_conformal(little, (little$lower + little$upper)/2,
    boot_test = little)
  expect_true(all(is.infinite(small$cell_factors)))
  expect_true(all(small$calibrated_test$lower == 0))
  expect_true(all(small$calibrated_test$upper == 1))
  clustered <- calibrate_intervals_conformal(b, y,
    cluster_id = rep(seq_len(200), each = 2))
  expect_equal(clustered$n_calibration_units, 200L)
  expect_error(calibrate_intervals_conformal(b, y, conf = 1), "conf")
})

test_that("MethylResolver receives beta semantics and returns one absolute composition", {
  skip_if_not_installed("MethylResolver")
  x <- subspace_fixture()
  B <- x$A %*% x$truth
  testthat::local_mocked_bindings(MethylResolver = function(methylMix, betaPrime,
      outputPath, outputName, ...) {
    expect_false(betaPrime)
    out <- data.frame(RMSE1 = .01, R1 = .9, RMSE2 = .02, R2 = .8,
      A = .2, B = .3, C = .5, abs_A = .1, abs_B = .15, abs_C = .25,
      Purity = .5)
    out <- out[rep(1L, ncol(methylMix)), , drop = FALSE]
    rownames(out) <- colnames(methylMix)
    utils::write.table(out, paste0(outputPath, outputName, ".txt"), sep = "\t")
  }, .package = "MethylResolver")
  f <- deconvolve_methylresolver(B, reference = x$A, absolute = TRUE)
  expect_setequal(rownames(f$estimates), c("abs_A", "abs_B", "abs_C", "Purity"))
  expect_equal(unname(colSums(f$estimates)), rep(1, ncol(B)), tolerance = 1e-12)
})

test_that("offline Houseman reference objects resolve in a local environment", {
  skip_if_not_installed("FlowSorted.Blood.EPIC")
  reference <- structure(list(marker = "cached"), class = "RGChannelSet")
  testthat::local_mocked_bindings(read_idat = function(...) {
    structure(list(), class = "RGChannelSet")
  }, .package = "EpiDeconv")
  testthat::local_mocked_bindings(estimateCellCounts2 = function(rgSet,
      referenceset, ...) {
    expect_identical(get(referenceset), reference)
    matrix(c(.3, .7, .4, .6), 2, byrow = TRUE,
      dimnames = list(c("S1", "S2"), c("A", "B")))
  }, .package = "FlowSorted.Blood.EPIC")
  f <- deconvolve_houseman_idat("unused", referenceset = reference,
    allow_download = FALSE)
  expect_identical(dim(f$estimates), c(2L, 2L))
  expect_equal(unname(colSums(f$estimates)), c(1, 1))
})


test_that("adaptive C++17 subspace dispatch switches at |G| <= 0.5 N and preserves bitwise parity", {
  set.seed(130)
  p <- 120L; n <- 40L
  A <- matrix(runif(p * 4L, 0.05, 0.95), p, 4L,
    dimnames = list(paste0("cg", seq_len(p)), c("B", "CD4", "CD8", "Mono")))
  ref <- create_reference(A, "multi_gen", "adult blood")
  W <- matrix(rexp(4L * n), 4L, n,
    dimnames = list(colnames(A), paste0("S", seq_len(n))))
  W <- sweep(W, 2L, colSums(W), "/")
  B_low <- A %*% W
  # Simulate 3-platform recurrence (450K, EPICv1, EPICv2 -> |G| = 3 <= 0.5 * 40)
  B_low[1:15, 1:14] <- NA_real_
  B_low[16:30, 15:28] <- NA_real_

  B_high <- A %*% W
  # Simulate high-entropy per-sample QC masks (|G| = 40 > 0.5 * 40)
  for (j in seq_len(n)) B_high[sample.int(p, 8L), j] <- NA_real_

  for (m in c("pgnnls", "pca_pgnnls")) {
    f_ad_low <- deconvolve(B_low, ref, method = m, mask_dispatch = "adaptive")
    f_gr_low <- deconvolve(B_low, ref, method = m, mask_dispatch = "grouped")
    f_ug_low <- deconvolve(B_low, ref, method = m, mask_dispatch = "ungrouped")
    expect_identical(f_ad_low$mask_dispatch, "grouped")
    expect_equal(f_ad_low$unique_mask_groups, 3L)
    expect_equal(max(abs(f_ad_low$estimates - f_gr_low$estimates)), 0)
    expect_equal(max(abs(f_ad_low$estimates - f_ug_low$estimates)), 0)

    f_ad_hi <- deconvolve(B_high, ref, method = m, mask_dispatch = "adaptive")
    f_gr_hi <- deconvolve(B_high, ref, method = m, mask_dispatch = "grouped")
    f_ug_hi <- deconvolve(B_high, ref, method = m, mask_dispatch = "ungrouped")
    expect_identical(f_ad_hi$mask_dispatch, "ungrouped")
    expect_equal(max(abs(f_ad_hi$estimates - f_gr_hi$estimates)), 0)
    expect_equal(max(abs(f_ad_hi$estimates - f_ug_hi$estimates)), 0)
  }
})
