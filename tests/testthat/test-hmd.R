test_that("HMD preserves the reference-scale mixture and parent equations", {
  a <- hmd_fixture()
  fit <- deconvolve(a$beta, a$reference, "hmd")
  expect_s3_class(fit, "MethDeconvResult")
  expect_equal(fit$estimates, a$truth, tolerance = 1e-7)
  expect_true(all(vapply(fit$convergence, function(z) z$converged, logical(1))))
  G <- EpiDeconvHub:::.hmd_group_matrix(a$groups)
  expect_equal(G %*% fit$estimates, fit$parent_estimates, tolerance = 1e-8)
  expect_equal(G %*% fit$reported_contributions + fit$unresolved_mass,
               fit$parent_estimates, tolerance = 1e-8)
  expect_true(all(is.na(fit$quantitative_estimates)))
  expect_equal(fit$reporting_status, "not_calibrated")
  expect_true(all(fit$reported_contributions == 0))
  expect_true(any(fit$node_results$status == "FINE_FINGERPRINT_SCORE"))
})

test_that("named mapping and supplied partial or zero parents preserve masses", {
  a <- hmd_fixture()
  p <- matrix(.2, 3, 8, dimnames = list(c("ParentA", "ParentB", "ParentC"), colnames(a$beta)))
  p[, 1] <- 0
  fit <- deconvolve_hmd(a$beta, a$reference, groups = rev(a$groups),
                        parent_estimates = p[3:1, 8:1])
  expect_equal(colSums(fit$estimates), colSums(p), tolerance = 1e-8)
  expect_equal(unname(fit$estimates[, 1]), rep(0, 6))
  expect_equal(fit$parent_strategy, "supplied")
  expect_false(fit$sum_to_one)
  expect_error(deconvolve_hmd(a$beta, a$reference, groups = unname(a$groups)), "named")
  p[1, 1] <- -1
  expect_error(deconvolve_hmd(a$beta, a$reference, parent_estimates = p), "non-negative")
  expect_error(deconvolve(a$beta, a$reference, "hmd", coefficient_policy = "simplex"), "fixed-parent")
})

test_that("the constrained fallback solves the same weighted problem", {
  a <- hmd_fixture()
  w <- setNames(seq(.2, 2, length.out = nrow(a$beta)), rownames(a$beta))
  q <- deconvolve_hmd(a$beta, a$reference, weights = w, lambda = .001)
  pg <- deconvolve_hmd(a$beta, a$reference, weights = w, lambda = .001,
                       solver = "projected_gradient")
  expect_equal(q$estimates, pg$estimates, tolerance = 1e-6)
  expect_true(all(pg$numerical_diagnostics$mass_error <= 1e-8))
  expect_true(all(pg$numerical_diagnostics$KKT_relative <= 1e-6))
})

test_that("missing probes affect only their sample", {
  a <- hmd_fixture()
  a$beta[1:110, 1] <- NA_real_
  a$beta[1:5, 2] <- NA_real_
  fit <- deconvolve_hmd(a$beta, a$reference)
  expect_true(all(is.na(fit$estimates[, 1])))
  expect_true(all(is.finite(fit$estimates[, -1])))
  expect_equal(fit$numerical_diagnostics$status[1], "INSUFFICIENT_PROBES")
  expect_true(all(fit$node_results$status[fit$node_results$sample == "Sample1"] == "FULL_ABSTAIN_OOD"))
  oor <- diagnose_oor(a$beta, fit, a$reference)
  expect_true(is.na(oor$oor_score[1]))
})

test_that("tiny positive parents remain finite under the constrained fallback", {
  project <- EpiDeconvHub:::.hmd_simplex
  expect_equal(sum(project(c(-.2, -.4), 1e-30)) / 1e-30, 1, tolerance = 1e-12)
  a <- hmd_fixture()
  p <- matrix(c(.4, 1e-30, .6), 3, 1,
    dimnames = list(c("ParentA", "ParentB", "ParentC"), "Sample1"))
  fit <- deconvolve_hmd(a$beta[, 1, drop = FALSE], a$reference,
    parent_estimates = p, solver = "projected_gradient")
  expect_true(all(is.finite(fit$estimates)))
  expect_equal(sum(fit$estimates[3:4, 1]) / 1e-30, 1, tolerance = 1e-8)
  expect_true(fit$convergence[[1]]$converged)
})

test_that("duplicate children retain feasible parents without a uniqueness claim", {
  a <- hmd_fixture()
  X <- cbind(a$reference$matrix, Copy = a$reference$matrix[, 1])
  r <- create_hierarchical_reference(create_reference(X, "duplicate", "synthetic"),
                                     c(a$groups, Copy = "ParentA"))
  fit <- deconvolve_hmd(a$beta, r)
  expect_true(all(is.finite(fit$estimates)))
  expect_true(max(fit$numerical_diagnostics$mass_error) < 1e-8)
  expect_true(max(fit$residual_rmse) < 1e-6)
})

test_that("training gates retain a parent ledger and reject a mismatched reference", {
  a <- hmd_fixture()
  cal <- calibrate_hmd_reporting(a$beta, a$reference, a$truth, specimen = "blood")
  fit <- deconvolve_hmd(a$beta, a$reference, reporting_calibration = cal, specimen = "blood")
  G <- EpiDeconvHub:::.hmd_group_matrix(a$groups)
  expect_true(all(cal$n_null > 0))
  expect_equal(G %*% fit$reported_contributions + fit$unresolved_mass,
               fit$parent_estimates, tolerance = 1e-8)
  expect_true(all(is.na(fit$quantitative_estimates)))
  expect_error(deconvolve_hmd(a$beta, a$reference, reporting_calibration = cal), "does not match")
  r <- a$reference
  r$matrix[1, 1] <- r$matrix[1, 1] + .001
  expect_error(deconvolve_hmd(a$beta, r, reporting_calibration = cal, specimen = "blood"), "does not match")
})

test_that("physical quantities need matching calibration and LoQ", {
  a <- hmd_fixture()
  cap <- data.frame(node = c("Cell1", "ParentA"), reference_id = a$reference$id,
    specimen = "blood", platform = "unknown", denominator = "within_reference",
    status = c("QUANTITATIVE_FINE", "QUANTITATIVE_PARENT"),
    physical_validated = TRUE, lod = .02, loq = .1)
  fit <- deconvolve_hmd(a$beta, a$reference, capability = cap, specimen = "blood")
  expect_true(is.finite(fit$quantitative_estimates[1, 1]))
  expect_true(is.na(fit$quantitative_estimates[1, 8]))
  expect_true(any(grepl("BELOW_LOD", fit$node_results$flags)))
  expect_true(any(fit$node_results$status == "QUANTITATIVE_PARENT"))
  expect_true(all(is.na(fit$quantitative_estimates[-1, ])))
  cap$physical_validated <- FALSE
  uncal <- deconvolve_hmd(a$beta, a$reference, capability = cap, specimen = "blood")
  expect_true(all(is.na(uncal$quantitative_estimates)))
  cap$physical_validated <- TRUE
  mismatch <- deconvolve_hmd(a$beta, a$reference, capability = cap, specimen = "PBMC")
  expect_true(all(is.na(mismatch$quantitative_estimates)))
})

test_that("OOD abstention keeps raw allocations and the unresolved mass", {
  a <- hmd_fixture()
  fit <- deconvolve_hmd(a$beta + .00001, a$reference, ood_cutoff = 0)
  expect_true(all(is.finite(fit$estimates)))
  expect_true(all(fit$node_results$status == "FULL_ABSTAIN_OOD"))
  expect_equal(fit$unresolved_mass, fit$parent_estimates, tolerance = 1e-8)
  expect_true(all(is.na(fit$quantitative_estimates)))
})

test_that("multi-method, recommendations and bootstrap use the hierarchy", {
  a <- hmd_fixture()
  fits <- deconvolve_many(a$beta, a$reference, methods = c("hmd", "pgnnls"),
    method_args = list(hmd = list(lambda = .001)))
  expect_true(all(vapply(fits, inherits, logical(1), "MethDeconvResult")))
  rec <- recommend_deconvolution(a$beta, reference = a$reference)
  expect_true("hmd" %in% rec$method)
  expect_equal(method_info("hmd")$independent_backend, TRUE)
  w <- setNames(rep(1, nrow(a$beta)), rownames(a$beta))
  boot <- bootstrap_deconvolution(a$beta, a$reference, method = "hmd", n_boot = 3,
                                  progress = FALSE, weights = w, min_retention = .5)
  expect_equal(boot$n_success, 3)
  expect_equal(boot$interval_target, "ungated_profile_contribution")
  file <- tempfile(fileext = ".html")
  write_qc_report(fits$hmd, a$reference, file)
  expect_match(paste(readLines(file), collapse = ""), "Unresolved model mass")
})

test_that("parent physical quantities enforce valid limits and preserve raw mass", {
  a <- hmd_fixture()
  cap <- data.frame(node = "ParentA", node_level = "parent", reference_id = a$reference$id,
    specimen = "blood", platform = "unknown", denominator = "within_reference",
    status = "QUANTITATIVE_PARENT", physical_validated = TRUE, lod = .1, loq = .3)
  fit <- deconvolve_hmd(a$beta, a$reference, capability = cap, specimen = "blood")
  nodes <- subset(fit$node_results, node_level == "parent" & node == "ParentA")
  expect_equal(nodes$raw_estimate, unname(fit$parent_estimates["ParentA", ]))
  below <- nodes$raw_estimate < cap$loq
  expect_true(all(is.na(nodes$quantitative_estimate[below])))
  expect_true(all(grepl("BELOW_LOQ", nodes$flags[below])))
  expect_true(all(grepl("BELOW_LOD", nodes$flags[nodes$raw_estimate < cap$lod])))
  expect_equal(nodes$quantitative_estimate[!below], nodes$raw_estimate[!below])
  cap$loq <- .05
  invalid <- deconvolve_hmd(a$beta, a$reference, capability = cap, specimen = "blood")
  expect_true(all(is.na(subset(invalid$node_results, node_level == "parent")$quantitative_estimate)))
})

test_that("bootstrap retains valid samples and counts only converged draws", {
  a <- hmd_fixture()
  bad <- a$beta
  bad[, 1] <- NA_real_
  boot <- bootstrap_deconvolution(bad, a$reference, method = "hmd", n_boot = 3,
    seed = 27, progress = FALSE)
  expect_equal(boot$n_success, 0)
  expect_equal(unname(boot$n_success_by_sample), c(0, rep(3, 7)))
  expect_true(all(is.na(boot$draws[, 1, ])))
  expect_true(all(is.finite(boot$draws[, -1, ])))
  expect_true(all(boot$sample_failures[1, ] == "INSUFFICIENT_PROBES"))
  expect_true(all(is.na(boot$sample_failures[-1, ])))
  expect_true(all(is.na(boot$lower[, 1])))
  expect_true(all(is.finite(boot$lower[, -1])))
})

test_that("bootstrap excludes numerical uncertainty even when estimates are finite", {
  a <- hmd_fixture()
  mixed <- a$beta[, 8, drop = FALSE]
  expect_error(bootstrap_deconvolution(mixed, a$reference, method = "hmd",
    solver = "projected_gradient", max_iter = 1, n_boot = 3,
    seed = 9, progress = FALSE), "No finite, converged")
})
