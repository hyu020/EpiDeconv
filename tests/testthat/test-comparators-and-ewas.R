test_that("explicit incomplete target cells preserve absolute composition mass", {
  x <- synthetic_blood_fixture()
  f1 <- deconvolve(x$B, x$ref)
  f2 <- f1
  f2$estimates <- x$P * 0.9
  f2$estimates["Gran", ] <- f2$estimates["Gran", ] + 0.1
  rank <- data.frame(
    config_id = c("a", "b"), reference_id = "IDOL", eligible = TRUE,
    near_tie = TRUE, probe_retention = 1, median_fir = 1,
    residual_rmse = c(0.1, 0.2), median_max_cii = 1
  )
  obj <- structure(list(
    abstained = FALSE, selected_result = f1, ranking = rank,
    all_results = list(a = f1, b = f2)
  ), class = "MethConfigSelection")
  for (policy in c("equal", "diagnostic_weighted")) {
    w <- if (policy == "equal") c(0.5, 0.5) else c(2 / 3, 1 / 3)
    for (size in 1:5) {
      target <- rownames(x$P)[seq_len(size)]
      fit <- ensemble_admissible_configurations(obj, weighting = policy, user_target_cells = target)
      want <- w[1] * f1$estimates[target, , drop = FALSE] + w[2] * f2$estimates[target, , drop = FALSE]
      expect_equal(fit$estimates, want, tolerance = 1e-14)
      expect_true(all(colSums(fit$estimates) < 1))
      expect_false(fit$sum_to_one)
      expect_equal(unname(fit$ensemble_weights), w)
      expect_identical(rownames(fit$estimates), target)
    }
  }
  obj$user_target_cells <- rownames(x$P)[1:5]
  fit <- ensemble_admissible_configurations(obj, weighting = "equal")
  expect_identical(rownames(fit$estimates), obj$user_target_cells)
})

test_that("development-only platform priors cannot borrow unmatched 450K panels or held-out cohorts", {
  dat <- expand.grid(
    dataset = c("GSE167998", "GSE182379"), platform = c("450K", "EPICv1"),
    reference_id = c("IDOL", "centDHS"), method = c("pgnnls", "ridge"),
    stringsAsFactors = FALSE
  )
  dat$tissue <- "adult blood"
  dat$resolution <- "broad"
  dat$macro_rmse <- ifelse(
    dat$platform == "EPICv1",
    ifelse(dat$reference_id == "IDOL", 0.1, 0.2),
    ifelse(dat$reference_id == "IDOL", 0.8, 0.01)
  )
  model <- calibrate_configuration_recommender(dat)
  look <- EpiDeconvHub:::.lookup_configuration_error
  for (p in c("EPICv1", "epic", "EPICv2", "epic_v2")) {
    hit <- look(model, "adult blood", p, FALSE, "IDOL")
    expect_equal(hit$table$mean_error, c(0.1, 0.1))
    expect_match(hit$context, "EPICv1")
  }
  hit <- look(model, "adult blood", "unknown", FALSE, "IDOL")
  expect_equal(hit$table$mean_error, c(0.45, 0.45))
  hit <- look(model, "adult blood", "450K", FALSE, "IDOL")
  expect_equal(hit$table$mean_error, c(0.8, 0.8))
  legacy <- model
  legacy$platform_configuration_table <- NULL
  expect_equal(nrow(look(legacy, "adult blood", "EPICv1", FALSE, "IDOL")$table), 0L)
  expect_equal(nrow(look(legacy, "adult blood", "EPICv2", FALSE, "IDOL")$table), 0L)
  expect_equal(look(legacy, "adult blood", "unknown", FALSE, "IDOL")$table$mean_error, c(0.45, 0.45))
  only450 <- calibrate_configuration_recommender(dat[dat$platform == "450K", ])
  expect_equal(nrow(look(only450, "adult blood", "EPICv1", FALSE, "IDOL")$table), 0L)
  for (ds in c("GSE110554", "GSE112618", "GSE180683", "HCV59")) {
    leaked <- dat
    leaked$dataset[1] <- ds
    expect_error(calibrate_configuration_recommender(leaked), "external validation")
  }
  bad_role <- dat
  bad_role$role <- "validation"
  expect_error(calibrate_configuration_recommender(bad_role), "development")
  expect_error(calibrate_configuration_recommender(dat[, setdiff(names(dat), "dataset")]), "dataset")
  expect_true(isTRUE(formals(recommend_configuration)$match_platform))
  expect_true(isTRUE(formals(select_best_configuration)$match_platform))
  x <- synthetic_blood_fixture()
  rec <- recommend_configuration(
    read_methylation(x$B, platform = "EPICv2"), x$ref,
    methods = c("pgnnls", "ridge"), tissue = "adult blood", benchmark_model = model
  )
  expect_true(all(rec$benchmark_error == 0.1))
  expect_true(all(grepl("EPICv1_proxy", rec$benchmark_context)))
  sel <- select_best_configuration(
    read_methylation(x$B, platform = "EPICv2"), x$ref,
    benchmark_model = model, tissue = "adult blood",
    user_target_cells = rownames(x$P)[1:5], ensemble = TRUE
  )
  expect_identical(sel$user_target_cells, rownames(x$P)[1:5])
  expect_identical(rownames(sel$ensemble_result$estimates), sel$user_target_cells)
  expect_true(all(colSums(sel$ensemble_result$estimates) < 1))
})

test_that("reference KNN imputes each sample independently of membership and order", {
  x <- synthetic_blood_fixture()
  B <- x$B
  for (j in seq_len(ncol(B))) B[seq(j, 120, by = 13), j] <- NA_real_
  batch <- impute_single_sample_reference_knn(B, x$ref)$beta
  rev <- impute_single_sample_reference_knn(B[, 12:1], x$ref)$beta
  expect_identical(batch, rev[, 12:1])
  for (j in seq_len(ncol(B))) {
    one <- impute_single_sample_reference_knn(B[, j, drop = FALSE], x$ref)$beta
    expect_identical(batch[, j, drop = FALSE], one)
    obs <- is.finite(B[, j])
    expect_identical(batch[obs, j], B[obs, j])
    expect_true(all(is.finite(batch[, j])))
    expect_true(all(batch[, j] >= 0 & batch[, j] <= 1))
  }
  expect_error(impute_single_sample_reference_knn(B, x$ref, 0), "positive integer")
})

test_that("all four residual scores use the exact same observed sample subspace", {
  x <- synthetic_blood_fixture()
  B <- x$B
  B[1:9, 2] <- NA
  B[11:37, 3] <- NA
  B[41:53, 4] <- NA
  fit <- deconvolve(B, x$ref)
  fit$estimates <- x$P * 0.85
  comp <- diagnose_oor_comparators(B, fit, x$ref)
  pred <- x$A %*% fit$estimates
  ref_mean <- rowMeans(x$A)
  for (j in 1:12) {
    ok <- is.finite(B[, j])
    z <- B[ok, j]
    pr <- pred[ok, j]
    rm <- ref_mean[ok]
    sse <- sum((z - pr)^2)
    expect_equal(comp$observed_probes[j], sum(ok))
    expect_equal(comp$cetygo_rmse[j], sqrt(sse / sum(ok)), tolerance = 1e-14)
    expect_equal(comp$oor_score[j], sqrt(sse / sum((z - rm)^2)), tolerance = 1e-14)
    expect_equal(comp$one_minus_r2[j], sse / sum((z - mean(z))^2), tolerance = 1e-14)
    expected <- deviance(lm(pr ~ rm + z)) / deviance(lm(pr ~ rm))
    expect_equal(comp$one_minus_partial_r2[j], expected, tolerance = 1e-12)
  }
  calibrated <- diagnose_oor_comparators(B, fit, x$ref, calibration = comp)
  for (j in 1:12) {
    expect_equal(calibrated$oor_empirical_p[j], (1 + sum(comp$oor_score >= comp$oor_score[j])) / 13)
    expect_equal(calibrated$r2_empirical_p[j], (1 + sum(comp$one_minus_r2 >= comp$one_minus_r2[j])) / 13)
  }
})

test_that("EWAS stability aligns named inputs by identity and preserves sample-subspace discovery lists", {
  set.seed(69)
  n <- 80L
  ex <- rnorm(n)
  base <- matrix(rnorm(n), n, 1)
  cells <- matrix(rnorm(n * 2), n, 2)
  Y <- matrix(rnorm(600 * n), 600, n)
  Y[1:20, ] <- Y[1:20, ] + rep(2 * ex, each = 20)
  out <- evaluate_ewas_missingness_stability(
    Y, ex, base, cells,
    list(sample_subspace = cells, cohort_complete = cells + matrix(rnorm(n * 2), n, 2))
  )
  ss <- out[out$policy == "sample_subspace", ]
  expect_identical(ss$fdr_flip_count, 0L)
  expect_identical(ss$fdr_gained, 0L)
  expect_identical(ss$fdr_lost, 0L)
  expect_equal(ss$fdr_flip_pct, 0)
  expect_equal(ss$max_covariate_drift, 0)
  expect_equal(ss$max_delta_neglog10p, 0)
  expect_equal(ss$bonferroni_jaccard, 1)
  pv <- attr(out, "p_values")
  expect_identical(pv$baseline, pv$sample_subspace)
  expect_true(all(is.finite(pv$cohort_complete)))
  for (i in c(1, 7, 100, 600)) {
    lmfit <- lm(Y[i, ] ~ base + cells + ex)
    expect_equal(unname(pv$baseline[i]), unname(coef(summary(lmfit))["ex", 4]), tolerance = 1e-12)
  }
  expect_error(
    evaluate_ewas_missingness_stability(Y, ex, base, cells, list(bad = cells[, 1, drop = FALSE])),
    "baseline dimensions"
  )

  set.seed(52)
  n2 <- 40L
  ids <- paste0("person", seq_len(n2))
  Y2 <- matrix(rnorm(n2 * 10), 10, n2, dimnames = list(paste0("cg", 1:10), ids))
  ex2 <- stats::setNames(rnorm(n2), ids)
  cells2 <- matrix(runif(n2), n2, 1, dimnames = list(ids, "cell"))
  base2 <- matrix(numeric(), n2, 0, dimnames = list(ids, NULL))
  z <- evaluate_ewas_missingness_stability(
    Y2, ex2, base2, cells2,
    list(reordered = cells2[n2:1, , drop = FALSE])
  )
  expect_equal(z$max_covariate_drift, 0)
  expect_equal(z$fdr_flip_count, 0)
  bad <- cells2
  rownames(bad)[1] <- "unmatched"
  expect_error(
    evaluate_ewas_missingness_stability(Y2, ex2, base2, cells2, list(bad = bad)),
    "identifiers"
  )
})
