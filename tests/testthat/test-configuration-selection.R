test_that("unnamed reference lists work throughout configuration selection", {
  x <- synthetic_blood_fixture()
  refs <- list(x$ref)
  rec <- recommend_configuration(x$B, refs, methods = "pgnnls", tissue = "adult blood")
  selected <- select_best_configuration(x$B, refs, rec)
  expect_false(selected$abstained)
  expect_lt(max(abs(selected$selected_result$estimates - x$P)), 1e-6)
  expect_error(recommend_configuration(x$B, list(x$ref, x$ref)), "unique")
  expect_error(select_best_configuration(x$B, list(x$ref, x$ref)), "unique")
})

test_that("ensembles preserve requested alias labels and absolute subset mass", {
  x <- synthetic_blood_fixture()
  colnames(x$A)[1] <- "B"
  rownames(x$P)[1] <- "B"
  ref <- create_reference(x$A, "alias-example", "adult blood")
  rec <- recommend_configuration(x$B, ref, methods = "pgnnls", tissue = "adult blood")
  sel <- select_best_configuration(x$B, ref, rec)
  full <- ensemble_admissible_configurations(sel, weighting = "equal")
  expect_equal(full$estimates, sel$selected_result$estimates, tolerance = 1e-14)
  subset <- ensemble_admissible_configurations(sel, user_target_cells = c("B", "CD4T"))
  expect_identical(rownames(subset$estimates), c("B", "CD4T"))
  expect_equal(subset$estimates, full$estimates[c("B", "CD4T"), ], tolerance = 1e-14)
  expect_true(all(colSums(subset$estimates) < 1))
  expect_error(ensemble_admissible_configurations(sel, user_target_cells = c("B", "B")), "unique")
  expect_error(ensemble_admissible_configurations(sel, user_target_cells = c("B", "Bcell")), "alias")
})

test_that("bundled configuration priors reproduce published development summaries and allow custom cohorts", {
  model <- load_frozen_recommender("configuration")
  expect_s3_class(model, "EpiDeconvRecommendationModel")
  expect_setequal(
    model$development_datasets,
    c("GSE167998", "GSE182379", "GSE77797", "GSE127824", "GSE180970")
  )
  expect_false(model$external_truth_used)
  path <- system.file("extdata", "configuration_development_metrics.tsv", package = "EpiDeconvHub")
  metrics <- read.delim(path)
  rebuilt <- calibrate_configuration_recommender(metrics)
  for (field in c("table", "platform_configuration_table", "configuration_table")) {
    original <- model[[field]]
    regenerated <- rebuilt[[field]]
    keys <- setdiff(names(original), c("mean_error", "benchmark_rank"))
    key <- function(tab) do.call(paste, c(tab[keys], sep = "|"))
    expect_setequal(key(original), key(regenerated))
    idx <- match(key(original), key(regenerated))
    expect_equal(original$mean_error, regenerated$mean_error[idx], tolerance = 1e-14)
  }
  custom_df <- data.frame(
    dataset = c("UserCohort_1", "UserCohort_2"),
    tissue = c("adult blood", "adult blood"),
    platform = c("EPICv1", "EPICv1"),
    resolution = c("broad", "broad"),
    reference_id = c("IDOL", "IDOL"),
    method = c("pgnnls", "pca_pgnnls"),
    macro_rmse = c(0.025, 0.021)
  )
  custom_model <- calibrate_configuration_recommender(custom_df)
  expect_setequal(custom_model$development_datasets, c("UserCohort_1", "UserCohort_2"))
  expect_error(load_frozen_recommender("external"), "arg")
})

test_that("single leading configuration stays inside requested scope and isolates constituent diagnostics", {
  x <- synthetic_blood_fixture()
  f <- deconvolve(x$B, x$ref)
  other <- f
  other$estimates <- f$estimates * 0.9
  r <- data.frame(
    config_id = c("a", "b"), reference_id = c("r1", "r2"),
    eligible = TRUE, near_tie = c(TRUE, FALSE), probe_retention = 1,
    median_fir = 1, median_max_cii = 1, residual_rmse = 0.1
  )
  s <- structure(list(
    ranking = r, selected_result = f,
    all_results = list(a = f, b = other), abstained = FALSE
  ), class = "MethConfigSelection")
  e <- ensemble_admissible_configurations(s, weighting = "equal")
  expect_identical(e$constituent_configs, "a")
  s$ranking$near_tie <- FALSE
  expect_identical(ensemble_admissible_configurations(s)$constituent_configs, "a")
  s$ranking$near_tie <- c(TRUE, FALSE)
  expect_equal(e$estimates, f$estimates, tolerance = 1e-10)
  expect_true(all(is.na(e$residual_rmse)))
  expect_null(e$diagnostics)
  expect_length(e$constituent_diagnostics, 1L)
  expect_error(diagnose_oor(x$B, e, x$ref), "constituent")
  expect_error(diagnose_oor_comparators(x$B, e, x$ref), "constituent")
  s$ranking$near_tie <- TRUE
  rownames(other$estimates)[rownames(other$estimates) == "CD4T"] <- "CD4Tnv"
  s$all_results$b <- other
  e <- ensemble_admissible_configurations(s, weighting = "equal")
  expect_identical(e$constituent_configs, "a")
})

test_that("a failed array does not discard a configuration's usable samples across all weighting modes", {
  x <- synthetic_blood_fixture()
  B <- cbind(x$B, failed = NA_real_)
  rec <- recommend_configuration(B, x$ref, methods = c("pgnnls", "pca_pgnnls"), tissue = "adult blood")
  s <- select_best_configuration(B, x$ref, rec)
  expect_false(s$abstained)
  expect_false(tail(s$selected_result$selection_sample_eligible, 1L))
  for (wm in c("diagnostic_weighted", "equal", "sample_diagnostic")) {
    e <- ensemble_admissible_configurations(s, weighting = wm)
    expect_true(all(is.na(e$estimates[, "failed"])))
    expect_true(all(is.finite(e$estimates[, colnames(x$B)])))
    expect_false(e$sample_eligible[["failed"]])
  }
})
