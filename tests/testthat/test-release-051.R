test_that("unnamed reference lists work throughout configuration selection", {
  x <- v05_fixture()
  refs <- list(x$ref)
  rec <- recommend_configuration(x$B, refs, methods = "pgnnls", tissue = "adult blood")
  selected <- select_best_configuration(x$B, refs, rec)
  expect_false(selected$abstained)
  expect_lt(max(abs(selected$selected_result$estimates - x$P)), 1e-6)
  expect_error(recommend_configuration(x$B, list(x$ref, x$ref)), "unique")
  expect_error(select_best_configuration(x$B, list(x$ref, x$ref)), "unique")
})

test_that("ensembles preserve requested alias labels and absolute subset mass", {
  x <- v05_fixture()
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

test_that("bundled configuration priors reproduce published development summaries", {
  old <- load_frozen_recommender()
  expect_s3_class(old, "EpiDeconvRecommendationModel")
  model <- load_frozen_recommender("configuration")
  expect_s3_class(model, "EpiDeconvRecommendationModel")
  expect_setequal(model$development_datasets,
    c("GSE167998", "GSE182379", "GSE77797", "GSE127824", "GSE180970"))
  expect_false(model$external_truth_used)
  path <- system.file("extdata", "configuration_development_metrics.tsv", package = "EpiDeconvHub")
  metrics <- read.delim(path)
  rebuilt <- calibrate_configuration_recommender(metrics)
  for (field in c("platform_configuration_table", "configuration_table")) {
    original <- model[[field]]
    regenerated <- rebuilt[[field]]
    keys <- setdiff(names(original), "mean_error")
    key <- function(tab) do.call(paste, c(tab[keys], sep = "|"))
    expect_setequal(key(original), key(regenerated))
    idx <- match(key(original), key(regenerated))
    expect_equal(original$mean_error, regenerated$mean_error[idx], tolerance = 1e-14)
  }
  expect_error(load_frozen_recommender("external"), "arg")
})
