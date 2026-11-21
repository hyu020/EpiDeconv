test_that("simplex projection is valid", {
  x <- project_simplex(c(-1, 0.2, 3))
  expect_true(all(x >= 0))
  expect_equal(sum(x), 1, tolerance = 1e-12)
  expect_error(project_simplex(numeric()), "non-empty")
})

test_that("EPIC v2 identifiers are normalized and duplicated designs collapse", {
  beta <- matrix(c(.1, .3, .8, .2, .4, .6), nrow = 3, byrow = TRUE,
                 dimnames = list(c("cg000001_TC11", "cg000001_BC21", "cg000002"),
                                 c("S1", "S2")))
  input <- read_methylation(beta)
  expect_identical(input$platform, "EPICv2")
  expect_identical(rownames(input$beta), c("cg000001", "cg000002"))
  expect_equal(unname(input$beta["cg000001", ]), c(.45, .25))
  expect_equal(input$probe_harmonization$normalized_ids, 2L)
  expect_equal(input$probe_harmonization$collapsed_probes, 1L)
  expect_identical(normalize_probe_ids("cg000001_TC11"), "cg000001")
})

test_that("projected solver recovers noiseless mixtures", {
  set.seed(1)
  A <- matrix(runif(300), nrow = 100, ncol = 3,
              dimnames = list(paste0("cg", seq_len(100)), c("A", "B", "C")))
  ref <- create_reference(A, "toy", "synthetic", "unknown")
  truth <- matrix(c(0.1, 0.3, 0.6, 0.7, 0.2, 0.1), nrow = 3,
                  dimnames = list(c("A", "B", "C"), c("S1", "S2")))
  input <- simulate_mixtures(ref, truth, noise_sd = 0)
  fit <- deconvolve(input, ref, method = "pgnnls")
  expect_equal(fit$estimates, truth, tolerance = 1e-6)
})

test_that("archived minimal test data recover the published truth", {
  reference_matrix <- as.matrix(utils::read.delim(
    system.file("extdata", "example_reference.tsv", package = "EpiDeconvHub"),
    row.names = 1L, check.names = FALSE
  ))
  beta <- as.matrix(utils::read.delim(
    system.file("extdata", "example_beta.tsv", package = "EpiDeconvHub"),
    row.names = 1L, check.names = FALSE
  ))
  truth <- as.matrix(utils::read.delim(
    system.file("extdata", "example_truth.tsv", package = "EpiDeconvHub"),
    row.names = 1L, check.names = FALSE
  ))
  reference <- create_reference(reference_matrix, id = "archived_fixture",
                                tissue = "synthetic")
  fit <- deconvolve(beta, reference, method = "pgnnls", min_probes = 10L)
  expect_equal(fit$estimates[rownames(truth), colnames(truth)], truth,
               tolerance = 1e-7)
})

test_that("input validation rejects invalid beta values", {
  x <- matrix(c(0.1, 1.2), nrow = 2,
              dimnames = list(c("cg1", "cg2"), "S1"))
  expect_error(read_methylation(x), "\\[0, 1\\]")
  expect_error(create_reference(
    matrix(runif(20), ncol = 2,
           dimnames = list(paste0("cg", 1:10), c("A", "B"))),
    "bad", "blood", "850K"
  ), "platform")
})

test_that("OLS remains genuinely unconstrained when requested", {
  A <- matrix(c(1, 0.8, 0, 0.2), nrow = 2, byrow = TRUE,
              dimnames = list(c("cg1", "cg2"), c("A", "B")))
  ref <- create_reference(A, "ols-test", "synthetic", "unknown")
  beta <- matrix(c(0, 0.5), ncol = 1,
                 dimnames = list(c("cg1", "cg2"), "S1"))
  fit <- deconvolve(beta, ref, method = "ols", sum_to_one = FALSE,
                    min_probes = 2, min_retention = 0, engine = "R")
  expect_lt(fit$estimates["A", "S1"], 0)
  expect_false("composition_sum_error" %in% fit$diagnostics$warnings)
  expect_true("negative_fraction_estimates" %in% fit$diagnostics$warnings)
})

test_that("solver controls reject invalid iteration limits", {
  A <- matrix(runif(120), nrow = 60, ncol = 2,
              dimnames = list(paste0("cg", 1:60), c("A", "B")))
  ref <- create_reference(A, "iter-test", "synthetic", "unknown")
  beta <- matrix(rowMeans(A), ncol = 1,
                 dimnames = list(rownames(A), "S1"))
  expect_error(deconvolve(beta, ref, method = "pgnnls", engine = "R",
                          max_iter = 0), "positive integer")
})

test_that("EpiDISH adapter returns standardized estimates", {
  skip_if_not_installed("EpiDISH")
  set.seed(2)
  A <- matrix(runif(240), nrow = 80, ncol = 3,
              dimnames = list(paste0("cg", seq_len(80)), c("A", "B", "C")))
  ref <- create_reference(A, "toy-epidish", "synthetic", "unknown")
  truth <- matrix(c(0.2, 0.3, 0.5, 0.6, 0.2, 0.2), nrow = 3,
                  dimnames = list(colnames(A), c("S1", "S2")))
  beta <- simulate_mixtures(ref, truth, noise_sd = 0.001)
  fit <- deconvolve(beta, ref, method = "epidish_rpc")
  expect_s3_class(fit, "MethDeconvResult")
  expect_identical(dim(fit$estimates), c(3L, 2L))
  expect_lt(max(abs(fit$estimates - truth)), 0.03)
})

test_that("benchmark calibration influences runnable recommendations", {
  metrics <- data.frame(
    method = rep(c("pgnnls", "epidish_rpc", "epidish_cbs"), 2),
    rmse = c(0.03, 0.01, 0.02, 0.04, 0.02, 0.03)
  )
  model <- calibrate_recommender(metrics)
  beta <- matrix(runif(200), nrow = 100,
                 dimnames = list(paste0("cg", seq_len(100)), c("S1", "S2")))
  recommendations <- recommend_deconvolution(beta, tissue = "blood",
                                               benchmark_model = model)
  if (isTRUE(method_info("epidish_rpc")$runnable)) {
    expect_equal(recommendations$method[[1L]], "epidish_rpc")
  } else {
    expect_equal(recommendations$method[[1L]], "pgnnls")
  }
  expect_true(all(diff(recommendations$rank) == 1L))
})

test_that("benchmark calibration can add runnable solver candidates", {
  metrics <- data.frame(
    method = c("pgnnls", "bvls", "elastic_net"),
    rmse = c(.03, .01, .02)
  )
  model <- calibrate_recommender(metrics)
  beta <- matrix(runif(200), nrow = 100,
                 dimnames = list(paste0("cg", 1:100), c("S1", "S2")))
  recommendations <- recommend_deconvolution(
    beta, tissue = "blood", benchmark_model = model
  )
  expect_true(all(c("bvls", "elastic_net") %in% recommendations$method))
  expect_equal(
    recommendations$benchmark_error[recommendations$method == "bvls"], .01
  )
})

test_that("frozen development recommender is bundled, labelled, and reproducible from TSV", {
  model <- load_frozen_recommender()
  expect_s3_class(model, "EpiDeconvRecommendationModel")
  expect_equal(model$source_rows, 180L)
  expect_identical(attr(model, "freeze")$seed, 20260821L)
  expect_setequal(
    model$development_datasets,
    c("GSE167998", "GSE182379", "GSE77797", "GSE127824", "GSE180970")
  )
  method_view <- load_frozen_recommender("method")
  expect_s3_class(method_view, "EpiDeconvRecommendationModel")
  expect_equal(method_view$source_rows, 180L)
  expect_identical(method_view$table, model$table)
})

test_that("context-specific recommendation calibration is used", {
  metrics <- data.frame(
    method = rep(c("pgnnls", "epidish_rpc"), 2),
    rmse = c(.01, .08, .09, .01),
    tissue = rep(c("adult blood", "cord blood"), each = 2),
    platform = "unknown", resolution = "broad"
  )
  model <- calibrate_recommender(metrics)
  beta <- matrix(runif(200), nrow = 100,
                 dimnames = list(paste0("cg", 1:100), c("S1", "S2")))
  recommendation <- recommend_deconvolution(
    beta, tissue = "adult blood", benchmark_model = model
  )
  expect_true(all(recommendation$benchmark_context ==
                    "tissue=adult blood|platform=unknown|resolution=broad"))
  expect_equal(recommendation$benchmark_error[recommendation$method == "pgnnls"], .01)
  unknown <- recommend_deconvolution(beta, tissue = "skeletal muscle")
  expect_true("refactor" %in% unknown$method)
  expect_false("refreeewas" %in% unknown$method)
})

test_that("method registry exposes executable runners and aliases", {
  registry <- list_methods(refresh_availability = FALSE)
  expect_identical(registry$runner[registry$method == "refactor"], "deconvolve")
  expect_identical(registry$runner[registry$method == "houseman_idol"],
                   "deconvolve_houseman_idat")
  expect_identical(registry$alias_of[registry$method == "houseman_cp"], "epidish_cp")
  expect_identical(registry$support_level[registry$method == "houseman_cp"], "alias")
  expect_false(registry$count_as_supported[registry$method == "houseman_cp"])
  expect_identical(registry$support_level[registry$method == "cibersortx"],
                   "external_only")
  expect_true("reffreeewas" %in% registry$method)
  summary <- method_support_summary(refresh_availability = FALSE)
  expect_equal(summary$registered_identifiers, nrow(registry))
  expect_equal(summary$supported_independent_backends,
               sum(registry$count_as_supported))
  expect_error(deconvolve(matrix(.5, nrow = 60, ncol = 1,
                                 dimnames = list(paste0("cg", 1:60), "S1")),
                         method = "hitimed"), "tumour_type")
})

test_that("native Houseman workflow forbids implicit downloads by default", {
  expected <- if (requireNamespace("FlowSorted.Blood.EPIC", quietly = TRUE)) {
    "local referenceset is required"
  } else {
    "requires FlowSorted.Blood.EPIC"
  }
  expect_error(deconvolve_houseman_idat(tempdir()), expected)
})

test_that("hierarchical fitting uses a conditional residual", {
  set.seed(42)
  probes <- paste0("cg", seq_len(100))
  tumour <- runif(100, .1, .4)
  subtype_a <- runif(100, .55, .8)
  subtype_b <- runif(100, .2, .5)
  names(tumour) <- names(subtype_a) <- names(subtype_b) <- probes
  conditional_truth <- c(A = .25, B = .75)
  immune <- subtype_a * conditional_truth[["A"]] + subtype_b * conditional_truth[["B"]]
  broad <- create_reference(
    cbind(Tumour = tumour, Immune = immune), "broad", "synthetic", "unknown"
  )
  fine <- create_reference(
    cbind(A = subtype_a, B = subtype_b), "fine", "synthetic", "unknown"
  )
  beta <- matrix(.6 * tumour + .4 * immune, ncol = 1,
                 dimnames = list(probes, "S1"))
  fit <- hierarchical_deconvolution(beta, broad, fine, compartment = "Immune",
                                    method = "pgnnls", min_probes = 50,
                                    engine = "R")
  expect_equal(fit$stage1$estimates["Immune", "S1"], .4, tolerance = 1e-5)
  expect_equal(fit$stage2_conditional$estimates[, "S1"],
               conditional_truth, tolerance = 1e-5)
  expect_equal(sum(fit$total_sample_fractions[, "S1"]), .4, tolerance = 1e-5)
})

test_that("simulation preserves the caller RNG state", {
  A <- matrix(runif(180), nrow = 60, ncol = 3,
              dimnames = list(paste0("cg", 1:60), c("A", "B", "C")))
  ref <- create_reference(A, "rng", "synthetic", "unknown")
  truth <- matrix(c(.2, .3, .5), ncol = 1,
                  dimnames = list(colnames(A), "S1"))
  set.seed(991)
  state <- .Random.seed
  simulate_mixtures(ref, truth, noise_sd = .01, seed = 2)
  expect_identical(.Random.seed, state)
})

test_that("bootstrap interval calibration is explicit and only widens intervals", {
  set.seed(61)
  A <- matrix(runif(180), nrow = 60, ncol = 3,
              dimnames = list(paste0("cg", 1:60), c("A", "B", "C")))
  ref <- create_reference(A, "bootstrap-calibration", "synthetic", "unknown")
  truth <- matrix(c(.2, .3, .5), ncol = 1,
                  dimnames = list(colnames(A), "S1"))
  input <- simulate_mixtures(ref, truth, noise_sd = .01, seed = 8)
  raw <- bootstrap_deconvolution(input, ref, n_boot = 20, seed = 9,
                                 engine = "R")
  calibrated <- bootstrap_deconvolution(
    input, ref, n_boot = 20, seed = 9, calibration_factor = 1.25,
    engine = "R"
  )
  expect_equal(calibrated$calibration_factor, 1.25)
  expect_true(all(calibrated$lower <= raw$lower + 1e-12))
  expect_true(all(calibrated$upper >= raw$upper - 1e-12))
  expect_error(bootstrap_deconvolution(input, ref, calibration_factor = .9),
               "greater than or equal to 1")
})

test_that("bounded and penalized optional solvers return compositions", {
  set.seed(57)
  A <- matrix(runif(240), nrow = 80, ncol = 3,
              dimnames = list(paste0("cg", seq_len(80)), c("A", "B", "C")))
  ref <- create_reference(A, "optional-solvers", "synthetic", "unknown")
  truth <- matrix(c(.2, .3, .5), ncol = 1,
                  dimnames = list(colnames(A), "S1"))
  input <- simulate_mixtures(ref, truth)

  skip_if_not_installed("bvls")
  fit_bvls <- deconvolve(input, ref, method = "bvls", engine = "R")
  expect_equal(sum(fit_bvls$estimates[, "S1"]), 1, tolerance = 1e-8)
  expect_equal(fit_bvls$estimates[, "S1"], truth[, "S1"], tolerance = 1e-6)

  skip_if_not_installed("glmnet")
  fit_lasso <- deconvolve(input, ref, method = "lasso", engine = "R")
  fit_elastic <- deconvolve(input, ref, method = "elastic_net", engine = "R")
  expect_equal(sum(fit_lasso$estimates[, "S1"]), 1, tolerance = 1e-8)
  expect_equal(sum(fit_elastic$estimates[, "S1"]), 1, tolerance = 1e-8)
  expect_true(all(fit_lasso$estimates >= 0))
  expect_true(all(fit_elastic$estimates >= 0))
})

test_that("ReFACTor adapter returns explicitly unlabelled components", {
  skip_if_not_installed("TCA")
  set.seed(3)
  beta <- matrix(runif(2000), nrow = 100,
                 dimnames = list(paste0("cg", seq_len(100)), paste0("S", seq_len(20))))
  fit <- estimate_refactor(beta, k = 3, sparsity = 30)
  expect_s3_class(fit, "MethLatentCompositionResult")
  expect_false(fit$labelled)
  expect_identical(dim(fit$scores), c(20L, 3L))
})

test_that("latent and unsupported result classes are not ranked as labelled fits", {
  latent <- structure(list(components = matrix(1, 1, 1)),
                      class = "MethLatentCompositionResult")
  ranked <- select_best_result(list(refactor = latent))
  expect_false(ranked$success)
  expect_true(is.infinite(ranked$quality_score))
  expect_match(ranked$reason, "cannot be ranked")
})

test_that("result selection uses a frozen near-tie band and can abstain", {
  set.seed(71)
  A <- matrix(runif(240), nrow = 80, ncol = 3,
              dimnames = list(paste0("cg", seq_len(80)), c("A", "B", "C")))
  ref <- create_reference(A, "selector", "synthetic", "unknown")
  truth <- matrix(c(.2, .3, .5), ncol = 1,
                  dimnames = list(colnames(A), "S1"))
  input <- simulate_mixtures(ref, truth)
  fits <- deconvolve_many(input, ref, methods = c("pgnnls", "ridge"),
                          engine = "R")
  fits$pgnnls$probe_retention <- .8
  fits$ridge$probe_retention <- .95
  recommendations <- data.frame(
    method = c("pgnnls", "ridge"), rank = c(1, 2),
    benchmark_error = c(.100, .104), reference_compatible = TRUE
  )
  selected <- select_best_result(fits, recommendations, tie_band = .05)
  expect_identical(selected$method[selected$selected], "ridge")
  expect_false(isTRUE(attr(selected, "abstained")))

  abstained <- select_best_result(
    fits, recommendations, severe_oor_methods = c("pgnnls", "ridge")
  )
  expect_false(any(abstained$selected))
  expect_true(isTRUE(attr(abstained, "abstained")))
})

test_that("OOR diagnostics and bootstrap intervals are well formed", {
  set.seed(4)
  A <- matrix(runif(240), nrow = 80, ncol = 3,
              dimnames = list(paste0("cg", seq_len(80)), c("A", "B", "C")))
  ref <- create_reference(A, "toy-uncertainty", "synthetic", "unknown")
  truth <- matrix(c(0.2, 0.3, 0.5, 0.6, 0.2, 0.2), nrow = 3,
                  dimnames = list(colnames(A), c("S1", "S2")))
  input <- simulate_mixtures(ref, truth, noise_sd = 0.002)
  fit <- deconvolve(input, ref)
  oor <- diagnose_oor(input, fit, ref)
  expect_equal(nrow(oor), 2L)
  expect_true(all(is.finite(oor$oor_score)))
  expect_true(all(is.na(oor$empirical_upper_p)))
  expect_identical(unique(oor$calibration_status), "not_calibrated")
  expect_identical(unique(oor$calibration_n), 0L)
  calibrated_oor <- diagnose_oor(input, fit, ref, calibration = c(.1, .2, .3))
  expect_true(all(is.finite(calibrated_oor$empirical_upper_p)))
  expect_identical(unique(calibrated_oor$calibration_status), "calibrated")
  boot <- bootstrap_deconvolution(input, ref, n_boot = 10, seed = 9)
  expect_identical(dim(boot$draws), c(3L, 2L, 10L))
  expect_true(all(boot$lower <= boot$upper))
})

test_that("pgnnls convergence uses a projected-gradient stationarity test", {
  set.seed(411)
  base <- runif(120)
  A <- cbind(A = base, B = pmin(1, pmax(0, base + rnorm(120, sd = 1e-3))),
             C = runif(120))
  rownames(A) <- paste0("cg", seq_len(nrow(A)))
  ref <- create_reference(A, "correlated", "synthetic", "unknown")
  truth <- matrix(c(.25, .25, .5), ncol = 1,
                  dimnames = list(colnames(A), "S1"))
  input <- simulate_mixtures(ref, truth, noise_sd = 1e-4, seed = 19)
  fit_r <- deconvolve(input, ref, method = "pgnnls", engine = "R")
  fit_cpp <- deconvolve(input, ref, method = "pgnnls", engine = "cpp")
  expect_true(fit_r$convergence$S1$converged)
  expect_true(fit_cpp$convergence$S1$converged)
  expect_lt(fit_r$convergence$S1$projected_gradient, 2e-7)
  expect_lt(fit_cpp$convergence$S1$projected_gradient, 2e-7)
})

test_that("unconstrained coefficients are auditable and optional projection is explicit", {
  set.seed(412)
  A <- matrix(runif(240, min = .3, max = .7), nrow = 80, ncol = 3,
              dimnames = list(paste0("cg", seq_len(80)), c("A", "B", "C")))
  ref <- create_reference(A, "coefficient-policy", "synthetic", "unknown")
  beta <- matrix(A %*% c(1.15, -.25, .10), ncol = 1,
                 dimnames = list(rownames(A), "S1"))
  raw <- deconvolve(beta, ref, method = "ols", coefficient_policy = "raw")
  composed <- deconvolve(beta, ref, method = "ols", coefficient_policy = "simplex")
  expect_lt(min(raw$estimates), 0)
  expect_equal(composed$raw_estimates, raw$estimates)
  expect_true(all(composed$estimates >= 0))
  expect_equal(sum(composed$estimates), 1, tolerance = 1e-12)
  expect_identical(composed$coefficient_policy, "simplex")
})

test_that("bootstrap reports structured progress", {
  set.seed(413)
  A <- matrix(runif(180), nrow = 60, ncol = 3,
              dimnames = list(paste0("cg", seq_len(60)), c("A", "B", "C")))
  ref <- create_reference(A, "progress", "synthetic", "unknown")
  truth <- matrix(c(.2, .3, .5), ncol = 1,
                  dimnames = list(colnames(A), "S1"))
  input <- simulate_mixtures(ref, truth)
  updates <- list()
  callback <- function(info) updates[[length(updates) + 1L]] <<- info
  boot <- bootstrap_deconvolution(input, ref, n_boot = 4, progress = callback,
                                  progress_every = 2, engine = "R")
  expect_length(updates, 2L)
  expect_equal(updates[[2L]]$percent, 100)
  expect_true(is.finite(updates[[2L]]$eta_seconds))
  expect_true(is.finite(boot$runtime_seconds))
})

test_that("EpiDISH CP closes compositions and labels the Houseman alias", {
  skip_if_not_installed("EpiDISH")
  set.seed(414)
  A <- matrix(runif(300), nrow = 100, ncol = 3,
              dimnames = list(paste0("cg", seq_len(100)), c("A", "B", "C")))
  ref <- create_reference(A, "epidish-constraint", "synthetic", "unknown")
  beta <- matrix(A %*% c(.2, .3, .42), ncol = 1,
                 dimnames = list(rownames(A), "S1"))
  cp <- deconvolve(beta, ref, method = "epidish_cp")
  expect_identical(cp$backend_constraint, "equality")
  expect_equal(sum(cp$estimates[, "S1"]), 1, tolerance = 1e-12)
  expect_warning(alias <- deconvolve(beta, ref, method = "houseman_cp"),
                 "compatibility alias")
  expect_identical(alias$alias_of, "epidish_cp")
  expect_identical(alias$canonical_method, "epidish_cp")
})

test_that("QC report is self-contained HTML", {
  set.seed(5)
  A <- matrix(runif(240), nrow = 80, ncol = 3,
              dimnames = list(paste0("cg", seq_len(80)), c("A", "B", "C")))
  ref <- create_reference(A, "toy-report", "synthetic", "unknown")
  truth <- matrix(c(.2, .3, .5), nrow = 3,
                  dimnames = list(colnames(A), "S1"))
  input <- simulate_mixtures(ref, truth)
  fit <- deconvolve(input, ref)
  path <- tempfile(fileext = ".html")
  write_qc_report(fit, ref, path, input = input)
  expect_true(file.exists(path))
  expect_match(paste(readLines(path), collapse = ""), "Estimated cell fractions")
})
