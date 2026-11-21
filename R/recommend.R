.method_registry <- data.frame(
  method = c(
    "pgnnls", "ridge", "ols", "epidish_rpc", "epidish_cp", "epidish_cbs",
    "houseman_cp", "reffreeewas", "reffreecellmix", "medecom", "episcore",
    "methylcc", "hitimed", "hibed", "bloodcelldecon", "methylresolver",
    "edec", "bayescce", "prism", "emeth", "tsisal", "scmd",
    "cibersort", "cibersortx", "methatlas", "prmeth"
  ),
  family = c(
    "constrained", "regularized", "unconstrained", rep("EpiDISH", 4),
    "reference-free", "reference-free", "reference-free", "score-based",
    "correlation", "tumour-hierarchical", "tumour-hierarchical", "blood",
    "tumour", "multi-omic", "bayesian", "tumour", "ensemble", "reference-free",
    "reference-free", "SVR", "SVR", "atlas", "regularized"
  ),
  labelled = c(rep(TRUE, 7), FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE,
               TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE),
  reference_required = c(rep(TRUE, 7), FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE,
                         TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE,
                         TRUE, TRUE),
  tumour_specific = c(rep(FALSE, 12), TRUE, TRUE, FALSE, TRUE, TRUE, FALSE, TRUE,
                      TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE),
  integration = c(
    rep("native", 3), rep("dependency_adapter", 4),
    rep("optional_dependency", 15), rep("user_supplied_external", 3),
    "optional_dependency"
  ),
  dependency = c(
    rep(NA_character_, 3), rep("EpiDISH", 4), "RefFreeEWAS",
    "RefFreeCellMix", "MeDeCom", "EpiSCORE", "methylCC", "HiTIMED",
    "HiBED", "BloodCellDecon", "MethylResolver", "EDec", "BayesCCE",
    "PRISM", "EpiDISH", "TCA", "MethylCIBERSORT", "CIBERSORT",
    "CIBERSORTx", "MethAtlas", "PRMeth"
  ),
  implemented = c(rep(TRUE, 7), rep(FALSE, 19)),
  stringsAsFactors = FALSE
)
.method_registry$implemented[.method_registry$method == "methylcc"] <- TRUE
.method_registry$implemented[.method_registry$method %in%
  c("hitimed", "hibed", "methylresolver", "episcore")] <- TRUE
.method_registry <- rbind(.method_registry, data.frame(
  method = "refactor", family = "reference-free", labelled = FALSE,
  reference_required = FALSE, tumour_specific = FALSE,
  integration = "dependency_adapter", dependency = "TCA",
  implemented = TRUE, stringsAsFactors = FALSE
))
.method_registry <- rbind(.method_registry, data.frame(
  method = c("bvls", "lasso", "elastic_net"),
  family = c("bounded", "regularized", "regularized"),
  labelled = TRUE, reference_required = TRUE, tumour_specific = FALSE,
  integration = "dependency_adapter",
  dependency = c("bvls", "glmnet", "glmnet"), implemented = TRUE,
  stringsAsFactors = FALSE
))
.method_registry <- rbind(.method_registry, data.frame(
  method = "houseman_idol", family = "Houseman/IDOL", labelled = TRUE,
  reference_required = TRUE, tumour_specific = FALSE,
  integration = "native_idat_adapter", dependency = "FlowSorted.Blood.EPIC",
  implemented = TRUE, stringsAsFactors = FALSE
))
.method_registry <- rbind(.method_registry, data.frame(
  method = "hmd", family = "fixed-parent hierarchical", labelled = TRUE,
  reference_required = TRUE, tumour_specific = FALSE,
  integration = "optional_extension", dependency = "EpiDeconvHMD", implemented = TRUE,
  stringsAsFactors = FALSE
))
.method_registry <- rbind(.method_registry, data.frame(
  method = "pca_pgnnls", family = "PCA-constrained", labelled = TRUE,
  reference_required = TRUE, tumour_specific = FALSE, integration = "native",
  dependency = NA_character_, implemented = TRUE, stringsAsFactors = FALSE
))
.method_registry$runner <- NA_character_
.method_registry$runner[.method_registry$method %in%
  c("pgnnls", "ridge", "ols", "epidish_rpc", "epidish_cp", "epidish_cbs",
    "houseman_cp", "methylcc", "hitimed", "hibed", "methylresolver",
    "episcore", "refactor", "bvls", "lasso", "elastic_net", "hmd", "pca_pgnnls")] <- "deconvolve"
.method_registry$runner[.method_registry$method == "houseman_idol"] <-
  "deconvolve_houseman_idat"
.method_registry$alias_of <- NA_character_
.method_registry$alias_of[.method_registry$method == "houseman_cp"] <- "epidish_cp"
.method_registry$support_level <- ifelse(
  .method_registry$implemented, "supported", "inventory_only"
)
.method_registry$support_level[.method_registry$method == "houseman_cp"] <- "alias"
.method_registry$support_level[.method_registry$method %in%
  c("cibersort", "cibersortx", "methatlas")] <- "external_only"
.method_registry$independent_backend <- TRUE
.method_registry$independent_backend[.method_registry$method == "houseman_cp"] <- FALSE
.method_registry$count_as_supported <-
  .method_registry$support_level == "supported" &
  .method_registry$independent_backend & !is.na(.method_registry$runner)

#' List registered methods
#'
#' @param refresh_availability Test optional dependency availability.
#' @return Method capability `data.frame`.
#' @examples
#' head(list_methods(refresh_availability = FALSE))
#' @export
list_methods <- function(refresh_availability = TRUE) {
  out <- .method_registry
  if (refresh_availability) {
    out$dependency_installed <- vapply(out$dependency, function(pkg) {
      is.na(pkg) || requireNamespace(pkg, quietly = TRUE)
    }, logical(1))
  } else {
    out$dependency_installed <- NA
  }
  out$runnable <- out$implemented & !is.na(out$runner) &
    (is.na(out$dependency) | out$dependency_installed)
  out
}

#' Summarize registered and supported methods
#'
#' Distinguishes method identifiers from independent supported backends so that
#' aliases and literature-only inventory entries are not counted as executable
#' implementations.
#'
#' @param refresh_availability Test whether optional dependencies are installed.
#' @return A one-row `data.frame` of registry and support counts.
#' @examples
#' method_support_summary(refresh_availability = FALSE)
#' @export
method_support_summary <- function(refresh_availability = TRUE) {
  registry <- list_methods(refresh_availability = refresh_availability)
  runnable <- registry$runnable %in% TRUE
  data.frame(
    registered_identifiers = nrow(registry),
    supported_identifiers = sum(registry$support_level %in% c("supported", "alias")),
    supported_independent_backends = sum(registry$count_as_supported),
    runnable_identifiers = sum(runnable),
    runnable_independent_backends = sum(runnable & registry$independent_backend),
    inventory_only_identifiers = sum(registry$support_level == "inventory_only"),
    external_only_identifiers = sum(registry$support_level == "external_only"),
    stringsAsFactors = FALSE
  )
}

#' Get information for one method
#'
#' @param method Method identifier.
#' @return One-row `data.frame`.
#' @examples
#' method_info("pgnnls")
#' @export
method_info <- function(method) {
  registry <- list_methods()
  hit <- registry[registry$method == method, , drop = FALSE]
  if (!nrow(hit)) stop("Unknown method: ", method, call. = FALSE)
  hit
}

#' Calibrate a benchmark-informed recommendation model
#'
#' @param metrics Data frame containing `method` and an error metric, with optional context columns.
#' @param error_metric Name of the error column; lower is better.
#' @param context_columns Columns defining application contexts.
#' @return An `EpiDeconvRecommendationModel` object.
#' @examples
#' df <- data.frame(method = c("pgnnls", "pca_pgnnls"), rmse = c(0.025, 0.021))
#' calibrate_recommender(df)
#' @export
calibrate_recommender <- function(metrics, error_metric = "rmse",
                                  context_columns = intersect(c("tissue", "platform", "resolution"), names(metrics))) {
  metrics <- as.data.frame(metrics)
  required <- c("method", error_metric)
  if (!all(required %in% names(metrics))) {
    stop("metrics must contain: ", paste(required, collapse = ", "), call. = FALSE)
  }
  metrics <- metrics[is.finite(metrics[[error_metric]]), , drop = FALSE]
  if (!nrow(metrics)) stop("No finite benchmark rows are available.", call. = FALSE)
  if (length(context_columns) && !all(context_columns %in% names(metrics))) {
    stop("Unknown context columns: ",
         paste(setdiff(context_columns, names(metrics)), collapse = ", "), call. = FALSE)
  }
  if (length(context_columns)) {
    key <- .recommendation_context_key(metrics, context_columns)
    split_rows <- split(seq_len(nrow(metrics)), key)
    calibrated <- do.call(rbind, lapply(names(split_rows), function(context) {
      block <- metrics[split_rows[[context]], , drop = FALSE]
      agg <- stats::aggregate(block[[error_metric]], list(method = block$method), mean)
      names(agg)[[2L]] <- "mean_error"
      agg$benchmark_rank <- rank(agg$mean_error, ties.method = "min")
      agg$context <- context
      agg
    }))
    global <- stats::aggregate(metrics[[error_metric]], list(method = metrics$method), mean)
    names(global)[[2L]] <- "mean_error"
    global$benchmark_rank <- rank(global$mean_error, ties.method = "min")
    global$context <- "global"
    calibrated <- rbind(calibrated, global)
  } else {
    global <- stats::aggregate(metrics[[error_metric]], list(method = metrics$method), mean)
    names(global)[[2L]] <- "mean_error"
    global$benchmark_rank <- rank(global$mean_error, ties.method = "min")
    global$context <- "global"
    calibrated <- global
  }
  structure(list(
    table = calibrated, error_metric = error_metric,
    context_columns = context_columns, created = Sys.time(), source_rows = nrow(metrics)
  ), class = "EpiDeconvRecommendationModel")
}

#' Load the frozen development recommender
#'
#' Loads the platform-stratified reference/solver recommendation model rebuilt
#' deterministically from `inst/extdata/configuration_development_metrics.tsv`
#' across the five designated development cohorts (`GSE167998`, `GSE182379`,
#' `GSE77797`, `GSE127824`, and `GSE180970`). EPICv1 priors serve as an explicit
#' proxy for EPICv2 requests; unmatched known platforms rely on outcome-blind
#' diagnostics rather than borrowing an unmatched platform's errors.
#'
#' @param type `"configuration"` (default) for the full platform-stratified
#'   `(reference, solver)` model, or `"method"` for its solver-level projection.
#' @return An `EpiDeconvRecommendationModel` object.
#' @examples
#' model <- load_frozen_recommender()
#' model$development_datasets
#' method_model <- load_frozen_recommender("method")
#' method_model$source_rows
#' @export
load_frozen_recommender <- function(type = c("configuration", "method")) {
  type <- match.arg(type)
  path <- system.file(
    "extdata", "frozen_recommender_model.rds", package = "EpiDeconvHub"
  )
  if (!nzchar(path) || !file.exists(path)) {
    stop("The frozen recommender resource is missing from this installation.",
         call. = FALSE)
  }
  model <- readRDS(path)
  if (!inherits(model, "EpiDeconvRecommendationModel")) {
    stop("The bundled recommender resource is invalid.", call. = FALSE)
  }
  if (identical(type, "method")) {
    frz <- attr(model, "freeze")
    out <- structure(list(
      table = model$table,
      error_metric = model$error_metric,
      context_columns = model$context_columns,
      created = model$created,
      source_rows = model$source_rows,
      development_datasets = model$development_datasets,
      external_truth_used = FALSE
    ), class = "EpiDeconvRecommendationModel")
    attr(out, "freeze") <- frz
    return(out)
  }
  model
}

.recommendation_context_key <- function(data, columns) {
  if (!length(columns)) return(rep("global", nrow(data)))
  values <- as.data.frame(data[, columns, drop = FALSE], stringsAsFactors = FALSE)
  values[] <- lapply(values, function(x) {
    x <- trimws(tolower(as.character(x)))
    x[is.na(x) | x == ""] <- "unknown"
    x
  })
  apply(values, 1L, function(row) {
    paste(paste(columns, row, sep = "="), collapse = "|")
  })
}

#' Recommend deconvolution strategies
#'
#' @param input Methylation input or beta matrix.
#' @param tissue Tissue label.
#' @param tumour Is the sample tumour tissue?
#' @param high_resolution Request fine immune subtypes?
#' @param reference Optional reference for compatibility diagnostics.
#' @param benchmark_model Optional model from [calibrate_recommender()] or [load_frozen_recommender()].
#' @return Ranked recommendation `data.frame`.
#' @examples
#' beta <- matrix(runif(120), nrow = 60, ncol = 2,
#'                dimnames = list(paste0("cg", seq_len(60)), c("S1", "S2")))
#' recommend_deconvolution(beta, tissue = "adult blood")
#' @export
recommend_deconvolution <- function(input, tissue = "unknown", tumour = FALSE,
                                    high_resolution = FALSE, reference = NULL,
                                    benchmark_model = NULL) {
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  tissue_key <- tolower(tissue)
  rows <- list()
  add <- function(method, rule_rank, reason, warning = "") {
    rows[[length(rows) + 1L]] <<- data.frame(method, rule_rank, reason, warning,
                                             stringsAsFactors = FALSE)
  }
  if (tumour) {
    add("hitimed", 1L, "Tumour-aware hierarchical reference method.")
    add("pgnnls", 2L, "Fast constrained baseline using a tumour-matched reference.",
        "Do not use a blood-only reference for tumour fractions.")
    add("ridge", 3L, "Stabilized sensitivity analysis for correlated tumour references.")
  } else if (grepl("cord|placenta|newborn", tissue_key)) {
    add("epidish_cbs", 1L, "Benchmark-favoured robust solver for neonatal mixtures.")
    add("pgnnls", 2L, "Fast constrained solver with a cord-specific reference.")
    add("epidish_rpc", 3L, "Robust partial-correlation sensitivity analysis.")
  } else if (grepl("blood|leuk|pbmc", tissue_key)) {
    add("epidish_rpc", 1L, "Benchmark-favoured robust blood deconvolution.")
    add("pgnnls", 2L, if (high_resolution) "Fast high-resolution constrained baseline." else "Fast broad-cell constrained baseline.")
    add("epidish_cbs", 3L, "CIBERSORT-style robust sensitivity analysis.")
  } else {
    add("pgnnls", 1L, "General constrained solver with a tissue-matched reference.")
    add("ridge", 2L, "Stable alternative for correlated reference columns.")
    add("refactor", 3L, "Runnable latent-factor analysis when no labelled reference is defensible.",
        "Requires k; latent components are not labelled cell fractions.")
  }
  if (inherits(reference, "MethHierarchicalReference")) {
    add("hmd", 3L, "Fixed-parent mass preservation with an explicit disjoint hierarchy.",
        "Model contributions and calibrated physical quantities have distinct output fields.")
  }
  ans <- do.call(rbind, rows)
  if (!is.null(benchmark_model)) {
    if (!inherits(benchmark_model, "EpiDeconvRecommendationModel")) {
      stop("benchmark_model must come from calibrate_recommender().", call. = FALSE)
    }
    calibrated_methods <- unique(as.character(benchmark_model$table$method))
    missing_methods <- setdiff(calibrated_methods, ans$method)
    if (length(missing_methods)) {
      next_rank <- max(ans$rule_rank) + 1L
      ans <- rbind(ans, data.frame(
        method = missing_methods,
        rule_rank = rep(next_rank, length(missing_methods)),
        reason = rep("Candidate learned from the supplied development benchmark.",
                     length(missing_methods)),
        warning = rep("Use only when the benchmark context and reference are applicable.",
                      length(missing_methods)),
        stringsAsFactors = FALSE
      ))
    }
  }
  info <- list_methods()
  ans <- merge(ans, info[, c("method", "implemented", "dependency_installed", "runnable")],
               by = "method", all.x = TRUE, sort = FALSE)
  ans$platform <- input$platform
  ans$benchmark_rank <- NA_real_
  ans$benchmark_error <- NA_real_
  ans$benchmark_context <- NA_character_
  if (!is.null(benchmark_model)) {
    context_values <- as.list(stats::setNames(rep("unknown", length(benchmark_model$context_columns)),
                                              benchmark_model$context_columns))
    if ("tissue" %in% names(context_values)) context_values$tissue <- tissue
    if ("platform" %in% names(context_values)) context_values$platform <- input$platform
    if ("resolution" %in% names(context_values)) {
      context_values$resolution <- if (high_resolution) "high" else "broad"
    }
    desired_context <- "global"
    if (length(benchmark_model$context_columns)) {
      context_data <- as.data.frame(context_values, stringsAsFactors = FALSE)
      desired_context <- .recommendation_context_key(
        context_data, benchmark_model$context_columns
      )[[1L]]
    }
    benchmark_rows <- benchmark_model$table
    selected <- benchmark_rows[benchmark_rows$context == desired_context, , drop = FALSE]
    used_context <- desired_context
    if (!nrow(selected)) {
      selected <- benchmark_rows[benchmark_rows$context == "global", , drop = FALSE]
      used_context <- "global"
    }
    idx <- match(ans$method, selected$method)
    ans$benchmark_rank <- selected$benchmark_rank[idx]
    ans$benchmark_error <- selected$mean_error[idx]
    ans$benchmark_context <- used_context
  }
  ans$final_score <- ans$rule_rank + ifelse(is.na(ans$benchmark_rank), 0, ans$benchmark_rank / 10)
  ans$final_score <- ans$final_score + ifelse(ans$runnable %in% FALSE, 100, 0)
  if (!is.null(reference)) {
    comp <- check_compatibility(input, reference)
    ans$reference_compatible <- comp$compatible
    ans$probe_retention <- comp$retention
    if (!comp$compatible) ans$final_score <- ans$final_score + 1000
  }
  no_hierarchy <- ans$method == "hmd" & !inherits(reference, "MethHierarchicalReference")
  ans$runnable[no_hierarchy] <- FALSE
  ans$warning[no_hierarchy] <- "HMD requires an explicit child-to-parent mapping."
  ans$final_score[no_hierarchy] <- ans$final_score[no_hierarchy] + 100
  ans <- ans[order(ans$final_score, ans$rule_rank), , drop = FALSE]
  ans$rank <- seq_len(nrow(ans))
  ans
}

#' Select a result using diagnostics and optional recommendations
#'
#' @param results Named list returned by [deconvolve_many()].
#' @param recommendations Optional output from [recommend_deconvolution()].
#' @param tie_band Relative development-error band within which outcome-blind
#'   diagnostics break ties.
#' @param min_probe_retention Minimum reference-probe retention for eligibility.
#' @param severe_oor_methods Optional character vector of methods flagged by an
#'   externally calibrated OOR rule.
#' @return Ranked method-level quality `data.frame`.
#' @examples
#' A <- matrix(runif(180), nrow = 60, ncol = 3,
#'             dimnames = list(paste0("cg", seq_len(60)), c("A", "B", "C")))
#' ref <- create_reference(A, id = "toy", tissue = "synthetic")
#' beta <- A %*% matrix(c(0.2, 0.3, 0.5), ncol = 1,
#'                      dimnames = list(c("A", "B", "C"), "S1"))
#' fits <- deconvolve_many(beta, ref, methods = c("pgnnls", "pca_pgnnls"))
#' select_best_result(fits)
#' @export
select_best_result <- function(results, recommendations = NULL,
                               tie_band = 0.05, min_probe_retention = 0.5,
                               severe_oor_methods = character()) {
  if (!is.list(results) || !length(results)) stop("results must be a non-empty list.", call. = FALSE)
  if (!is.finite(tie_band) || tie_band < 0) {
    stop("tie_band must be one non-negative finite value.", call. = FALSE)
  }
  if (!is.finite(min_probe_retention) || min_probe_retention < 0 ||
      min_probe_retention > 1) {
    stop("min_probe_retention must lie in [0, 1].", call. = FALSE)
  }
  rows <- lapply(names(results), function(method) {
    fit <- results[[method]]
    if (inherits(fit, "MethDeconvFailure")) {
      return(data.frame(method, success = FALSE, quality_score = Inf,
                        residual_rmse = NA_real_, warning_count = NA_integer_,
                        probe_retention = NA_real_, converged = FALSE,
                        valid_composition = FALSE,
                        condition_number = NA_real_, runtime_seconds = NA_real_,
                        reason = fit$error, stringsAsFactors = FALSE))
    }
    if (!inherits(fit, "MethDeconvResult")) {
      return(data.frame(
        method, success = FALSE, quality_score = Inf,
        residual_rmse = NA_real_, warning_count = NA_integer_,
        probe_retention = NA_real_, converged = FALSE,
        valid_composition = FALSE,
        condition_number = NA_real_, runtime_seconds = NA_real_,
        reason = "Result is not a labelled MethDeconvResult and cannot be ranked by reconstruction error.",
        stringsAsFactors = FALSE
      ))
    }
    residual <- mean(fit$residual_rmse, na.rm = TRUE)
    if (!is.finite(residual)) residual <- Inf
    warning_count <- length(fit$diagnostics$warnings)
    converged <- length(fit$convergence) > 0L &&
      all(vapply(fit$convergence, function(x) isTRUE(x$converged), logical(1)))
    condition_number <- fit$diagnostics$reference_condition_number %||% NA_real_
    negative <- fit$diagnostics$negative_fraction %||% NA_real_
    sum_error <- fit$diagnostics$sum_to_one_error %||% NA_real_
    valid_composition <- !any(negative > 0, na.rm = TRUE) &&
      (!isTRUE(fit$sum_to_one) || !any(sum_error > 1e-6, na.rm = TRUE))
    data.frame(method, success = TRUE,
               quality_score = NA_real_,
               residual_rmse = residual, warning_count = warning_count,
               probe_retention = fit$probe_retention %||% NA_real_,
               converged = converged,
               valid_composition = valid_composition,
               condition_number = condition_number,
               runtime_seconds = fit$runtime_seconds %||% NA_real_,
               reason = "", stringsAsFactors = FALSE)
  })
  ans <- do.call(rbind, rows)
  ans$recommendation_rank <- NA_real_
  ans$benchmark_error <- NA_real_
  ans$reference_compatible <- NA
  if (!is.null(recommendations)) {
    ans$recommendation_rank <- recommendations$rank[match(ans$method, recommendations$method)]
    if ("benchmark_error" %in% names(recommendations)) {
      ans$benchmark_error <- recommendations$benchmark_error[
        match(ans$method, recommendations$method)
      ]
    }
    if ("reference_compatible" %in% names(recommendations)) {
      ans$reference_compatible <- recommendations$reference_compatible[
        match(ans$method, recommendations$method)
      ]
    }
  }
  ans$severe_oor <- ans$method %in% severe_oor_methods
  incompatible_target <- vapply(results, function(x) {
    inherits(x, "MethDeconvResult") &&
      (!is.null(x$expected_mass) && any(abs(x$expected_mass - 1) > 1e-6, na.rm = TRUE) ||
       length(x$abstained_samples) > 0L)
  }, logical(1))
  ans$target_comparable <- !incompatible_target[match(ans$method, names(results))]
  hmd <- which(vapply(results, function(x) inherits(x, "MethDeconvResult") &&
    identical(x$method, "hmd"), logical(1)))
  if (length(hmd)) {
    target <- results[[hmd[[1L]]]]
    same_target <- vapply(results, function(x) {
      inherits(x, "MethDeconvResult") && identical(x$reference_id, target$reference_id) &&
        setequal(rownames(x$estimates), rownames(target$estimates)) &&
        identical(x$denominator %||% "within_reference", target$denominator)
    }, logical(1))
    ans$target_comparable <- ans$target_comparable & same_target[match(ans$method, names(results))]
  }
  ans$eligible <- ans$success & ans$converged &
    ans$valid_composition & ans$target_comparable &
    is.finite(ans$residual_rmse) & is.finite(ans$probe_retention) &
    ans$probe_retention >= min_probe_retention & !ans$severe_oor &
    (is.na(ans$reference_compatible) | ans$reference_compatible)
  ans$near_tie <- FALSE
  development_rows <- ans$eligible & is.finite(ans$benchmark_error)
  if (any(development_rows)) {
    best <- min(ans$benchmark_error[development_rows])
    threshold <- best + tie_band * max(best, .Machine$double.eps)
    ans$near_tie[development_rows] <- ans$benchmark_error[development_rows] <= threshold
  } else {
    ans$near_tie[ans$eligible] <- TRUE
  }
  ans$selection_group <- ifelse(!ans$eligible, 2L, ifelse(ans$near_tie, 0L, 1L))
  finite_or_inf <- function(x) ifelse(is.finite(x), x, Inf)
  ord <- order(
    ans$selection_group,
    -ifelse(is.finite(ans$probe_retention), ans$probe_retention, -Inf),
    finite_or_inf(ans$condition_number),
    finite_or_inf(ans$residual_rmse),
    finite_or_inf(ans$runtime_seconds),
    ans$warning_count,
    ans$method
  )
  ans <- ans[ord, , drop = FALSE]
  ans$quality_score <- seq_len(nrow(ans))
  ans$quality_score[!ans$eligible] <- Inf
  ans$selected <- FALSE
  if (any(ans$eligible)) ans$selected[which(ans$eligible)[[1L]]] <- TRUE
  ans$reason[!ans$success & ans$reason == ""] <- "method_failed"
  ans$reason[ans$success & !ans$converged] <- "non_convergence"
  ans$reason[ans$success & ans$converged & !ans$valid_composition] <-
    "invalid_composition_negative_or_sum_error"
  ans$reason[ans$success & is.finite(ans$probe_retention) &
               ans$probe_retention < min_probe_retention] <- "insufficient_probe_retention"
  ans$reason[ans$severe_oor] <- "severe_out_of_reference"
  ans$reason[!ans$target_comparable] <- "partial_mass_or_abstained_output_requires_matched_target_comparison"
  attr(ans, "abstained") <- !any(ans$selected)
  attr(ans, "abstention_reason") <- if (any(ans$selected)) "" else
    "No labelled result passed convergence, compatibility, retention and OOR gates."
  ans
}
