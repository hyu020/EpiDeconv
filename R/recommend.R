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
.method_registry$runner <- NA_character_
.method_registry$runner[.method_registry$method %in%
  c("pgnnls", "ridge", "ols", "epidish_rpc", "epidish_cp", "epidish_cbs",
    "houseman_cp", "methylcc", "hitimed", "hibed", "methylresolver",
    "episcore", "refactor", "bvls", "lasso", "elastic_net")] <- "deconvolve"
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
#' @param refresh_availability Test optional dependency availability.
#' @return Method capability table.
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
#' @return A one-row data frame of registry and support counts.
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
#' @param method Method identifier.
#' @return One-row data frame.
#' @export
method_info <- function(method) {
  registry <- list_methods()
  hit <- registry[registry$method == method, , drop = FALSE]
  if (!nrow(hit)) stop("Unknown method: ", method, call. = FALSE)
  hit
}

#' Calibrate a benchmark-informed recommendation model
#' @param metrics Data frame containing method and an error metric, with optional context columns.
#' @param error_metric Name of the error column; lower is better.
#' @param context_columns Columns defining application contexts.
#' @return An EpiDeconvRecommendationModel object.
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
#' @param input Methylation input or beta matrix.
#' @param tissue Tissue label.
#' @param tumour Is the sample tumour tissue?
#' @param high_resolution Request fine immune subtypes?
#' @param reference Optional reference for compatibility diagnostics.
#' @param benchmark_model Optional model from `calibrate_recommender()`.
#' @return Ranked recommendation data frame.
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
  ans <- do.call(rbind, rows)
  info <- list_methods()
  ans <- merge(ans, info[, c("method", "implemented", "dependency_installed", "runnable")],
               by = "method", all.x = TRUE, sort = FALSE)
  ans$platform <- input$platform
  ans$benchmark_rank <- NA_real_
  ans$benchmark_error <- NA_real_
  ans$benchmark_context <- NA_character_
  if (!is.null(benchmark_model)) {
    if (!inherits(benchmark_model, "EpiDeconvRecommendationModel")) {
      stop("benchmark_model must come from calibrate_recommender().", call. = FALSE)
    }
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
  ans <- ans[order(ans$final_score, ans$rule_rank), , drop = FALSE]
  ans$rank <- seq_len(nrow(ans))
  ans
}

#' Select a result using diagnostics and optional recommendations
#' @param results Named list returned by `deconvolve_many()`.
#' @param recommendations Optional output from `recommend_deconvolution()`.
#' @return Ranked method-level quality table.
#' @export
select_best_result <- function(results, recommendations = NULL) {
  if (!is.list(results) || !length(results)) stop("results must be a non-empty list.", call. = FALSE)
  rows <- lapply(names(results), function(method) {
    fit <- results[[method]]
    if (inherits(fit, "MethDeconvFailure")) {
      return(data.frame(method, success = FALSE, quality_score = Inf,
                        residual_rmse = NA_real_, warning_count = NA_integer_,
                        reason = fit$error, stringsAsFactors = FALSE))
    }
    if (!inherits(fit, "MethDeconvResult")) {
      return(data.frame(
        method, success = FALSE, quality_score = Inf,
        residual_rmse = NA_real_, warning_count = NA_integer_,
        reason = "Result is not a labelled MethDeconvResult and cannot be ranked by reconstruction error.",
        stringsAsFactors = FALSE
      ))
    }
    residual <- mean(fit$residual_rmse, na.rm = TRUE)
    if (!is.finite(residual)) residual <- Inf
    warning_count <- length(fit$diagnostics$warnings)
    data.frame(method, success = TRUE,
               quality_score = residual + warning_count,
               residual_rmse = residual, warning_count = warning_count,
               reason = "", stringsAsFactors = FALSE)
  })
  ans <- do.call(rbind, rows)
  if (!is.null(recommendations)) {
    ans$recommendation_rank <- recommendations$rank[match(ans$method, recommendations$method)]
    ans$quality_score <- ans$quality_score + ifelse(is.na(ans$recommendation_rank), 1, ans$recommendation_rank / 100)
  }
  ans <- ans[order(ans$quality_score), , drop = FALSE]
  ans$selected <- seq_len(nrow(ans)) == 1L
  ans
}
