#' Calibrate a platform-stratified configuration recommender strictly from development runs
#'
#' Builds a development-frozen configuration lookup hierarchy containing both
#' platform-matched `(tissue, platform, resolution, reference_id, method)` ranks
#' and pooled `(tissue, resolution, reference_id, method)` fallback ranks, without
#' ever inspecting external cohorts.
#'
#' @param metrics_df Data frame of development benchmark results containing
#'   `dataset`, `tissue`, `platform`, `resolution`, `reference_id`, `method`, and `error_metric`.
#' @param error_metric Name of the scalar error column to minimize (default `"macro_rmse"`).
#' @param context_columns Context columns passed to `calibrate_recommender()`.
#' @return An `EpiDeconvRecommendationModel` extended with
#'   `platform_configuration_table` and `configuration_table`.
#' @export
calibrate_configuration_recommender <- function(
    metrics_df,
    error_metric = "macro_rmse",
    context_columns = intersect(c("tissue", "platform", "resolution"), names(metrics_df))) {
  metrics_df <- as.data.frame(metrics_df, stringsAsFactors = FALSE)
  req <- c("dataset", "tissue", "platform", "resolution", "reference_id", "method", error_metric)
  missing_cols <- setdiff(req, names(metrics_df))
  if (length(missing_cols)) {
    stop("metrics_df is missing required columns: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  allowed <- c("GSE167998", "GSE182379", "GSE77797", "GSE127824", "GSE180970")
  if (anyNA(metrics_df$dataset) || any(!metrics_df$dataset %in% allowed) ||
      ("role" %in% names(metrics_df) && any(metrics_df$role != "development"))) {
    stop("Configuration calibration accepts only the five designated development cohorts.", call. = FALSE)
  }
  valid <- metrics_df[is.finite(metrics_df[[error_metric]]), , drop = FALSE]
  if (!nrow(valid)) {
    stop("No finite benchmark rows are available for calibration.", call. = FALSE)
  }

  model <- calibrate_recommender(
    metrics = valid,
    error_metric = error_metric,
    context_columns = context_columns
  )

  # Normalize platform identifiers for canonical matching (keeping 450K distinct from EPIC).
  norm_plat <- function(x) {
    x <- trimws(as.character(x))
    x[tolower(x) %in% c("450k", "hm450", "humanmethylation450")] <- "450K"
    x[tolower(x) %in% c("epic", "epicv1", "methylationepic")] <- "EPICv1"
    x[tolower(x) %in% c("epicv2", "epic_v2", "methylationepicv2")] <- "EPICv2"
    x
  }
  valid$platform_norm <- norm_plat(valid$platform)
  valid$tissue_norm <- trimws(tolower(as.character(valid$tissue)))
  valid$resolution_norm <- trimws(tolower(as.character(valid$resolution)))

  agg_plat <- stats::aggregate(
    valid[[error_metric]],
    list(
      tissue = valid$tissue_norm,
      platform = valid$platform_norm,
      resolution = valid$resolution_norm,
      reference_id = as.character(valid$reference_id),
      method = as.character(valid$method)
    ),
    mean
  )
  names(agg_plat)[names(agg_plat) == "x"] <- "mean_error"

  agg_pool <- stats::aggregate(
    valid[[error_metric]],
    list(
      tissue = valid$tissue_norm,
      resolution = valid$resolution_norm,
      reference_id = as.character(valid$reference_id),
      method = as.character(valid$method)
    ),
    mean
  )
  names(agg_pool)[names(agg_pool) == "x"] <- "mean_error"

  model$platform_configuration_table <- agg_plat
  model$configuration_table <- agg_pool
  model$development_datasets <- sort(unique(valid$dataset))
  model$external_truth_used <- FALSE
  model$version <- "0.5.0"
  model
}

#' Platform-aware configuration lookup helper for recommend_configuration()
#'
#' Prevents 450K-only development summaries from disqualifying EPIC-native
#' references on EPICv1/EPICv2 targets, mapping EPICv2 to EPICv1 development
#' priors when no dedicated EPICv2 FACS development table is available.
#'
#' @keywords internal
.lookup_configuration_error <- function(benchmark_model, tissue, platform,
                                        high_resolution, reference_id,
                                        match_platform = TRUE) {
  if (!is.null(benchmark_model$development_datasets) &&
      any(!benchmark_model$development_datasets %in%
          c("GSE167998", "GSE182379", "GSE77797", "GSE127824", "GSE180970")))
    stop("Benchmark priors include a non-development cohort.", call. = FALSE)
  context_res <- if (isTRUE(high_resolution)) "high" else "broad"
  t_norm <- trimws(tolower(as.character(tissue)))
  p_norm <- trimws(as.character(platform))
  if (tolower(p_norm) %in% c("epic", "epicv1")) p_norm <- "EPICv1"
  if (tolower(p_norm) %in% c("epicv2", "epic_v2")) p_norm <- "EPICv2"
  if (tolower(p_norm) %in% c("450k", "hm450")) p_norm <- "450K"

  # Priority 1: Platform-stratified lookup (mapping EPICv2 -> EPICv1 if EPICv2 absent)
  if (isTRUE(match_platform) && !is.null(benchmark_model$platform_configuration_table)) {
    pt <- benchmark_model$platform_configuration_table
    pt$tissue <- trimws(tolower(as.character(pt$tissue)))
    pt$resolution <- trimws(tolower(as.character(pt$resolution)))
    sub <- pt[pt$tissue == t_norm & pt$platform == p_norm &
                pt$resolution == context_res & pt$reference_id == reference_id, , drop = FALSE]
    if (!nrow(sub) && identical(p_norm, "EPICv2")) {
      sub <- pt[pt$tissue == t_norm & pt$platform == "EPICv1" &
                  pt$resolution == context_res & pt$reference_id == reference_id, , drop = FALSE]
      if (nrow(sub)) {
        return(list(table = sub, context = paste(t_norm, "EPICv1_proxy_for_EPICv2", context_res, "configuration", sep = "|")))
      }
    }
    if (nrow(sub)) {
      return(list(table = sub, context = paste(t_norm, p_norm, context_res, "configuration", sep = "|")))
    }
  }

  # A known array generation must never inherit an unmatched 450K ranking.
  if (isTRUE(match_platform) && p_norm %in% c("450K", "EPICv1", "EPICv2")) {
    return(list(table = data.frame(), context = paste(t_norm, p_norm, context_res, "no_matched_prior", sep = "|")))
  }

  # Priority 2: Pooled fallback for unknown platforms or explicit legacy opt-out.
  if (!is.null(benchmark_model$configuration_table)) {
    ct <- benchmark_model$configuration_table
    ct$tissue <- trimws(tolower(as.character(ct$tissue)))
    ct$resolution <- trimws(tolower(as.character(ct$resolution)))
    sub <- ct[ct$tissue == t_norm & ct$resolution == context_res &
                ct$reference_id == reference_id, , drop = FALSE]
    if (nrow(sub)) {
      return(list(table = sub, context = paste(t_norm, context_res, "configuration", sep = "|")))
    }
  }

  list(table = data.frame(), context = NA_character_)
}

#' Platform-aware joint `(Reference Panel x Solver)` configuration recommender (v0.5.0)
#'
#' Extends `recommend_configuration()` with `match_platform = TRUE` so development
#' priors are matched by array generation (`450K` vs `EPICv1/EPICv2`) before falling
#' back to pooled configuration tables, while preserving full backward compatibility.
#'
#' @param input Methylation input or beta matrix.
#' @param references A reference or named list of references.
#' @param methods Candidate solver names.
#' @param tissue Target tissue.
#' @param tumour Whether the target is a tumour.
#' @param high_resolution Whether fine cell subtypes are requested.
#' @param benchmark_model Development-calibrated recommendation model.
#' @param min_probes Minimum common probes.
#' @param min_retention Minimum reference probe retention.
#' @param max_condition_number Maximum reference condition number.
#' @param match_platform Logical; match development error tables by array generation first.
#' @return Ranked data.frame of candidate `(reference_id, method)` configurations.
#' @export
recommend_configuration <- function(
    input,
    references,
    methods = c("epidish_rpc", "epidish_cbs", "pgnnls", "pca_pgnnls",
                "epidish_cp", "bvls", "lasso", "elastic_net", "ridge"),
    tissue = "unknown",
    tumour = FALSE,
    high_resolution = FALSE,
    benchmark_model = NULL,
    min_probes = 50L,
    min_retention = 0.5,
    max_condition_number = 2000,
    match_platform = TRUE) {
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  if (inherits(references, "MethReference")) {
    references <- stats::setNames(list(references), references$id)
  }
  if (!is.list(references) || !length(references) ||
      !all(vapply(references, inherits, logical(1L), "MethReference"))) {
    stop("references must be a MethReference or non-empty list of MethReference objects.",
         call. = FALSE)
  }
  if (is.null(names(references)) || any(names(references) == "")) {
    names(references) <- vapply(references, function(r) r$id, character(1L))
  }
  if (anyDuplicated(names(references))) {
    stop("Reference keys must be unique.", call. = FALSE)
  }

  blocks <- lapply(names(references), function(ref_key) {
    ref <- references[[ref_key]]
    rec <- recommend_deconvolution(
      input = input, tissue = tissue, tumour = tumour,
      high_resolution = high_resolution, reference = ref,
      benchmark_model = NULL
    )
    extra <- setdiff(methods, rec$method)
    if (length(extra)) {
      info <- list_methods()
      add_df <- data.frame(
        method = extra,
        rule_rank = max(rec$rule_rank) + 1L,
        reason = "User-requested candidate configuration.",
        warning = "",
        stringsAsFactors = FALSE
      )
      add_df <- merge(add_df, info[, c("method", "implemented", "dependency_installed", "runnable")],
                      by = "method", all.x = TRUE, sort = FALSE)
      add_df$platform <- input$platform
      add_df$benchmark_rank <- NA_real_
      add_df$benchmark_error <- NA_real_
      add_df$benchmark_context <- NA_character_
      comp <- check_compatibility(input, ref, min_probes = min_probes, min_retention = min_retention)
      add_df$reference_compatible <- comp$compatible
      add_df$probe_retention <- comp$retention
      add_df$final_score <- add_df$rule_rank + ifelse(add_df$runnable %in% FALSE, 100, 0) +
        ifelse(!comp$compatible, 1000, 0)
      add_df$rank <- NA_integer_
      rec <- rbind(rec[, names(add_df)], add_df)
    }
    rec <- rec[rec$method %in% methods, , drop = FALSE]
    if (!nrow(rec)) return(NULL)

    comp <- check_compatibility(input, ref, min_probes = min_probes, min_retention = min_retention)
    cond_num <- NA_real_
    median_fir <- NA_real_
    median_max_cii <- NA_real_
    if (comp$n_common >= 2L && ncol(ref$matrix) >= 2L) {
      A_al <- ref$matrix[comp$common_probes, , drop = FALSE]
      A_al <- A_al[rowSums(is.finite(A_al)) == ncol(A_al), , drop = FALSE]
      if (nrow(A_al) >= ncol(A_al)) {
        sv <- svd(scale(A_al, center = TRUE, scale = FALSE), nu = 0L, nv = 0L)$d
        cond_num <- if (length(sv) && min(sv) > .Machine$double.eps) max(sv) / min(sv) else Inf
        md <- tryCatch(diagnose_missingness(input, ref), error = function(e) NULL)
        if (!is.null(md)) {
          median_fir <- stats::median(md$sample_summary$fir, na.rm = TRUE)
          median_max_cii <- stats::median(md$sample_summary$max_cii, na.rm = TRUE)
        }
      }
    }

    rec$config_id <- paste(ref$id, rec$method, sep = "::")
    rec$reference_key <- ref_key
    rec$reference_id <- ref$id
    if (!is.null(benchmark_model)) {
      hit <- .lookup_configuration_error(
        benchmark_model = benchmark_model,
        tissue = tissue,
        platform = input$platform,
        high_resolution = high_resolution,
        reference_id = ref$id,
        match_platform = match_platform
      )
      if (nrow(hit$table)) {
        rec$benchmark_error <- hit$table$mean_error[match(rec$method, hit$table$method)]
        rec$benchmark_context <- hit$context
      }
    }
    rec$benchmark_rank <- rank(rec$benchmark_error, na.last = "keep", ties.method = "min")
    rec$final_score <- rec$final_score + ifelse(is.na(rec$benchmark_rank), 0, rec$benchmark_rank / 10)
    rec$reference_tissue <- ref$tissue
    rec$n_cell_types <- ncol(ref$matrix)
    rec$n_common_probes <- comp$n_common
    rec$condition_number <- cond_num
    rec$median_fir <- median_fir
    rec$median_max_cii <- median_max_cii
    tissue_match <- tolower(tissue) == "unknown" ||
      grepl(tolower(tissue), tolower(ref$tissue), fixed = TRUE) ||
      grepl(tolower(ref$tissue), tolower(tissue), fixed = TRUE)
    if (isTRUE(tumour) && grepl("blood|cord|pbmc|leuk", tolower(ref$tissue))) tissue_match <- FALSE
    rec$tissue_compatible <- tissue_match
    cond_ok <- is.na(cond_num) || cond_num <= max_condition_number
    rec$pre_gate_pass <- isTRUE(comp$compatible) && tissue_match && cond_ok & (rec$runnable %in% TRUE)
    rec$config_score <- rec$final_score +
      ifelse(!tissue_match, 500, 0) +
      ifelse(!cond_ok, 250, 0) -
      ifelse(is.finite(median_fir), 0.25 * median_fir, 0)
    rec
  })

  out <- do.call(rbind, Filter(Negate(is.null), blocks))
  if (is.null(out) || !nrow(out)) {
    stop("No candidate (reference, solver) configurations could be constructed.", call. = FALSE)
  }
  out <- out[order(!out$pre_gate_pass, out$config_score, out$condition_number), , drop = FALSE]
  out$config_rank <- seq_len(nrow(out))
  rownames(out) <- NULL
  out
}

#' Outcome-blind ensemble across Stage-2 eligible configurations
#'
#' Aggregates cell-type fraction estimates from admissible (`eligible == TRUE`)
#' `MethConfigSelection` outputs without consulting external ground truth.
#' Supports `"diagnostic_weighted"` (weights proportional to probe retention and
#' FIR, inversely proportional to residual RMSE and sqrt(CII)) and `"equal"`
#' averaging, while harmonizing subset labels across compatible references onto
#' the target cell taxonomy of the leading admissible configuration.
#'
#' @param selection_obj A `MethConfigSelection` object returned by `select_best_configuration()`.
#' @param weighting Ensemble weighting policy: `"diagnostic_weighted"` or `"equal"`.
#' @param reference_scope Whether to ensemble within `"top_compatible"` (configurations
#'   within the development near-tie band or top eligible reference) or `"all_eligible"`.
#' @param target_cells Optional character vector defining target cell rows when aggregating
#'   across compatible references of differing granularity; defaults to the rownames of
#'   `selection_obj$selected_result$estimates`.
#' @param user_target_cells Explicit subset taxonomy; preserves absolute reference mass.
#' @return A `MethDeconvResult` (or `NULL` with warning if `selection_obj$abstained` is `TRUE`),
#'   carrying `ensemble_weights` and `constituent_configs`.
#' @export
ensemble_admissible_configurations <- function(
    selection_obj,
    weighting = c("diagnostic_weighted", "equal"),
    reference_scope = c("top_compatible", "all_eligible"),
    target_cells = NULL,
    user_target_cells = target_cells) {
  if (!inherits(selection_obj, "MethConfigSelection")) {
    stop("selection_obj must be a MethConfigSelection object.", call. = FALSE)
  }
  weighting <- match.arg(weighting)
  reference_scope <- match.arg(reference_scope)
  if (isTRUE(selection_obj$abstained) || is.null(selection_obj$selected_result)) {
    warning("Selection abstained; no admissible configurations available for ensembling.",
            call. = FALSE)
    return(NULL)
  }

  rk <- selection_obj$ranking
  rk <- rk[rk$eligible %in% TRUE, , drop = FALSE]
  if (!nrow(rk)) {
    stop("No eligible configurations found in selection_obj.", call. = FALSE)
  }
  if (identical(reference_scope, "top_compatible")) {
    near_rows <- if ("near_tie" %in% names(rk)) rk[rk$near_tie %in% TRUE, , drop = FALSE] else rk[FALSE, , drop = FALSE]
    if (nrow(near_rows) >= 2L) {
      rk <- near_rows
    } else {
      top_ref <- rk$reference_id[[1L]]
      ref_rows <- rk[rk$reference_id == top_ref, , drop = FALSE]
      rk <- ref_rows
    }
  }

  if (is.null(user_target_cells)) user_target_cells <- selection_obj$user_target_cells
  if (!is.null(target_cells) && !is.null(user_target_cells) && !identical(target_cells, user_target_cells))
    stop("target_cells and user_target_cells must agree when both are supplied.", call. = FALSE)
  if (!is.null(user_target_cells)) target_cells <- user_target_cells
  base_fit <- selection_obj$selected_result
  if (is.null(target_cells)) {
    target_cells <- rownames(base_fit$estimates)
  }
  if (!is.character(target_cells) || !length(target_cells) || anyNA(target_cells) ||
      any(!nzchar(target_cells)) || anyDuplicated(target_cells)) {
    stop("target_cells must contain unique, non-empty cell labels.", call. = FALSE)
  }
  sample_ids <- colnames(base_fit$estimates)

  # Harmonize compatible reference taxonomies conservatively onto target_cells.
  map_to_target <- function(est_mat, target) {
    rn <- rownames(est_mat)
    canon_map <- c(
      B = "Bcell", Bcells = "Bcell", Neutro = "Neu", Eosino = "Eos",
      Bas = "Baso", CD4nv = "CD4Tnv", CD4mem = "CD4Tmem",
      CD8nv = "CD8Tnv", CD8mem = "CD8Tmem"
    )
    hit <- match(rn, names(canon_map))
    rn[!is.na(hit)] <- canon_map[hit[!is.na(hit)]]
    rownames(est_mat) <- rn
    target_lookup <- target
    hit <- match(target_lookup, names(canon_map))
    target_lookup[!is.na(hit)] <- canon_map[hit[!is.na(hit)]]
    if (anyDuplicated(rn) || anyDuplicated(target_lookup)) {
      stop("Cell labels must remain unique after alias normalization.", call. = FALSE)
    }
    if (any(grepl("nv|mem|Treg", target)) && any(startsWith(rownames(est_mat), "a"))) {
      sub_a <- est_mat[startsWith(rownames(est_mat), "a"), , drop = FALSE]
      rownames(sub_a) <- sub("^a", "", rownames(sub_a))
      est_mat <- sub_a
    }
    groups <- list(
      Bcell = c("Bcell", "Bnv", "Bmem"),
      CD4T  = c("CD4T", "CD4Tnv", "CD4Tmem", "Treg"),
      CD8T  = c("CD8T", "CD8Tnv", "CD8Tmem"),
      Gran  = c("Gran", "Neu", "Eos", "Baso"),
      Neu   = c("Neu", "Neutro")
    )
    groups <- lapply(groups, function(v) unique(c(v, paste0("a", v))))
    out <- matrix(NA_real_, nrow = length(target), ncol = ncol(est_mat),
                  dimnames = list(target, colnames(est_mat)))
    for (i in seq_along(target)) {
      ct <- target_lookup[[i]]
      if (ct %in% rownames(est_mat)) {
        out[i, ] <- est_mat[ct, ]
      } else if (ct %in% names(groups)) {
        z <- intersect(groups[[ct]], rownames(est_mat))
        required <- setdiff(groups[[ct]], c(ct, paste0("a", ct)))
        plain <- required[!startsWith(required, "a")]
        prefixed <- paste0("a", plain)
        complete <- if (all(plain %in% rownames(est_mat))) plain else if (all(prefixed %in% rownames(est_mat))) prefixed else character()
        if (length(complete)) out[i, ] <- colSums(est_mat[complete, , drop = FALSE])
      }
    }
    out
  }

  mapped_list <- list()
  sample_ok_list <- list()
  kept_idx <- integer()
  for (idx in seq_len(nrow(rk))) {
    cid <- rk$config_id[[idx]]
    fit <- selection_obj$all_results[[cid]]
    if (!inherits(fit, "MethDeconvResult")) next
    est_sub <- fit$estimates[, sample_ids, drop = FALSE]
    mapped <- map_to_target(est_sub, target_cells)
    finite_samples <- colSums(is.finite(mapped)) == nrow(mapped)
    if (any(finite_samples)) {
      sample_ok_list[[cid]] <- finite_samples
      mapped_list[[cid]] <- mapped
      kept_idx <- c(kept_idx, idx)
    }
  }
  if (!length(mapped_list)) {
    stop("None of the eligible fits could be mapped cleanly onto target_cells.", call. = FALSE)
  }
  rk <- rk[kept_idx, , drop = FALSE]

  if (identical(weighting, "equal")) {
    raw_w <- rep(1, nrow(rk))
  } else {
    ret <- ifelse(is.finite(rk$probe_retention), pmax(rk$probe_retention, 1e-4), 1)
    fir <- ifelse(is.finite(rk$median_fir), pmax(rk$median_fir, 1e-4), 1)
    res <- ifelse(is.finite(rk$residual_rmse), pmax(rk$residual_rmse, 1e-4), 1)
    cii <- ifelse(is.finite(rk$median_max_cii), pmax(rk$median_max_cii, 1), 1)
    raw_w <- (ret * fir) / (res * sqrt(cii))
  }
  if (!all(is.finite(raw_w)) || sum(raw_w) <= 0) raw_w <- rep(1, nrow(rk))
  w <- stats::setNames(raw_w / sum(raw_w), rk$config_id)

  common_samples <- Reduce(`&`, sample_ok_list)
  if (!any(common_samples)) stop("No common admissible samples for ensembling.", call. = FALSE)
  ens_est <- matrix(0, nrow = length(target_cells), ncol = length(sample_ids),
                    dimnames = list(target_cells, sample_ids))
  for (cid in names(w)) {
    ens_est <- ens_est + w[[cid]] * mapped_list[[cid]]
  }
  ens_est[, !common_samples] <- NA_real_
  # Enforce simplex projection only when ensembling full reference compositions
  # (not when extracting a strict subset such as PBMC 5-lineage or fine T-cell targets).
  if (isTRUE(base_fit$sum_to_one) && is.null(user_target_cells)) {
    for (j in which(common_samples)) {
      ens_est[, j] <- project_simplex(ens_est[, j])
    }
  }

  out <- base_fit
  out$constituent_diagnostics <- lapply(names(w), function(cid) {
    f <- selection_obj$all_results[[cid]]
    list(config_id = cid, residual_rmse = f$residual_rmse, diagnostics = f$diagnostics,
         convergence = f$convergence, reference_id = f$reference_id)
  })
  out$residual_rmse <- stats::setNames(rep(NA_real_, length(sample_ids)), sample_ids)
  out$diagnostics <- NULL
  out$convergence <- NULL
  out$common_probes <- character()
  out$reference_id <- NA_character_
  out$diagnostic_status <- "ensemble_requires_constituent_reconstruction"
  out$estimates <- ens_est
  out$raw_estimates <- ens_est
  out$sum_to_one <- isTRUE(base_fit$sum_to_one) && is.null(user_target_cells)
  out$sample_eligible <- stats::setNames(common_samples, sample_ids)
  out$expected_mass <- colSums(ens_est)
  out$target_cells <- target_cells
  out$method <- paste0("admissible_ensemble_", weighting)
  out$canonical_method <- out$method
  out$constituent_configs <- rk$config_id
  out$ensemble_weights <- w
  out$weighting <- weighting
  out$reference_scope <- reference_scope
  out
}

#' Head-to-head residual and OOR mismatch comparator diagnostics (s_OOR vs CETYGO vs 1 - partial R^2)
#'
#' Computes EpiDeconvHub's relative baseline-normalized `oor_score` (and empirical
#' upper-tail P value when calibration scores are supplied) alongside `cetygo_rmse`
#' (Seiler Vellame et al., Epigenetics 2023 reconstruction RMSE) and
#' `one_minus_partial_r2` (sample-variance unexplained fraction conditional on the reference-mean profile) on identical per-sample observed probe subspaces.
#'
#' @param input `MethArrayInput` or beta matrix.
#' @param result A `MethDeconvResult`.
#' @param reference The `MethReference` used for fitting.
#' @param calibration Optional named list or numeric vector of compatible in-reference
#'   calibration scores (`oor_score` or list with `oor_score`, `cetygo_rmse`,
#'   `one_minus_partial_r2`) to calculate empirical upper-tail P values for each metric.
#' @return A `data.frame` containing per-sample `oor_score`, `cetygo_rmse`,
#'   `one_minus_partial_r2`, `observed_probes`, and empirical upper-tail P values.
#' @export
diagnose_oor_comparators <- function(input, result, reference, calibration = NULL) {
  if (!is.null(result$constituent_configs))
    stop("Ensemble diagnostics require constituent reconstructions; use constituent_diagnostics.", call. = FALSE)
  if (!inherits(result, "MethDeconvResult")) stop("result must be a MethDeconvResult.", call. = FALSE)
  if (!inherits(reference, "MethReference")) stop("reference must be a MethReference.", call. = FALSE)
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)

  probes <- Reduce(intersect, list(result$common_probes, rownames(input$beta), rownames(reference$matrix)))
  samples <- intersect(colnames(input$beta), colnames(result$estimates))
  if (!length(probes) || !length(samples)) {
    stop("No common probes or samples between input, result, and reference.", call. = FALSE)
  }

  x <- input$beta[probes, samples, drop = FALSE]
  A <- reference$matrix[probes, , drop = FALSE]
  p <- result$estimates[colnames(A), samples, drop = FALSE]
  ref_mean <- rowMeans(A, na.rm = TRUE)

  n <- length(samples)
  oor_score <- rep(NA_real_, n)
  cetygo_rmse <- rep(NA_real_, n)
  one_minus_pr2 <- rep(NA_real_, n)
  obs_n <- integer(n)

  pred <- A %*% p
  for (j in seq_len(n)) {
    ok <- is.finite(x[, j]) & is.finite(pred[, j]) & is.finite(ref_mean)
    obs_n[[j]] <- sum(ok)
    if (!obs_n[[j]]) next
    xj <- x[ok, j]
    res <- xj - pred[ok, j]
    sse <- sum(res^2)
    base_e <- sum((xj - ref_mean[ok])^2)
    tot_e <- sum((xj - mean(xj))^2)

    cetygo_rmse[[j]] <- sqrt(sse / obs_n[[j]])
    oor_score[[j]] <- sqrt(sse / max(base_e, .Machine$double.eps))
    if (length(xj) >= 4L) {
      pr <- pred[ok, j]
      null_mean <- ref_mean[ok]
      reduced <- stats::lm.fit(cbind(1, null_mean), pr)$residuals
      full <- stats::lm.fit(cbind(1, null_mean, xj), pr)$residuals
      reduced_sse <- sum(reduced^2)
      if (reduced_sse > .Machine$double.eps)
        one_minus_pr2[[j]] <- min(1, max(0, sum(full^2) / reduced_sse))
    }
  }

  calc_emp_p <- function(vals, cal_vec) {
    if (is.null(cal_vec)) return(rep(NA_real_, length(vals)))
    cal_vec <- cal_vec[is.finite(cal_vec)]
    if (!length(cal_vec)) return(rep(NA_real_, length(vals)))
    vapply(vals, function(z) {
      if (!is.finite(z)) NA_real_ else (1 + sum(cal_vec >= z)) / (length(cal_vec) + 1)
    }, numeric(1L))
  }

  cal_oor <- if (is.list(calibration)) calibration$oor_score else calibration
  cal_cet <- if (is.list(calibration)) calibration$cetygo_rmse else NULL
  cal_pr2 <- if (is.list(calibration)) calibration$one_minus_partial_r2 else NULL

  data.frame(
    sample_id = samples,
    observed_probes = obs_n,
    oor_score = oor_score,
    cetygo_rmse = cetygo_rmse,
    one_minus_partial_r2 = one_minus_pr2,
    oor_empirical_p = calc_emp_p(oor_score, cal_oor),
    cetygo_empirical_p = calc_emp_p(cetygo_rmse, cal_cet),
    pr2_empirical_p = calc_emp_p(one_minus_pr2, cal_pr2),
    stringsAsFactors = FALSE
  )
}

#' Cohort-independent single-sample local reference-correlation imputation (reference-correlation baseline)
#'
#' Imputes missing aligned probe entries for each sample independently using only the
#' supplied `MethReference` structure and that sample's observed finite measurements
#' (guaranteeing single-sample invariance for fair head-to-head comparison against
#' exact `sample_subspace` solving without imputation).
#'
#' @param input `MethArrayInput` or CpG-by-sample beta matrix.
#' @param reference `MethReference` providing probe means and inter-probe similarity across cell types.
#' @param k Number of nearest correlated observed reference probes used to predict each missing locus.
#' @return A `MethArrayInput` object with aligned reference probes imputed in `[0, 1]`.
#' @export
impute_single_sample_reference_knn <- function(input, reference, k = 5L) {
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  if (!inherits(reference, "MethReference")) stop("reference must be a MethReference.", call. = FALSE)
  k <- as.integer(k)
  if (length(k) != 1L || is.na(k) || k < 1L) stop("k must be a positive integer.", call. = FALSE)

  common <- intersect(rownames(input$beta), rownames(reference$matrix))
  if (length(common) < 2L) stop("At least 2 common probes are required.", call. = FALSE)

  A <- reference$matrix[common, , drop = FALSE]
  keep <- rowSums(is.finite(A)) == ncol(A)
  A <- A[keep, , drop = FALSE]
  B_out <- input$beta
  sub_B <- B_out[rownames(A), , drop = FALSE]

  if (!any(!is.finite(sub_B))) {
    return(input)
  }

  mu <- rowMeans(A)
  A_centered <- sweep(A, 1L, mu, `-`)
  norms <- sqrt(rowSums(A_centered^2))
  norms[norms <= 1e-12] <- 1e-12
  A_unit <- sweep(A_centered, 1L, norms, `/`)
  # Compute similarities only for missing loci, avoiding a P-by-P allocation.

  for (j in seq_len(ncol(sub_B))) {
    col_j <- sub_B[, j]
    miss_idx <- which(!is.finite(col_j))
    if (!length(miss_idx)) next
    obs_idx <- which(is.finite(col_j))
    if (!length(obs_idx)) next
    dev_obs <- col_j[obs_idx] - mu[obs_idx]

    for (mi in miss_idx) {
      sims <- as.vector(A_unit[obs_idx, , drop = FALSE] %*% A_unit[mi, ])
      pos <- which(is.finite(sims) & sims > 0)
      if (!length(pos)) {
        sub_B[mi, j] <- min(1, max(0, mu[[mi]]))
      } else {
        ord <- pos[order(sims[pos], decreasing = TRUE)]
        top_sel <- ord[seq_len(min(k, length(ord)))]
        w <- sims[top_sel]
        w <- w / sum(w)
        pred_val <- mu[[mi]] + sum(w * dev_obs[top_sel])
        sub_B[mi, j] <- min(1, max(0, pred_val))
      }
    }
  }

  B_out[rownames(A), ] <- sub_B
  read_methylation(B_out, platform = input$platform, metadata = input$metadata)
}

# Compatibility spelling for analyses written for version 0.5.0.
recommend_configuration_v05 <- recommend_configuration
