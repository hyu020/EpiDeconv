#' Calibrate a platform-stratified configuration recommender from development benchmarks
#'
#' Builds a development-calibrated configuration lookup hierarchy containing both
#' platform-matched `(tissue, platform, resolution, reference_id, method)` ranks
#' and pooled `(tissue, resolution, reference_id, method)` fallback ranks. Supports
#' user-supplied development cohorts while preventing accidental leakage of
#' held-out validation datasets.
#'
#' @param metrics_df Data frame of development benchmark results containing
#'   `dataset`, `tissue`, `platform`, `resolution`, `reference_id`, `method`, and `error_metric`.
#' @param error_metric Name of the scalar error column to minimize (default `"macro_rmse"`).
#' @param context_columns Context columns passed to [calibrate_recommender()].
#' @param disallowed_datasets Optional character vector of held-out validation cohort
#'   identifiers that must never enter calibration (defaults to the study's locked
#'   external evaluation cohorts).
#' @return An `EpiDeconvRecommendationModel` extended with
#'   `platform_configuration_table` and `configuration_table`.
#' @examples
#' df <- data.frame(
#'   dataset = c("DevCohort1", "DevCohort1"),
#'   tissue = c("adult blood", "adult blood"),
#'   platform = c("EPICv1", "EPICv1"),
#'   resolution = c("broad", "broad"),
#'   reference_id = c("IDOL", "IDOL"),
#'   method = c("pgnnls", "pca_pgnnls"),
#'   macro_rmse = c(0.025, 0.022)
#' )
#' calibrate_configuration_recommender(df)$platform_configuration_table
#' @export
calibrate_configuration_recommender <- function(
    metrics_df,
    error_metric = "macro_rmse",
    context_columns = intersect(c("tissue", "platform", "resolution"), names(metrics_df)),
    disallowed_datasets = c("GSE110554", "GSE112618", "GSE180683", "HCV59")) {
  metrics_df <- as.data.frame(metrics_df, stringsAsFactors = FALSE)
  req <- c("dataset", "tissue", "platform", "resolution", "reference_id", "method", error_metric)
  missing_cols <- setdiff(req, names(metrics_df))
  if (length(missing_cols)) {
    stop("metrics_df is missing required columns: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  ds_vec <- trimws(as.character(metrics_df$dataset))
  if (anyNA(ds_vec) || any(!nzchar(ds_vec))) {
    stop("dataset identifiers in metrics_df must be non-empty.", call. = FALSE)
  }
  if (length(disallowed_datasets) && any(ds_vec %in% disallowed_datasets)) {
    stop("Held-out external validation cohorts cannot be used for configuration calibration.",
         call. = FALSE)
  }
  if ("role" %in% names(metrics_df) &&
      any(tolower(trimws(as.character(metrics_df$role))) != "development")) {
    stop("Configuration calibration requires role == 'development' for all rows.",
         call. = FALSE)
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
  model$development_datasets <- sort(unique(trimws(as.character(valid$dataset))))
  model$external_truth_used <- FALSE
  model$version <- "0.6.0"
  model
}

#' Platform-aware configuration lookup helper
#' @keywords internal
#' @noRd
.lookup_configuration_error <- function(benchmark_model, tissue, platform,
                                        high_resolution, reference_id,
                                        match_platform = TRUE) {
  disallowed <- c("GSE110554", "GSE112618", "GSE180683", "HCV59")
  if (!is.null(benchmark_model$development_datasets) &&
      any(benchmark_model$development_datasets %in% disallowed)) {
    stop("Benchmark priors include a held-out external validation cohort.", call. = FALSE)
  }
  context_res <- if (isTRUE(high_resolution)) "high" else "broad"
  t_norm <- trimws(tolower(as.character(tissue)))
  p_norm <- trimws(as.character(platform))
  if (tolower(p_norm) %in% c("epic", "epicv1")) p_norm <- "EPICv1"
  if (tolower(p_norm) %in% c("epicv2", "epic_v2")) p_norm <- "EPICv2"
  if (tolower(p_norm) %in% c("450k", "hm450")) p_norm <- "450K"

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

  if (isTRUE(match_platform) && p_norm %in% c("450K", "EPICv1", "EPICv2")) {
    return(list(table = data.frame(), context = paste(t_norm, p_norm, context_res, "no_matched_prior", sep = "|")))
  }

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

#' Platform-aware joint `(Reference Panel x Solver)` configuration recommender
#'
#' Ranks candidate `(reference_id, method)` pairs by matching development priors
#' to array generation (`450K` vs `EPICv1`/`EPICv2`) and evaluating pre-fit
#' compatibility, conditioning, and subspace Fisher information retention.
#'
#' @param input Methylation input or beta matrix.
#' @param references A `MethReference` or named list of `MethReference` objects.
#' @param methods Candidate solver names.
#' @param tissue Target tissue.
#' @param tumour Whether the target is a tumour.
#' @param high_resolution Whether fine cell subtypes are requested.
#' @param benchmark_model Development-calibrated recommendation model.
#' @param min_probes Minimum common probes.
#' @param min_retention Minimum reference probe retention.
#' @param max_condition_number Maximum reference condition number.
#' @param match_platform Logical; match development error tables by array generation first.
#' @return Ranked `data.frame` of candidate `(reference_id, method)` configurations.
#' @examples
#' A <- matrix(runif(180), nrow = 60, ncol = 3,
#'             dimnames = list(paste0("cg", seq_len(60)), c("A", "B", "C")))
#' ref <- create_reference(A, id = "toy", tissue = "synthetic")
#' recommend_configuration(A[, 1:2], list(toy = ref), methods = c("pgnnls", "pca_pgnnls"))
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
#' Supports `"diagnostic_weighted"` (cohort median diagnostics), `"equal"`
#' averaging, and `"sample_diagnostic"` (sample-local diagnostic weights
#' preserving single-sample invariance for a fixed candidate set). Failed arrays
#' retain `NA` estimates without discarding usable samples.
#'
#' @param selection_obj A `MethConfigSelection` object returned by [select_best_configuration()].
#' @param weighting Ensemble weighting policy: `"diagnostic_weighted"`, `"equal"`,
#'   or `"sample_diagnostic"`.
#' @param reference_scope Whether to ensemble within `"top_compatible"` (configurations
#'   within the development near-tie band or top eligible reference) or `"all_eligible"`.
#' @param target_cells Optional character vector defining target cell rows when aggregating
#'   across compatible references of differing granularity; defaults to the rownames of
#'   `selection_obj$selected_result$estimates`.
#' @param user_target_cells Explicit subset taxonomy; preserves absolute reference mass.
#' @return A `MethDeconvResult` (or `NULL` with warning if `selection_obj$abstained` is `TRUE`),
#'   carrying `ensemble_weights`, `constituent_configs`, `sample_eligible`, and
#'   optional `sample_weights`.
#' @examples
#' A <- matrix(runif(180), nrow = 60, ncol = 3,
#'             dimnames = list(paste0("cg", seq_len(60)), c("Bcell", "CD4T", "Mono")))
#' ref <- create_reference(A, id = "toy", tissue = "adult blood")
#' beta <- A %*% matrix(c(0.2, 0.5, 0.3, 0.4, 0.3, 0.3), nrow = 3,
#'                      dimnames = list(c("Bcell", "CD4T", "Mono"), c("S1", "S2")))
#' sel <- select_best_configuration(beta, list(toy = ref),
#'                                  methods = c("pgnnls", "pca_pgnnls"),
#'                                  tissue = "adult blood")
#' ens <- ensemble_admissible_configurations(sel, weighting = "sample_diagnostic")
#' ens$estimates
#' @export
ensemble_admissible_configurations <- function(
    selection_obj,
    weighting = c("diagnostic_weighted", "equal", "sample_diagnostic"),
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
      rk <- rk[rk$reference_id == top_ref, , drop = FALSE]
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

  mapped_list <- list()
  sample_ok_list <- list()
  kept_idx <- integer()
  for (idx in seq_len(nrow(rk))) {
    cid <- rk$config_id[[idx]]
    fit <- selection_obj$all_results[[cid]]
    if (!inherits(fit, "MethDeconvResult")) next
    est_sub <- fit$estimates[, sample_ids, drop = FALSE]
    mapped <- .map_estimates_to_target(est_sub, target_cells)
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
  common_samples <- Reduce(`&`, sample_ok_list)
  if (!any(common_samples)) stop("No common admissible samples for ensembling.", call. = FALSE)

  sample_weights <- NULL
  ens_est <- matrix(NA_real_, nrow = length(target_cells), ncol = length(sample_ids),
                    dimnames = list(target_cells, sample_ids))
  if (identical(weighting, "sample_diagnostic")) {
    cids <- rk$config_id
    m_cnt <- length(cids)
    n_cnt <- length(sample_ids)
    raw_mat <- matrix(1, nrow = m_cnt, ncol = n_cnt, dimnames = list(cids, sample_ids))
    align_vec <- function(v, fallback) {
      if (is.null(v) || !length(v)) return(rep(fallback, n_cnt))
      if (!is.null(names(v)) && all(sample_ids %in% names(v))) {
        as.numeric(v[sample_ids])
      } else if (length(v) == n_cnt) {
        as.numeric(v)
      } else {
        rep(fallback, n_cnt)
      }
    }
    for (i in seq_len(m_cnt)) {
      cid <- cids[[i]]
      fit <- selection_obj$all_results[[cid]]
      ret_fb <- if (is.finite(rk$probe_retention[[i]])) rk$probe_retention[[i]] else 1
      fir_fb <- if (is.finite(rk$median_fir[[i]])) rk$median_fir[[i]] else 1
      res_fb <- if (is.finite(rk$residual_rmse[[i]])) rk$residual_rmse[[i]] else 1
      cii_fb <- if (is.finite(rk$median_max_cii[[i]])) rk$median_max_cii[[i]] else 1
      ret_v <- align_vec(fit$sample_probe_retention, ret_fb)
      res_v <- align_vec(fit$residual_rmse, res_fb)
      ss_df <- fit$missingness_diagnostics$sample_summary
      if (is.data.frame(ss_df) && nrow(ss_df)) {
        idx_s <- match(sample_ids, ss_df$sample_id)
        fir_v <- if (!anyNA(idx_s)) as.numeric(ss_df$fir[idx_s]) else align_vec(NULL, fir_fb)
        cii_v <- if (!anyNA(idx_s)) as.numeric(ss_df$max_cii[idx_s]) else align_vec(NULL, cii_fb)
      } else {
        fir_v <- rep(fir_fb, n_cnt)
        cii_v <- rep(cii_fb, n_cnt)
      }
      ret_v[!is.finite(ret_v)] <- ret_fb
      fir_v[!is.finite(fir_v)] <- fir_fb
      res_v[!is.finite(res_v)] <- res_fb
      cii_v[!is.finite(cii_v)] <- cii_fb
      raw_mat[i, ] <- (pmax(ret_v, 1e-4) * pmax(fir_v, 1e-4)) /
        (pmax(res_v, 1e-4) * sqrt(pmax(cii_v, 1)))
    }
    w_mat <- matrix(NA_real_, nrow = m_cnt, ncol = n_cnt, dimnames = list(cids, sample_ids))
    for (j in which(common_samples)) {
      col_w <- raw_mat[, j]
      if (!all(is.finite(col_w)) || sum(col_w) <= 0) col_w <- rep(1, m_cnt)
      w_mat[, j] <- col_w / sum(col_w)
      col_est <- rep(0, length(target_cells))
      for (i in seq_len(m_cnt)) {
        col_est <- col_est + w_mat[i, j] * mapped_list[[cids[[i]]]][, j]
      }
      ens_est[, j] <- col_est
    }
    sample_weights <- w_mat
    w <- stats::setNames(rowMeans(w_mat, na.rm = TRUE), cids)
  } else {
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
    ens_est[, common_samples] <- 0
    for (cid in names(w)) {
      ens_est[, common_samples] <- ens_est[, common_samples, drop = FALSE] +
        w[[cid]] * mapped_list[[cid]][, common_samples, drop = FALSE]
    }
  }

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
  out$sample_weights <- sample_weights
  out$weighting <- weighting
  out$reference_scope <- reference_scope
  out
}

#' Head-to-head residual and OOR mismatch comparator diagnostics
#'
#' Evaluates four residual-based mismatch scores on identical per-sample observed
#' probe subspaces: EpiDeconv's dimensionless reference-mean-normalized
#' `oor_score`, reconstruction RMSE `cetygo_rmse` (Seiler Vellame et al., 2023),
#' reference-mean-conditioned `one_minus_partial_r2` (matching
#' `deconvR::findPartialRsquared` via linear regression of `predicted` on
#' `1 + reference_mean + observed` vs `1 + reference_mean`), and unconditioned
#' `one_minus_r2` (`SSE / TSS`).
#'
#' @param input `MethArrayInput` or beta matrix.
#' @param result A single-reference `MethDeconvResult`.
#' @param reference The `MethReference` used for fitting.
#' @param calibration Optional numeric vector (`oor_score`) or named list/data.frame
#'   containing compatible in-reference calibration scores (`oor_score`,
#'   `cetygo_rmse`, `one_minus_partial_r2`, `one_minus_r2`) for finite-sample
#'   empirical upper-tail P values.
#' @return A `data.frame` containing per-sample `observed_probes`, `oor_score`,
#'   `cetygo_rmse`, `one_minus_partial_r2`, `one_minus_r2`, and corresponding
#'   empirical upper-tail P values.
#' @examples
#' A <- matrix(runif(180), nrow = 60, ncol = 3,
#'             dimnames = list(paste0("cg", seq_len(60)), c("A", "B", "C")))
#' ref <- create_reference(A, id = "toy", tissue = "synthetic")
#' beta <- A %*% matrix(c(0.2, 0.3, 0.5), ncol = 1,
#'                      dimnames = list(c("A", "B", "C"), "S1"))
#' fit <- deconvolve(beta, ref)
#' diagnose_oor_comparators(beta, fit, ref)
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
  one_minus_r2 <- rep(NA_real_, n)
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
    one_minus_r2[[j]] <- sse / max(tot_e, .Machine$double.eps)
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
  cal_r2 <- if (is.list(calibration)) calibration$one_minus_r2 else NULL

  data.frame(
    sample_id = samples,
    observed_probes = obs_n,
    oor_score = oor_score,
    s_oor = unname(simplex_oor_score(A, x)),
    cetygo_rmse = cetygo_rmse,
    one_minus_partial_r2 = one_minus_pr2,
    one_minus_r2 = one_minus_r2,
    oor_empirical_p = calc_emp_p(oor_score, cal_oor),
    cetygo_empirical_p = calc_emp_p(cetygo_rmse, cal_cet),
    pr2_empirical_p = calc_emp_p(one_minus_pr2, cal_pr2),
    r2_empirical_p = calc_emp_p(one_minus_r2, cal_r2),
    stringsAsFactors = FALSE
  )
}

#' Cohort-independent single-sample reference-correlation KNN imputation
#'
#' Imputes missing aligned probe entries for each sample independently using only
#' the supplied `MethReference` correlation structure and that sample's observed
#' finite measurements (preserving single-sample invariance as a distinct
#' reference-correlation baseline rather than genome-wide co-methylation models).
#'
#' @param input `MethArrayInput` or CpG-by-sample beta matrix.
#' @param reference `MethReference` providing probe means and inter-probe similarity across cell types.
#' @param k Number of nearest positively correlated observed reference probes (default `5L`).
#' @return A `MethArrayInput` object with aligned reference probes imputed in `[0, 1]`.
#' @examples
#' A <- matrix(runif(180), nrow = 60, ncol = 3,
#'             dimnames = list(paste0("cg", seq_len(60)), c("A", "B", "C")))
#' ref <- create_reference(A, id = "toy", tissue = "synthetic")
#' beta <- cbind(S1 = A[, 1], S2 = A[, 2])
#' beta[1:5, 1] <- NA_real_
#' imputed <- impute_single_sample_reference_knn(beta, ref, k = 3)
#' anyNA(imputed$beta[, 1])
#' @export
impute_single_sample_reference_knn <- function(input, reference, k = 5L) {
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  if (!inherits(reference, "MethReference")) stop("reference must be a MethReference.", call. = FALSE)
  k <- as.integer(k)
  if (length(k) != 1L || is.na(k) || k < 1L) stop("k must be a positive integer.", call. = FALSE)

  common <- intersect(rownames(reference$matrix), rownames(input$beta))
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
