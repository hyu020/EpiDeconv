#' Map cell-type fraction matrices conservatively onto a target cell taxonomy
#' @keywords internal
#' @noRd
.map_estimates_to_target <- function(est_mat, target) {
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
      required <- setdiff(groups[[ct]], c(ct, paste0("a", ct)))
      plain <- required[!startsWith(required, "a")]
      prefixed <- paste0("a", plain)
      complete <- if (all(plain %in% rownames(est_mat))) {
        plain
      } else if (all(prefixed %in% rownames(est_mat))) {
        prefixed
      } else {
        character()
      }
      if (length(complete)) out[i, ] <- colSums(est_mat[complete, , drop = FALSE])
    }
  }
  out
}

#' @keywords internal
#' @noRd
.normalize_reference_list <- function(references) {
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
  by_id <- stats::setNames(references, vapply(references, function(r) r$id, character(1L)))
  list(by_key = references, by_id = by_id)
}

#' Freeze a deconvolution policy for strictly sample-invariant deployment
#'
#' Locks a single `(reference, solver)` configuration or an admissible ensemble
#' (fixed scalar weights or sample-local `"sample_diagnostic"` weights), optional
#' empirical OOR null distributions, and per-sample quality thresholds into an
#' immutable `MethFrozenPolicy` object so subsequent predictions on new arrays or
#' batches depend strictly on each sample's own observed profile.
#'
#' @param x A `MethConfigSelection`, an ensemble/single `MethDeconvResult`, or a
#'   character vector of `"reference_id::method"` configuration identifiers.
#' @param references A `MethReference` or named list of `MethReference` objects
#'   covering every reference in the policy.
#' @param weights Optional weight mode (`"equal"`, `"sample_diagnostic"`, or
#'   `"fixed"`) or numeric vector matching `x` when `x` is a character vector.
#' @param target_cells Optional character vector of output cell names.
#' @param user_target_cells Optional subset cell labels preserving absolute mass.
#' @param sum_to_one Logical; project full-taxonomy outputs onto the unit simplex.
#' @param oor_calibration Optional named list of finite in-reference `oor_score`
#'   null vectors indexed by `reference_id`.
#' @param oor_alpha Empirical OOR rejection threshold (default `0.01`).
#' @param cii_gate Per-sample `max_cii` diagnostic warning threshold (default `6.0`).
#' @param min_probes Minimum observed signature probes per sample (default `50L`).
#' @param min_retention Minimum fraction of reference signature probes per sample (default `0.5`).
#' @param cbs_nu Optional scalar or named numeric vector of CBS tuning values.
#' @param conformal_calibrator Optional independently pre-fitted MethConformalCalibrator.
#' @param extra_args Optional named list of fixed solver arguments passed to [deconvolve()].
#' @return A `MethFrozenPolicy` object for [deconvolve_frozen()].
#' @examples
#' A <- matrix(runif(180), nrow = 60, ncol = 3,
#'             dimnames = list(paste0("cg", seq_len(60)), c("Bcell", "CD4T", "Mono")))
#' ref <- create_reference(A, id = "toy", tissue = "adult blood")
#' pol <- freeze_deconv_policy(c("toy::pgnnls", "toy::pca_pgnnls"),
#'                             references = list(toy = ref),
#'                             weights = "sample_diagnostic")
#' pol
#' @export
freeze_deconv_policy <- function(
    x,
    references,
    weights = NULL,
    target_cells = NULL,
    user_target_cells = NULL,
    sum_to_one = TRUE,
    oor_calibration = list(),
    oor_alpha = 0.01,
    cii_gate = 6.0,
    min_probes = 50L,
    min_retention = 0.5,
    cbs_nu = NULL,
    extra_args = list(),
    conformal_calibrator = NULL) {
  if (!is.null(conformal_calibrator) && !inherits(conformal_calibrator, "MethConformalCalibrator"))
    stop("conformal_calibrator must be a MethConformalCalibrator.", call. = FALSE)
  ref_idx <- .normalize_reference_list(references)
  if (!is.list(oor_calibration)) {
    stop("oor_calibration must be a named list of numeric null vectors.", call. = FALSE)
  }
  if (!is.finite(oor_alpha) || oor_alpha <= 0 || oor_alpha >= 1) {
    stop("oor_alpha must lie in (0, 1).", call. = FALSE)
  }
  if (!is.finite(cii_gate) || cii_gate < 1) {
    stop("cii_gate must be >= 1.", call. = FALSE)
  }

  configs <- character()
  fixed_weights <- NULL
  weight_mode <- "fixed"

  if (inherits(x, "MethConfigSelection")) {
    if (isTRUE(x$abstained) || is.null(x$selected_result)) {
      stop("Cannot freeze an abstained MethConfigSelection.", call. = FALSE)
    }
    if (is.null(user_target_cells)) user_target_cells <- x$user_target_cells
    if (!is.null(x$ensemble_result) && is.null(weights)) {
      ens <- x$ensemble_result
      configs <- ens$constituent_configs
      if (identical(ens$weighting, "sample_diagnostic")) {
        weight_mode <- "sample_diagnostic"
      } else {
        fixed_weights <- ens$ensemble_weights
        weight_mode <- "fixed"
      }
      if (is.null(target_cells)) target_cells <- rownames(ens$estimates)
      sum_to_one <- isTRUE(ens$sum_to_one)
    } else if (!is.null(weights) && is.character(weights)) {
      ens <- ensemble_admissible_configurations(
        x, weighting = weights[[1L]], user_target_cells = user_target_cells
      )
      configs <- ens$constituent_configs
      if (identical(weights[[1L]], "sample_diagnostic")) {
        weight_mode <- "sample_diagnostic"
      } else {
        fixed_weights <- ens$ensemble_weights
        weight_mode <- "fixed"
      }
      if (is.null(target_cells)) target_cells <- rownames(ens$estimates)
      sum_to_one <- isTRUE(ens$sum_to_one)
    } else {
      configs <- x$selected_config
      fixed_weights <- stats::setNames(1, configs)
      weight_mode <- "fixed"
      if (is.null(target_cells)) target_cells <- rownames(x$selected_result$estimates)
      sum_to_one <- isTRUE(x$selected_result$sum_to_one)
    }
  } else if (inherits(x, "MethDeconvResult")) {
    if (!is.null(x$constituent_configs)) {
      configs <- x$constituent_configs
      if (identical(weights, "sample_diagnostic") ||
          (is.null(weights) && identical(x$weighting, "sample_diagnostic"))) {
        weight_mode <- "sample_diagnostic"
      } else {
        fixed_weights <- x$ensemble_weights
        weight_mode <- "fixed"
      }
    } else {
      configs <- paste(x$reference_id, x$method, sep = "::")
      fixed_weights <- stats::setNames(1, configs)
      weight_mode <- "fixed"
    }
    if (is.null(target_cells)) target_cells <- rownames(x$estimates)
    sum_to_one <- isTRUE(x$sum_to_one)
  } else if (is.character(x) && length(x)) {
    configs <- x
    if (is.null(weights) || identical(weights, "equal")) {
      fixed_weights <- stats::setNames(rep(1 / length(configs), length(configs)), configs)
      weight_mode <- "fixed"
    } else if (identical(weights, "sample_diagnostic")) {
      weight_mode <- "sample_diagnostic"
    } else if (is.numeric(weights) && length(weights) == length(configs) &&
               all(is.finite(weights)) && all(weights >= 0) && sum(weights) > 0) {
      fixed_weights <- stats::setNames(as.numeric(weights) / sum(weights), configs)
      weight_mode <- "fixed"
    } else {
      stop("weights must be 'equal', 'sample_diagnostic', or a non-negative numeric vector.",
           call. = FALSE)
    }
  } else {
    stop("x must be a MethConfigSelection, MethDeconvResult, or character vector of 'ref::method'.",
         call. = FALSE)
  }

  parts <- strsplit(configs, "::", fixed = TRUE)
  if (any(vapply(parts, length, integer(1L)) != 2L)) {
    stop("Each configuration identifier must follow 'reference_id::method'.", call. = FALSE)
  }
  ref_ids <- vapply(parts, `[[`, character(1L), 1L)
  methods <- vapply(parts, `[[`, character(1L), 2L)
  missing_refs <- setdiff(unique(ref_ids), c(names(ref_idx$by_id), names(ref_idx$by_key)))
  if (length(missing_refs)) {
    stop("Missing MethReference objects for: ", paste(missing_refs, collapse = ", "),
         call. = FALSE)
  }
  used_refs <- list()
  for (rid in unique(ref_ids)) {
    used_refs[[rid]] <- ref_idx$by_id[[rid]] %||% ref_idx$by_key[[rid]]
  }
  if (is.null(target_cells)) {
    target_cells <- colnames(used_refs[[ref_ids[[1L]]]]$matrix)
  }
  if (!is.null(user_target_cells)) {
    target_cells <- user_target_cells
  }

  structure(list(
    constituent_configs = configs,
    reference_ids = stats::setNames(ref_ids, configs),
    methods = stats::setNames(methods, configs),
    references = used_refs,
    weight_mode = weight_mode,
    weights = fixed_weights,
    target_cells = target_cells,
    user_target_cells = user_target_cells,
    sum_to_one = isTRUE(sum_to_one) && is.null(user_target_cells),
    oor_calibration = oor_calibration,
    oor_alpha = oor_alpha,
    cii_gate = cii_gate,
    min_probes = as.integer(min_probes),
    min_retention = as.numeric(min_retention),
    cbs_nu = cbs_nu,
    extra_args = extra_args,
    conformal_calibrator = conformal_calibrator,
    created_at = Sys.time(),
    version = "1.1.0"
  ), class = "MethFrozenPolicy")
}

#' @export
print.MethFrozenPolicy <- function(x, ...) {
  cat("<MethFrozenPolicy>\n")
  cat(" configs:     ", paste(x$constituent_configs, collapse = ", "), "\n", sep = "")
  cat(" weight mode: ", x$weight_mode, "\n", sep = "")
  cat(" targets:     ", paste(x$target_cells, collapse = ", "), "\n", sep = "")
  cat(" thresholds:  min_probes=", x$min_probes, ", min_retention=", x$min_retention,
      ", cii_gate=", x$cii_gate, ", oor_alpha=", x$oor_alpha, "\n", sep = "")
  invisible(x)
}

#' Apply a frozen deconvolution policy with strict end-to-end sample invariance
#'
#' Evaluates a `MethFrozenPolicy` across samples using exact `sample_subspace`
#' execution. Every sample's point estimate, sample-local diagnostic weight (under
#' `weight_mode = "sample_diagnostic"`), and OOR/CII flag depends solely on that
#' sample's observed measurements and frozen policy parameters, never on cohort
#' composition, sample ordering, or failures in unrelated arrays.
#'
#' @param input `MethArrayInput` or beta matrix.
#' @param policy A `MethFrozenPolicy` created by [freeze_deconv_policy()].
#' @param abstain_on_oor Logical; if `TRUE`, set estimates for individual samples
#'   failing empirical OOR (`oor_p < policy$oor_alpha`) to `NA_real_` without
#'   affecting any other samples.
#' @param ... Additional arguments passed to [deconvolve()].
#' @return A `MethDeconvResult` carrying `frozen_policy = TRUE`, `sample_qc`,
#'   `constituent_diagnostics`, and `sample_weights` (when applicable).
#' @examples
#' A <- matrix(runif(180), nrow = 60, ncol = 3,
#'             dimnames = list(paste0("cg", seq_len(60)), c("Bcell", "CD4T", "Mono")))
#' ref <- create_reference(A, id = "toy", tissue = "adult blood")
#' pol <- freeze_deconv_policy("toy::pgnnls", references = list(toy = ref))
#' beta <- A %*% matrix(c(0.3, 0.4, 0.3), ncol = 1,
#'                      dimnames = list(c("Bcell", "CD4T", "Mono"), "S1"))
#' deconvolve_frozen(beta, pol)$estimates
#' @export
deconvolve_frozen <- function(input, policy, abstain_on_oor = FALSE, ...) {
  if (!inherits(policy, "MethFrozenPolicy")) {
    stop("policy must be a MethFrozenPolicy created by freeze_deconv_policy().", call. = FALSE)
  }
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  sample_ids <- colnames(input$beta)
  n <- length(sample_ids)
  configs <- policy$constituent_configs
  m_cnt <- length(configs)
  dots <- utils::modifyList(policy$extra_args, list(...))

  fits <- list()
  mapped_list <- list()
  ret_mat <- matrix(NA_real_, m_cnt, n, dimnames = list(configs, sample_ids))
  fir_mat <- matrix(NA_real_, m_cnt, n, dimnames = list(configs, sample_ids))
  res_mat <- matrix(NA_real_, m_cnt, n, dimnames = list(configs, sample_ids))
  cii_mat <- matrix(NA_real_, m_cnt, n, dimnames = list(configs, sample_ids))
  oor_mat <- matrix(NA_real_, m_cnt, n, dimnames = list(configs, sample_ids))
  oor_p_mat <- matrix(NA_real_, m_cnt, n, dimnames = list(configs, sample_ids))
  conv_mat <- matrix(FALSE, m_cnt, n, dimnames = list(configs, sample_ids))

  start_t <- proc.time()[[3L]]
  for (i in seq_len(m_cnt)) {
    cid <- configs[[i]]
    rid <- policy$reference_ids[[cid]]
    meth <- policy$methods[[cid]]
    ref <- policy$references[[rid]]
    call_args <- c(
      list(
        input = input, reference = ref, method = meth,
        min_probes = policy$min_probes, min_retention = policy$min_retention,
        na_action = "sample_subspace"
      ),
      dots
    )
    if (identical(meth, "epidish_cbs") && !is.null(policy$cbs_nu) && is.null(call_args$nu.v)) {
      call_args$nu.v <- policy$cbs_nu
    }
    fit <- do.call(deconvolve, call_args)
    fits[[cid]] <- fit
    mapped_list[[cid]] <- .map_estimates_to_target(fit$estimates[, sample_ids, drop = FALSE], policy$target_cells)

    ret_mat[i, ] <- as.numeric(fit$sample_probe_retention[sample_ids])
    res_mat[i, ] <- as.numeric(fit$residual_rmse[sample_ids])
    ss <- fit$missingness_diagnostics$sample_summary
    if (is.data.frame(ss) && nrow(ss)) {
      idx_s <- match(sample_ids, ss$sample_id)
      fir_mat[i, ] <- as.numeric(ss$fir[idx_s])
      cii_mat[i, ] <- as.numeric(ss$max_cii[idx_s])
    }
    conv_mat[i, ] <- vapply(sample_ids, function(sid) isTRUE(fit$convergence[[sid]]$converged), logical(1L))

    cal_vec <- policy$oor_calibration[[rid]]
    oor_df <- tryCatch(diagnose_oor(input, fit, ref, calibration = cal_vec), error = function(e) NULL)
    if (!is.null(oor_df)) {
      idx_o <- match(sample_ids, oor_df$sample_id)
      oor_mat[i, ] <- oor_df$oor_score[idx_o]
      oor_p_mat[i, ] <- oor_df$empirical_upper_p[idx_o]
    }
  }

  est <- matrix(NA_real_, nrow = length(policy$target_cells), ncol = n,
                dimnames = list(policy$target_cells, sample_ids))
  sample_weights <- matrix(NA_real_, nrow = m_cnt, ncol = n, dimnames = list(configs, sample_ids))

  for (j in seq_len(n)) {
    fin_m <- vapply(configs, function(cid) all(is.finite(mapped_list[[cid]][, j])), logical(1L))
    if (identical(policy$weight_mode, "fixed")) {
      if (!all(fin_m)) next
      wj <- as.numeric(policy$weights[configs])
      wj <- wj / sum(wj)
      sample_weights[, j] <- wj
      col_val <- rep(0, length(policy$target_cells))
      for (i in seq_len(m_cnt)) col_val <- col_val + wj[[i]] * mapped_list[[configs[[i]]]][, j]
      est[, j] <- if (isTRUE(policy$sum_to_one)) project_simplex(col_val) else col_val
    } else {
      ok_m <- fin_m & is.finite(res_mat[, j])
      if (!any(ok_m)) next
      idx_ok <- which(ok_m)
      ret_v <- pmax(ifelse(is.finite(ret_mat[idx_ok, j]), ret_mat[idx_ok, j], 1), 1e-4)
      fir_v <- pmax(ifelse(is.finite(fir_mat[idx_ok, j]), fir_mat[idx_ok, j], 1), 1e-4)
      res_v <- pmax(res_mat[idx_ok, j], 1e-4)
      cii_v <- pmax(ifelse(is.finite(cii_mat[idx_ok, j]), cii_mat[idx_ok, j], 1), 1)
      raw_w <- (ret_v * fir_v) / (res_v * sqrt(cii_v))
      if (!all(is.finite(raw_w)) || sum(raw_w) <= 0) raw_w <- rep(1, length(idx_ok))
      wj <- raw_w / sum(raw_w)
      sample_weights[, j] <- 0
      sample_weights[idx_ok, j] <- wj
      col_val <- rep(0, length(policy$target_cells))
      for (k_i in seq_along(idx_ok)) {
        i <- idx_ok[[k_i]]
        col_val <- col_val + wj[[k_i]] * mapped_list[[configs[[i]]]][, j]
      }
      est[, j] <- if (isTRUE(policy$sum_to_one)) project_simplex(col_val) else col_val
    }
  }

  sample_max_cii <- apply(cii_mat, 2L, function(v) if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE))
  sample_min_fir <- apply(fir_mat, 2L, function(v) if (all(is.na(v))) NA_real_ else min(v, na.rm = TRUE))
  sample_max_oor <- apply(oor_mat, 2L, function(v) if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE))
  sample_min_oor_p <- apply(oor_p_mat, 2L, function(v) if (all(is.na(v))) NA_real_ else min(v, na.rm = TRUE))
  cii_flagged <- is.finite(sample_max_cii) & sample_max_cii > policy$cii_gate
  oor_flagged <- is.finite(sample_min_oor_p) & sample_min_oor_p < policy$oor_alpha
  all_fin <- apply(est, 2L, function(v) all(is.finite(v)))
  sample_conv <- apply(conv_mat, 2L, all) & all_fin

  if (isTRUE(abstain_on_oor) && any(oor_flagged)) {
    est[, oor_flagged] <- NA_real_
  }

  status <- ifelse(!all_fin & !oor_flagged, "INSUFFICIENT_OR_FAILED",
                   ifelse(oor_flagged & isTRUE(abstain_on_oor), "OOR_ABSTAINED",
                          ifelse(oor_flagged, "OOR_FLAGGED",
                                 ifelse(cii_flagged, "CII_FLAGGED", "VALID"))))
  sample_qc <- data.frame(
    sample_id = sample_ids,
    converged = as.logical(sample_conv),
    min_fir = as.numeric(sample_min_fir),
    max_cii = as.numeric(sample_max_cii),
    max_oor_score = as.numeric(sample_max_oor),
    min_oor_p = as.numeric(sample_min_oor_p),
    cii_flagged = as.logical(cii_flagged),
    oor_flagged = as.logical(oor_flagged),
    status = as.character(status),
    stringsAsFactors = FALSE
  )

  intervals <- NULL
  if (!is.null(policy$conformal_calibrator)) {
    cm <- matrix(sample_max_cii, nrow = n, ncol = nrow(est),
                 dimnames = list(sample_ids, rownames(est)))
    intervals <- predict_dual_conformal_intervals(policy$conformal_calibrator, t(est),
      cii_new = cm, s_oor_new = sample_max_oor,
      p_oor_new = if (all(is.na(sample_min_oor_p))) NULL else sample_min_oor_p,
      oor_alpha = policy$oor_alpha, cii_max = policy$cii_gate)
    intervals <- lapply(intervals, function(x) if (is.matrix(x)) t(x) else x)
  }
  runtime <- proc.time()[[3L]] - start_t
  if (m_cnt == 1L) {
    out <- fits[[1L]]
    out$estimates <- est
    out$raw_estimates <- est
    out$frozen_policy <- TRUE
    out$policy_mode <- "single_frozen"
    out$sample_qc <- sample_qc
    out$intervals <- intervals
    if (isTRUE(abstain_on_oor)) out$abstained_samples <- sample_ids[oor_flagged]
    return(out)
  }

  structure(list(
    estimates = est,
    raw_estimates = est,
    method = paste0("frozen_ensemble_", policy$weight_mode),
    canonical_method = paste0("frozen_ensemble_", policy$weight_mode),
    reference_id = NA_character_,
    platform = input$platform,
    common_probes = character(),
    probe_retention = mean(ret_mat, na.rm = TRUE),
    sample_probe_retention = apply(ret_mat, 2L, mean, na.rm = TRUE),
    na_action = "sample_subspace",
    residual_rmse = stats::setNames(rep(NA_real_, n), sample_ids),
    convergence = NULL,
    diagnostics = NULL,
    diagnostic_status = "ensemble_requires_constituent_reconstruction",
    constituent_configs = configs,
    constituent_diagnostics = lapply(configs, function(cid) {
      f <- fits[[cid]]
      list(config_id = cid, residual_rmse = f$residual_rmse, diagnostics = f$diagnostics,
           convergence = f$convergence, reference_id = f$reference_id)
    }),
    ensemble_weights = stats::setNames(rowMeans(sample_weights, na.rm = TRUE), configs),
    sample_weights = sample_weights,
    weighting = policy$weight_mode,
    sum_to_one = policy$sum_to_one,
    expected_mass = colSums(est),
    target_cells = policy$target_cells,
    frozen_policy = TRUE,
    policy_mode = paste0("frozen_ensemble_", policy$weight_mode),
    intervals = intervals,
    sample_qc = sample_qc,
    abstained_samples = if (isTRUE(abstain_on_oor)) sample_ids[oor_flagged] else character(),
    runtime_seconds = runtime
  ), class = "MethDeconvResult")
}

#' Zero-bootstrap participant-clustered split-conformal intervals for point estimates
#'
#' Constructs distribution-free finite-sample prediction intervals directly from
#' point deconvolution estimates on labelled calibration participants, without
#' requiring probe-bootstrap resampling. Optionally scales nonconformity scores
#' by cell-specific identifiability factors such as `sqrt(CII)`.
#'
#' @param pred_cal Cell-by-sample matrix of point deconvolution estimates on calibration samples.
#' @param truth_cal Cell-by-sample matrix of experimental truth aligned to `pred_cal`.
#' @param pred_test Optional cell-by-sample matrix of held-out point estimates.
#' @param conf Target nominal coverage in `(0, 1)` (default `0.95`).
#' @param cluster_id Optional participant cluster vector aligned to `truth_cal` columns.
#' @param scale_cal Optional positive scaling matrix (or vector) matching `pred_cal`
#'   (e.g. `sqrt(cii_matrix)`). If `NULL`, uses unscaled absolute residuals.
#' @param scale_test Optional positive scaling matrix aligned to `pred_test`.
#' @param clip_unit Logical; clip finite intervals to `[0, 1]` (default `TRUE`).
#' @param calibrator Optional pre-frozen calibrator; target truth is unused in this mode.
#' @param scale_mode Optional dual CII/OOR or CII-only fit mode.
#' @param cii_cal,cii_test Cell-by-sample CII matrices.
#' @param s_oor_cal,s_oor_test Per-sample OOR scores.
#' @param p_oor_test Calibrated target OOR probabilities.
#' @param null_oor_median Pre-frozen null median for dual scaling.
#' @param min_scale Minimum positive scaling divisor floor (default `1e-4`).
#' @return A `MethPointConformalCalibration` list with `cell_quantiles`,
#'   `global_quantile`, `n_calibration_units`, `calibration_mode`, and optional
#'   `calibrated_test` interval matrices (`lower`, `upper`, `center`).
#' @examples
#' set.seed(1)
#' cells <- c("Bcell", "CD4T")
#' pred_cal <- matrix(runif(40, 0.2, 0.8), 2, 20,
#'                    dimnames = list(cells, paste0("C", seq_len(20))))
#' truth_cal <- pred_cal + matrix(rnorm(40, 0, 0.02), 2, 20, dimnames = dimnames(pred_cal))
#' pred_test <- matrix(c(0.3, 0.7), 2, 1, dimnames = list(cells, "T1"))
#' cal <- calibrate_point_intervals_conformal(pred_cal, truth_cal, pred_test = pred_test)
#' cal$calibrated_test$lower
#' @export
calibrate_point_intervals_conformal <- function(
    pred_cal,
    truth_cal,
    pred_test = NULL,
    conf = 0.95,
    cluster_id = NULL,
    scale_cal = NULL,
    scale_test = NULL,
    clip_unit = TRUE,
    min_scale = 1e-4, calibrator = NULL, scale_mode = NULL,
    cii_cal = NULL, cii_test = NULL, s_oor_cal = NULL, s_oor_test = NULL,
    p_oor_test = NULL, null_oor_median = NULL) {
  if (!is.null(calibrator) || !is.null(scale_mode)) {
    if (is.null(calibrator)) {
      pc <- t(as.matrix(pred_cal)); yt <- t(as.matrix(truth_cal))
      calibrator <- fit_dual_conformal_calibrator(pc, yt,
        unit_id = cluster_id %||% rownames(pc),
        cii_mat = if (is.null(cii_cal)) NULL else t(cii_cal),
        s_oor = s_oor_cal, null_oor_median = null_oor_median,
        alpha = 1 - conf, scale_mode = scale_mode)
    }
    z <- if (is.null(pred_test)) NULL else predict_dual_conformal_intervals(
      calibrator, t(as.matrix(pred_test)),
      cii_new = if (is.null(cii_test)) NULL else t(cii_test),
      s_oor_new = s_oor_test, p_oor_new = p_oor_test)
    if (!is.null(z)) z <- lapply(z, function(x) if (is.matrix(x)) t(x) else x)
    return(structure(list(conf = 1 - calibrator$alpha,
      calibration_mode = calibrator$scale_mode, cell_quantiles = calibrator$q_hat,
      n_calibration_units = calibrator$n_units, calibrator = calibrator,
      calibrated_test = z), class = "MethPointConformalCalibration"))
  }
  pred_cal <- as.matrix(pred_cal)
  truth_cal <- as.matrix(truth_cal)
  if (length(conf) != 1L || !is.finite(conf) || conf <= 0 || conf >= 1) {
    stop("conf must lie in (0, 1).", call. = FALSE)
  }
  cells <- intersect(rownames(pred_cal), rownames(truth_cal))
  samples <- intersect(colnames(pred_cal), colnames(truth_cal))
  if (!length(cells) || length(samples) < 3L) {
    stop("At least 3 common calibration samples and 1 common cell type are required.", call. = FALSE)
  }
  m_cal <- pred_cal[cells, samples, drop = FALSE]
  y_cal <- truth_cal[cells, samples, drop = FALSE]
  if (any(!is.finite(m_cal) | !is.finite(y_cal))) {
    stop("Calibration estimates and truth must be finite.", call. = FALSE)
  }
  if (!is.null(scale_cal)) {
    scale_cal <- as.matrix(scale_cal)
    s_cal <- pmax(scale_cal[cells, samples, drop = FALSE], min_scale)
    if (any(!is.finite(s_cal))) stop("scale_cal must be finite.", call. = FALSE)
    cal_mode <- "scaled_residual"
  } else {
    s_cal <- matrix(1, nrow = length(cells), ncol = length(samples),
                    dimnames = list(cells, samples))
    cal_mode <- "absolute_residual"
  }
  nonconf <- abs(y_cal - m_cal) / s_cal

  if (is.null(cluster_id)) {
    ids <- samples
  } else {
    if (length(cluster_id) != ncol(truth_cal) || anyNA(cluster_id)) {
      stop("cluster_id must match truth_cal columns and contain no missing IDs.", call. = FALSE)
    }
    if (is.null(names(cluster_id))) names(cluster_id) <- colnames(truth_cal)
    ids <- as.character(cluster_id[samples])
    if (anyNA(ids) || any(!nzchar(ids))) stop("Invalid calibration cluster IDs.", call. = FALSE)
  }
  units <- split(seq_along(samples), ids)
  scores <- vapply(units, function(idx) apply(nonconf[, idx, drop = FALSE], 1L, max), numeric(length(cells)))
  scores <- matrix(scores, nrow = length(cells), dimnames = list(cells, names(units)))
  finite_q <- function(z) {
    rank <- ceiling((length(z) + 1) * conf)
    if (rank > length(z)) Inf else sort(z)[[rank]]
  }
  cell_quantiles <- apply(scores, 1L, finite_q)
  global_quantile <- finite_q(apply(scores, 2L, max))

  calibrated_test <- NULL
  if (!is.null(pred_test)) {
    pred_test <- as.matrix(pred_test)
    tc <- rownames(pred_test)
    ts <- colnames(pred_test)
    q <- cell_quantiles[match(tc, names(cell_quantiles))]
    q[is.na(q)] <- global_quantile
    if (!is.null(scale_test)) {
      scale_test <- as.matrix(scale_test)
      s_test <- pmax(scale_test[tc, ts, drop = FALSE], min_scale)
    } else {
      s_test <- matrix(1, nrow = nrow(pred_test), ncol = ncol(pred_test),
                       dimnames = dimnames(pred_test))
    }
    hw <- sweep(s_test, 1L, q, `*`)
    lo <- pred_test - hw
    hi <- pred_test + hw
    inf_rows <- !is.finite(q)
    if (any(inf_rows)) {
      lo[inf_rows, ] <- 0
      hi[inf_rows, ] <- 1
    }
    if (isTRUE(clip_unit)) {
      lo <- pmax(lo, 0)
      hi <- pmin(hi, 1)
    }
    calibrated_test <- list(
      center = pred_test, lower = lo, upper = hi,
      conf = conf, cell_quantiles = q,
      calibration_mode = cal_mode
    )
  }

  structure(list(
    conf = conf,
    calibration_mode = cal_mode,
    global_quantile = global_quantile,
    cell_quantiles = cell_quantiles,
    n_calibration_samples = length(samples),
    n_calibration_units = length(units),
    calibration_sample_ids = samples,
    calibrated_test = calibrated_test
  ), class = "MethPointConformalCalibration")
}

#' Convert between cellular tumour purity and DNA-mass methylation fraction
#'
#' Applies the exact zero-parameter biophysical DNA-mass stoichiometry equation
#' relating diploid stromal/immune cell proportions (`normal_ploidy = 2`) and
#' aneuploid tumour ploidy (`tumor_ploidy`).
#'
#' @param purity Numeric vector of cellular or DNAm tumour purity in `[0, 1]`.
#' @param tumor_ploidy Numeric vector of tumour chromosomal ploidy (`> 0`).
#' @param normal_ploidy Diploid reference ploidy (default `2`).
#' @param direction `"cell_to_dna"` converts genomic cell purity (e.g. `ABSOLUTE`)
#'   to expected DNA-mass methylation fraction; `"dna_to_cell"` inverts DNAm
#'   tumour fraction back to cell-count purity.
#' @return Numeric vector of converted fractions with input names preserved.
#' @examples
#' adjust_purity_for_ploidy(c(s1 = 0.5, s2 = 0.8), tumor_ploidy = c(3.6, 2.0))
#' @export
adjust_purity_for_ploidy <- function(
    purity,
    tumor_ploidy,
    normal_ploidy = 2,
    direction = c("cell_to_dna", "dna_to_cell")) {
  direction <- match.arg(direction)
  if (!is.numeric(purity) || !is.numeric(tumor_ploidy)) {
    stop("purity and tumor_ploidy must be numeric.", call. = FALSE)
  }
  if (length(normal_ploidy) != 1L || !is.finite(normal_ploidy) || normal_ploidy <= 0) {
    stop("normal_ploidy must be a single positive finite number.", call. = FALSE)
  }
  if (length(tumor_ploidy) == 1L && length(purity) > 1L) {
    tumor_ploidy <- rep(tumor_ploidy, length(purity))
  }
  if (length(purity) != length(tumor_ploidy)) {
    stop("purity and tumor_ploidy must have matching lengths.", call. = FALSE)
  }
  out <- rep(NA_real_, length(purity))
  names(out) <- names(purity)
  ok <- is.finite(purity) & is.finite(tumor_ploidy) &
    purity >= 0 & purity <= 1 & tumor_ploidy > 0
  if (!any(ok)) return(out)
  p <- purity[ok]
  psi_t <- tumor_ploidy[ok]
  psi_n <- normal_ploidy
  if (identical(direction, "cell_to_dna")) {
    out[ok] <- (p * psi_t) / (p * psi_t + (1 - p) * psi_n)
  } else {
    out[ok] <- (p * psi_n) / (p * psi_n + (1 - p) * psi_t)
  }
  out
}
