#' Solve PCA-subspace constrained deconvolution (`pca_pgnnls`) on a mask block
#' @keywords internal
#' @noRd
.solve_pca_pgnnls_block <- function(A_sub, B_sub, variance_explained = 0.99,
                                    max_components = NULL, sum_to_one = TRUE,
                                    tol = 1e-8, max_iter = 5000L, engine = "auto") {
  if (!is.finite(variance_explained) || variance_explained <= 0 || variance_explained > 1) {
    stop("variance_explained must lie in (0, 1].", call. = FALSE)
  }
  k <- ncol(A_sub)
  p <- nrow(A_sub)
  mu_a <- rowMeans(A_sub)
  A_centered <- sweep(A_sub, 1L, mu_a, `-`)
  B_centered <- sweep(B_sub, 1L, mu_a, `-`)

  sv <- svd(A_centered)
  energy <- sv$d^2
  total_energy <- sum(energy)
  if (total_energy <= .Machine$double.eps) {
    stop("Reference columns have zero variance across aligned probes.", call. = FALSE)
  }
  cum_var <- cumsum(energy) / total_energy
  r_var <- which(cum_var >= variance_explained)[[1L]]
  r_max <- min(p, max(1L, k - 1L), sum(sv$d > 1e-10))
  if (!is.null(max_components)) {
    if (length(max_components) != 1L || !is.finite(max_components) ||
        max_components < 1 || max_components != as.integer(max_components))
      stop("max_components must be a positive integer.", call. = FALSE)
    r_max <- min(r_max, as.integer(max_components))
  }
  r_use <- max(1L, min(r_var, r_max))
  U_r <- sv$u[, seq_len(r_use), drop = FALSE]

  if (isTRUE(sum_to_one)) {
    Z_proj <- crossprod(U_r, A_centered)
    Y_proj <- crossprod(U_r, B_centered)
  } else {
    Q_basis <- qr.Q(qr(cbind(mu_a, U_r)))
    Z_proj <- crossprod(Q_basis, A_sub)
    Y_proj <- crossprod(Q_basis, B_sub)
  }

  if (engine != "R" && exists("cpp_pgnnls_batch", mode = "function")) {
    fit <- cpp_pgnnls_batch(Z_proj, Y_proj, sum_to_one = sum_to_one,
                            tol = tol, max_iter = as.integer(max_iter))
    est <- fit$estimates
    conv <- as.logical(fit$converged)
    iters <- as.integer(fit$iterations)
    pg <- as.numeric(fit$projected_gradient)
  } else {
    m <- ncol(Y_proj)
    est <- matrix(NA_real_, nrow = k, ncol = m)
    conv <- logical(m)
    iters <- integer(m)
    pg <- numeric(m)
    for (j in seq_len(m)) {
      xj <- .solve_pgnnls(Z_proj, Y_proj[, j], sum_to_one = sum_to_one,
                          tol = tol, max_iter = max_iter)
      est[, j] <- as.numeric(xj)
      conv[[j]] <- isTRUE(attr(xj, "converged"))
      iters[[j]] <- attr(xj, "iterations") %||% NA_integer_
      pg[[j]] <- attr(xj, "projected_gradient") %||% NA_real_
    }
  }
  dimnames(est) <- list(colnames(A_sub), colnames(B_sub))
  sub_res <- Y_proj - Z_proj %*% est
  full_res <- B_sub - A_sub %*% est
  orth_energy <- pmax(0, colSums(full_res^2) - colSums(sub_res^2))

  list(
    estimates = est,
    engine = if (engine != "R" && exists("cpp_pgnnls_batch", mode = "function")) "cpp" else "R",
    subspace_rmse = sqrt(colMeans(sub_res^2)),
    orthogonal_rmse = sqrt(orth_energy / p),
    full_rmse = sqrt(colMeans(full_res^2)),
    rank_used = r_use,
    converged = conv,
    iterations = iters,
    projected_gradient = pg
  )
}

#' Execute and select the best `(Reference x Solver)` configuration under outcome-blind diagnostic gates
#'
#' Applies Stage-2 post-fit gates including convergence across finite samples,
#' simplex validity, Cell-Specific Identifiability Inflation (`max_cii <= cii_gate`),
#' and optional empirically calibrated out-of-reference testing
#' (`empirical_upper_p >= oor_alpha`). Failed arrays retain `NA` estimates and
#' explicit `selection_sample_eligible` flags without discarding usable samples.
#'
#' @param input `MethArrayInput` or beta matrix.
#' @param references `MethReference` or named list of `MethReference` objects.
#' @param config_table Optional output from [recommend_configuration()].
#' @param methods Optional character vector of candidate solver names used when
#'   `config_table` is `NULL`.
#' @param calibration_oor Optional named list of calibration OOR numeric vectors
#'   indexed by `reference_id` for empirical OOR P-value gating.
#' @param oor_alpha Empirical OOR rejection level (default `0.01`); applied when
#'   `calibration_oor[[reference_id]]` is provided.
#' @param max_oor_reject_fraction Maximum fraction of eligible cohort samples allowed
#'   to fail calibrated OOR before the reference configuration is rejected at cohort level.
#' @param cii_gate Maximum tolerated cohort-median `max_cii` (default `6.0`).
#' @param tie_band Relative benchmark-error near-tie band (default `0.05`).
#' @param min_probe_retention Minimum aligned probe retention (default `0.5`).
#' @param match_platform Match development rankings to the array platform.
#' @param benchmark_model Development-calibrated model when constructing candidates.
#' @param tissue Target tissue when constructing candidates.
#' @param high_resolution Whether fine subtypes are requested.
#' @param user_target_cells Explicit target subset passed to ensemble construction.
#' @param ensemble Whether to also construct a diagnostic-weighted ensemble.
#' @param ... Additional arguments passed to [deconvolve()].
#' @return A `MethConfigSelection` list containing `ranking`, `selected_config`,
#'   `selected_result`, `all_results`, and `abstained`.
#' @examples
#' A <- matrix(runif(180), nrow = 60, ncol = 3,
#'             dimnames = list(paste0("cg", seq_len(60)), c("A", "B", "C")))
#' ref <- create_reference(A, id = "toy", tissue = "synthetic")
#' beta <- A %*% matrix(c(0.2, 0.3, 0.5, 0.5, 0.2, 0.3), nrow = 3,
#'                      dimnames = list(c("A", "B", "C"), c("S1", "S2")))
#' sel <- select_best_configuration(beta, list(toy = ref),
#'                                  methods = c("pgnnls", "pca_pgnnls"))
#' sel$ranking[, c("config_id", "eligible", "selected")]
#' @export
select_best_configuration <- function(
    input,
    references,
    config_table = NULL,
    calibration_oor = list(),
    oor_alpha = 0.01,
    max_oor_reject_fraction = 0.25,
    cii_gate = 6.0,
    tie_band = 0.05,
    min_probe_retention = 0.5,
    match_platform = TRUE,
    benchmark_model = NULL,
    tissue = "unknown",
    high_resolution = FALSE,
    user_target_cells = NULL,
    ensemble = FALSE,
    methods = NULL,
    ...) {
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
  if (is.null(config_table)) {
    rec_args <- list(
      input = input, references = references, tissue = tissue,
      high_resolution = high_resolution, benchmark_model = benchmark_model,
      match_platform = match_platform, min_retention = min_probe_retention
    )
    if (!is.null(methods)) rec_args$methods <- methods
    config_table <- do.call(recommend_configuration, rec_args)
  }
  if (!nrow(config_table)) stop("config_table must contain candidates.", call. = FALSE)
  if (length(oor_alpha) != 1L || !is.finite(oor_alpha) || oor_alpha <= 0 || oor_alpha >= 1)
    stop("oor_alpha must lie in (0, 1).", call. = FALSE)
  if (length(tie_band) != 1L || !is.finite(tie_band) || tie_band < 0)
    stop("tie_band must be non-negative and finite.", call. = FALSE)
  if (!is.finite(max_oor_reject_fraction) || max_oor_reject_fraction < 0 || max_oor_reject_fraction > 1)
    stop("max_oor_reject_fraction must lie in [0, 1].", call. = FALSE)
  all_results <- list()
  candidate_rows <- vector("list", nrow(config_table))

  for (i in seq_len(nrow(config_table))) {
    row <- config_table[i, , drop = FALSE]
    cid <- row$config_id[[1L]]
    ref <- references[[row$reference_key[[1L]]]] %||% references[[row$reference_id[[1L]]]]
    if (!isTRUE(row$pre_gate_pass[[1L]])) {
      candidate_rows[[i]] <- data.frame(
        config_id = cid, reference_id = row$reference_id, method = row$method,
        success = FALSE, eligible = FALSE, benchmark_error = row$benchmark_error,
        probe_retention = row$probe_retention, median_fir = row$median_fir,
        median_max_cii = row$median_max_cii, condition_number = row$condition_number,
        residual_rmse = NA_real_, median_oor = NA_real_,
        oor_reject_fraction = NA_real_, runtime_seconds = NA_real_,
        reason = "failed_prefit_compatibility_or_conditioning_gate",
        stringsAsFactors = FALSE
      )
      next
    }

    fit <- tryCatch(
      deconvolve(input = input, reference = ref, method = row$method[[1L]],
                 min_retention = min_probe_retention, ...),
      error = function(e) structure(list(method = row$method[[1L]], error = conditionMessage(e)),
                                    class = "MethDeconvFailure")
    )
    all_results[[cid]] <- fit

    if (!inherits(fit, "MethDeconvResult")) {
      candidate_rows[[i]] <- data.frame(
        config_id = cid, reference_id = row$reference_id, method = row$method,
        success = FALSE, eligible = FALSE, benchmark_error = row$benchmark_error,
        probe_retention = row$probe_retention, median_fir = row$median_fir,
        median_max_cii = row$median_max_cii, condition_number = row$condition_number,
        residual_rmse = NA_real_, median_oor = NA_real_,
        oor_reject_fraction = NA_real_, runtime_seconds = NA_real_,
        reason = fit$error %||% "non_labelled_or_failed_result",
        stringsAsFactors = FALSE
      )
      next
    }

    usable <- colSums(is.finite(fit$estimates)) == nrow(fit$estimates)
    fit$selection_sample_eligible <- stats::setNames(usable, colnames(fit$estimates))
    all_results[[cid]] <- fit
    conv_records <- fit$convergence[usable]
    conv_ok <- length(conv_records) > 0L &&
      mean(vapply(conv_records, function(z) isTRUE(z$converged), logical(1L))) >= 0.95
    neg_frac <- fit$diagnostics$negative_fraction %||% 0
    sum_err <- fit$diagnostics$sum_to_one_error %||% 0
    valid_comp <- any(usable) && all(is.finite(fit$estimates[, usable, drop = FALSE])) &&
      !any(neg_frac > 0, na.rm = TRUE) &&
      (!isTRUE(fit$sum_to_one) || !any(sum_err > 1e-6, na.rm = TRUE))

    cal_vec <- calibration_oor[[row$reference_id[[1L]]]]
    oor_df <- tryCatch(diagnose_oor(input, fit, ref, calibration = cal_vec), error = function(e) NULL)
    med_oor <- if (!is.null(oor_df)) stats::median(oor_df$oor_score, na.rm = TRUE) else NA_real_
    oor_rej_frac <- if (!is.null(oor_df) && !is.null(cal_vec)) {
      mean(oor_df$empirical_upper_p[usable] < oor_alpha, na.rm = TRUE)
    } else 0
    oor_pass <- is.null(cal_vec) || (!is.null(oor_df) &&
      all(is.finite(oor_df$empirical_upper_p[usable])) && is.finite(oor_rej_frac) &&
      oor_rej_frac <= max_oor_reject_fraction)
    cii_val <- row$median_max_cii[[1L]]
    cii_pass <- is.na(cii_val) || cii_val <= cii_gate
    ret_val <- fit$probe_retention %||% row$probe_retention[[1L]]
    ret_pass <- is.finite(ret_val) && ret_val >= min_probe_retention

    elig <- conv_ok && valid_comp && oor_pass && cii_pass && ret_pass
    reason <- if (elig) "" else if (!conv_ok) "non_convergence" else if (!valid_comp) {
      "invalid_composition"
    } else if (!ret_pass) "insufficient_probe_retention" else if (!cii_pass) {
      "excessive_subspace_cii_inflation"
    } else "calibrated_oor_tissue_mismatch_abstention"

    candidate_rows[[i]] <- data.frame(
      config_id = cid, reference_id = row$reference_id, method = row$method,
      success = TRUE, eligible = elig, benchmark_error = row$benchmark_error,
      probe_retention = ret_val, median_fir = row$median_fir,
      median_max_cii = cii_val, condition_number = fit$diagnostics$reference_condition_number,
      residual_rmse = mean(fit$residual_rmse, na.rm = TRUE),
      median_oor = med_oor, oor_reject_fraction = oor_rej_frac,
      runtime_seconds = fit$runtime_seconds %||% NA_real_,
      reason = reason, stringsAsFactors = FALSE
    )
  }

  ranking <- do.call(rbind, candidate_rows)
  ranking$near_tie <- FALSE
  dev_ok <- ranking$eligible & is.finite(ranking$benchmark_error)
  if (any(dev_ok)) {
    best_err <- min(ranking$benchmark_error[dev_ok])
    ranking$near_tie[dev_ok] <- ranking$benchmark_error[dev_ok] <= (best_err * (1 + tie_band))
  } else {
    ranking$near_tie[ranking$eligible] <- TRUE
  }

  eff_info <- ifelse(is.finite(ranking$probe_retention), ranking$probe_retention, 0) *
    ifelse(is.finite(ranking$median_fir), ranking$median_fir, 1)
  grp_rank <- ifelse(!ranking$eligible, 2L, ifelse(ranking$near_tie, 0L, 1L))
  ord <- order(
    grp_rank,
    -eff_info,
    ifelse(is.finite(ranking$condition_number), ranking$condition_number, Inf),
    ifelse(is.finite(ranking$residual_rmse), ranking$residual_rmse, Inf),
    ifelse(is.finite(ranking$runtime_seconds), ranking$runtime_seconds, Inf)
  )
  ranking <- ranking[ord, , drop = FALSE]
  ranking$selected <- FALSE
  abstained <- !any(ranking$eligible)
  selected_cid <- NA_character_
  selected_res <- NULL
  if (!abstained) {
    ranking$selected[[1L]] <- TRUE
    selected_cid <- ranking$config_id[[1L]]
    selected_res <- all_results[[selected_cid]]
  }
  rownames(ranking) <- NULL

  selection <- structure(list(
    user_target_cells = user_target_cells,
    ranking = ranking,
    selected_config = selected_cid,
    selected_result = selected_res,
    all_results = all_results,
    abstained = abstained,
    abstention_reason = if (abstained) {
      "All candidate (reference, solver) configurations failed compatibility, CII, convergence or calibrated OOR gates."
    } else ""
  ), class = "MethConfigSelection")
  if (isTRUE(ensemble) && !abstained)
    selection$ensemble_result <- ensemble_admissible_configurations(
      selection, user_target_cells = user_target_cells)
  selection
}

#' Split-conformal calibration of probe-bootstrap intervals on labelled calibration data
#'
#' Estimates finite-sample conformal half-width scaling factors (`global_factor`
#' and `cell_factors`) from a calibration cohort of `MethDeconvBootstrap` bounds
#' paired with experimental FACS/mixture ground truth, using maximum nonconformity at
#' participant-cluster level. For zero-bootstrap point-estimate conformal
#' intervals, see [calibrate_point_intervals_conformal()].
#'
#' @param boot_cal A `MethDeconvBootstrap` object computed on calibration samples.
#' @param truth_cal Cell-by-sample matrix of experimental truth aligned to `boot_cal`.
#' @param conf Target nominal coverage in `(0, 1)` (default `0.95`).
#' @param cluster_id Optional character/factor vector of participant IDs per sample.
#' @param boot_test Optional held-out `MethDeconvBootstrap` object to widen using
#'   the calibrated factors (never inspected during factor estimation).
#' @details Cell factors target marginal coverage per cell for exchangeable new
#'   samples, or new participant clusters when `cluster_id` is supplied. The global
#'   factor uses the maximum across cells per unit. A rank exceeding the number
#'   of calibration units returns `Inf` (`[0, 1]` abstention on compositional outputs)
#'   rather than an unsupported finite guarantee.
#' @return A `MethConformalCalibration` list with `global_factor`, `cell_factors`,
#'   calibration diagnostics, and optional widened `calibrated_test` interval object.
#' @examples
#' mid <- matrix(0.5, nrow = 2, ncol = 20,
#'               dimnames = list(c("A", "B"), paste0("S", seq_len(20))))
#' boot_obj <- structure(
#'   list(lower = mid - 0.02, upper = mid + 0.02, point = list(sum_to_one = TRUE)),
#'   class = "MethDeconvBootstrap"
#' )
#' truth <- mid + matrix(rep(c(-0.01, 0.01), 20), nrow = 2, dimnames = dimnames(mid))
#' calibrate_intervals_conformal(boot_obj, truth)$cell_factors
#' @export
calibrate_intervals_conformal <- function(boot_cal, truth_cal, conf = 0.95,
                                          cluster_id = NULL, boot_test = NULL) {
  if (!inherits(boot_cal, "MethDeconvBootstrap"))
    stop("boot_cal must be a MethDeconvBootstrap object.", call. = FALSE)
  if (length(conf) != 1L || !is.finite(conf) || conf <= 0 || conf >= 1)
    stop("conf must lie in (0, 1).", call. = FALSE)
  truth_cal <- as.matrix(truth_cal)
  cells <- intersect(rownames(boot_cal$lower), rownames(truth_cal))
  samples <- intersect(colnames(boot_cal$lower), colnames(truth_cal))
  if (!length(cells) || length(samples) < 3L)
    stop("At least 3 common calibration samples and 1 common cell type are required.", call. = FALSE)
  lo <- boot_cal$lower[cells, samples, drop = FALSE]
  hi <- boot_cal$upper[cells, samples, drop = FALSE]
  y <- truth_cal[cells, samples, drop = FALSE]
  if (any(!is.finite(lo) | !is.finite(hi) | !is.finite(y) | hi < lo))
    stop("Calibration bounds and truth must be finite and ordered.", call. = FALSE)
  nonconf <- abs(y - (lo + hi) / 2) / pmax((hi - lo) / 2, 1e-4)
  if (is.null(cluster_id)) {
    ids <- samples
  } else {
    if (length(cluster_id) != ncol(truth_cal) || anyNA(cluster_id))
      stop("cluster_id must match truth_cal columns and contain no missing IDs.", call. = FALSE)
    if (is.null(names(cluster_id))) names(cluster_id) <- colnames(truth_cal)
    ids <- as.character(cluster_id[samples])
    if (anyNA(ids) || any(!nzchar(ids))) stop("Invalid calibration cluster IDs.", call. = FALSE)
  }
  units <- split(seq_along(samples), ids)
  scores <- vapply(units, function(idx) apply(nonconf[, idx, drop = FALSE], 1L, max), numeric(length(cells)))
  scores <- matrix(scores, nrow = length(cells), dimnames = list(cells, names(units)))
  finite_q <- function(z) {
    rank <- ceiling((length(z) + 1) * conf)
    if (rank > length(z)) Inf else max(1, sort(z)[[rank]])
  }
  cell_factors <- apply(scores, 1L, finite_q)
  global_factor <- finite_q(apply(scores, 2L, max))
  calibrated_test <- NULL
  if (!is.null(boot_test)) {
    if (!inherits(boot_test, "MethDeconvBootstrap"))
      stop("boot_test must be a MethDeconvBootstrap object.", call. = FALSE)
    tc <- rownames(boot_test$lower)
    f <- cell_factors[match(tc, names(cell_factors))]
    f[is.na(f)] <- global_factor
    mt <- (boot_test$lower + boot_test$upper) / 2
    ht <- pmax((boot_test$upper - boot_test$lower) / 2, 1e-4)
    scaled <- sweep(ht, 1L, f, `*`)
    calibrated_test <- boot_test
    calibrated_test$lower <- mt - scaled
    calibrated_test$upper <- mt + scaled
    if (isTRUE(boot_test$point$sum_to_one)) {
      calibrated_test$lower <- pmax(calibrated_test$lower, 0)
      calibrated_test$upper <- pmin(calibrated_test$upper, 1)
    }
    calibrated_test$calibration_factor <- f
    calibrated_test$calibration_method <- "split_conformal"
  }
  structure(list(conf = conf, global_factor = global_factor,
    cell_factors = cell_factors, n_calibration_samples = length(samples),
    n_calibration_units = length(units),
    calibration_sample_ids = samples,
    raw_calibration_coverage = mean(y >= lo & y <= hi),
    calibrated_test = calibrated_test), class = "MethConformalCalibration")
}
