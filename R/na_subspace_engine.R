#' Group sample columns by exact finite-probe bitmask
#'
#' @param B Numeric matrix (probes x samples) possibly containing NA/NaN.
#' @return List of mask groups, each containing `sample_indices` and `probe_indices`.
#' @keywords internal
.group_samples_by_missingness <- function(B) {
  finite_mat <- is.finite(B)
  obs_counts <- colSums(finite_mat)
  # Fast path: 100% complete matrix (zero overhead)
  if (all(obs_counts == nrow(B))) {
    return(list(list(
      key = "ALL_COMPLETE",
      sample_indices = seq_len(ncol(B)),
      probe_indices = seq_len(nrow(B))
    )))
  }
  # Use integer hashing over packed raw vectors to avoid NUL-byte string truncation
  raw_keys <- lapply(seq_len(ncol(B)), function(j) {
    as.integer(packBits(c(finite_mat[, j], rep(FALSE, (8L - nrow(B) %% 8L) %% 8L))))
  })
  str_keys <- vapply(raw_keys, paste, character(1L), collapse = ",")
  split_cols <- split(seq_len(ncol(B)), factor(str_keys, levels = unique(str_keys)))
  lapply(names(split_cols), function(k) {
    cols <- split_cols[[k]]
    list(
      key = k,
      sample_indices = cols,
      probe_indices = which(finite_mat[, cols[[1L]]])
    )
  })
}

#' Diagnose missing-probe subspace information retention and cell-specific CII
#'
#' Computes closed-form Subspace Fisher Information Retention (`fir`), Trace
#' Information Retention (`tir`), subspace condition numbers, and Cell-Specific
#' Identifiability Inflation (`cii_matrix`) for each sample's observed probe set.
#'
#' @param input A `MethArrayInput` or beta matrix.
#' @param reference A `MethReference` object.
#' @param cii_warn_threshold Threshold on `max_cii` (default `4.0`, corresponding
#'   to 2x asymptotic standard-error inflation) triggering a sample warning flag.
#' @return A list containing `sample_summary` (data.frame), `cii_matrix`
#'   (cell_type x sample matrix), and `warnings` (character vector).
#' @export
diagnose_missingness <- function(input, reference, cii_warn_threshold = 4.0) {
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  if (!inherits(reference, "MethReference")) {
    stop("reference must be a MethReference object.", call. = FALSE)
  }
  if (!is.finite(cii_warn_threshold) || cii_warn_threshold < 1) {
    stop("cii_warn_threshold must be a finite number >= 1.", call. = FALSE)
  }
  common <- intersect(rownames(input$beta), rownames(reference$matrix))
  A <- reference$matrix
  keep <- rowSums(is.finite(A)) == ncol(A)
  A <- A[keep, , drop = FALSE]
  B <- matrix(NA_real_, nrow(A), ncol(input$beta),
              dimnames = list(rownames(A), colnames(input$beta)))
  common <- intersect(rownames(A), common)
  B[common, ] <- input$beta[common, , drop = FALSE]

  if (nrow(A) < 2L || ncol(A) < 2L) {
    stop("At least 2 complete common probes and 2 cell types are required.", call. = FALSE)
  }

  if (exists("cpp_subspace_identifiability", mode = "function")) {
    sub_diag <- cpp_subspace_identifiability(A, B, ridge = 1e-10)
  } else {
    sub_diag <- .r_subspace_identifiability_fallback(A, B, ridge = 1e-10)
  }

  cii_mat <- sub_diag$cii_matrix
  dimnames(cii_mat) <- list(colnames(A), colnames(B))
  obs_n <- colSums(is.finite(B))
  ret_vec <- obs_n / nrow(reference$matrix)
  worst_cell <- apply(cii_mat, 2L, function(v) {
    if (all(is.na(v))) NA_character_ else colnames(A)[[which.max(v)]]
  })
  flagged <- is.finite(sub_diag$max_cii) & (sub_diag$max_cii > cii_warn_threshold)

  sample_summary <- data.frame(
    sample_id = colnames(B),
    observed_probes = as.integer(obs_n),
    missing_aligned_probes = as.integer(nrow(A) - obs_n),
    sample_probe_retention = as.numeric(ret_vec),
    fir = as.numeric(sub_diag$fir),
    tir = as.numeric(sub_diag$tir),
    subspace_condition_number = as.numeric(sub_diag$subspace_condition_number),
    max_cii = as.numeric(sub_diag$max_cii),
    max_se_inflation = sqrt(as.numeric(sub_diag$max_cii)),
    most_affected_cell = worst_cell,
    cii_flagged = flagged,
    stringsAsFactors = FALSE
  )

  warns <- character()
  if (any(flagged, na.rm = TRUE)) {
    warns <- c(warns, "subspace_identifiability_inflation")
  }
  if (any(sub_diag$fir < 0.70, na.rm = TRUE)) {
    warns <- c(warns, "low_fisher_information_retention")
  }

  structure(list(
    sample_summary = sample_summary,
    cii_matrix = cii_mat,
    unique_mask_groups = sub_diag$unique_mask_groups,
    cii_warn_threshold = cii_warn_threshold,
    warnings = warns
  ), class = "MethMissingnessDiagnostics")
}

.r_subspace_identifiability_fallback <- function(A, B, ridge = 1e-10) {
  k <- ncol(A)
  n <- ncol(B)
  Ac <- scale(A, center = TRUE, scale = FALSE)
  sig_full <- crossprod(Ac) + diag(ridge, k)
  ld_full <- as.numeric(determinant(sig_full, logarithm = TRUE)$modulus)
  tr_full <- max(sum(diag(sig_full)), 1e-15)
  inv_full_diag <- pmax(diag(solve(sig_full)), 1e-15)

  groups <- .group_samples_by_missingness(B)
  fir <- tir <- cond_num <- max_cii <- rep(NA_real_, n)
  cii_mat <- matrix(NA_real_, nrow = k, ncol = n)

  for (grp in groups) {
    pidx <- grp$probe_indices
    if (length(pidx) < k) next
    As <- scale(A[pidx, , drop = FALSE], center = TRUE, scale = FALSE)
    sig_s <- crossprod(As) + diag(ridge, k)
    ld_s <- as.numeric(determinant(sig_s, logarithm = TRUE)$modulus)
    fir_v <- min(1, max(0, exp((ld_s - ld_full) / k)))
    tir_v <- min(1, max(0, sum(diag(sig_s)) / tr_full))
    sv <- svd(As, nu = 0L, nv = 0L)$d
    cond_v <- if (length(sv) && min(sv) > 1e-15) max(sv) / min(sv) else Inf
    inv_s_diag <- pmax(diag(tryCatch(solve(sig_s), error = function(e) matrix(Inf, k, k))), 0)
    cii_v <- pmin(pmax(inv_s_diag / inv_full_diag, 1), 1e12)

    cols <- grp$sample_indices
    fir[cols] <- fir_v
    tir[cols] <- tir_v
    cond_num[cols] <- cond_v
    max_cii[cols] <- max(cii_v)
    cii_mat[, cols] <- matrix(cii_v, nrow = k, ncol = length(cols))
  }
  list(
    fir = fir, tir = tir, subspace_condition_number = cond_num,
    max_cii = max_cii, cii_matrix = cii_mat,
    unique_mask_groups = length(groups)
  )
}

#' NA-aware bitmask-grouped EpiDISH adapter (`epidish_rpc`, `epidish_cp`, `epidish_cbs`)
#'
#' Drop-in upgrade for `.deconvolve_epidish()` in `R/adapters.R` supporting
#' `na_action = c("sample_subspace", "cohort_complete", "fail")`. Eliminates
#' whole-cohort crashes when `preprocess_idat()` masks failed probes (`detP > 0.01`)
#' and preserves exact single-sample invariance.
#' @keywords internal
.deconvolve_epidish_na_aware <- function(
    input, reference, epi_method, method_id,
    min_probes = 50L, min_retention = 0.5,
    sum_to_one = TRUE,
    coefficient_policy = c("auto", "raw", "truncate", "simplex"),
    na_action = c("sample_subspace", "cohort_complete", "fail"),
    ...) {
  if (!requireNamespace("EpiDISH", quietly = TRUE)) {
    stop("Method '", method_id, "' requires Bioconductor package EpiDISH.", call. = FALSE)
  }
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  coefficient_policy <- match.arg(coefficient_policy)
  na_action <- match.arg(na_action)

  compatibility <- check_compatibility(input, reference, min_probes, min_retention)
  if (!compatibility$compatible) {
    stop("Input/reference incompatibility: ",
         paste(compatibility$reasons, collapse = ", "), call. = FALSE)
  }
  probes <- compatibility$common_probes
  A <- reference$matrix[probes, , drop = FALSE]
  B <- input$beta[probes, , drop = FALSE]
  keep <- rowSums(is.finite(A)) == ncol(A)
  A <- A[keep, , drop = FALSE]
  B <- B[keep, , drop = FALSE]
  if (nrow(A) < min_probes) {
    stop("Too few complete reference probes after filtering.", call. = FALSE)
  }

  if (any(!is.finite(B))) {
    if (na_action == "fail") {
      stop("Missing values detected in aligned beta matrix under na_action = 'fail'.",
           call. = FALSE)
    }
    if (na_action == "cohort_complete") {
      ok_rows <- rowSums(is.finite(B)) == ncol(B)
      A <- A[ok_rows, , drop = FALSE]
      B <- B[ok_rows, , drop = FALSE]
      if (nrow(A) < min_probes || (nrow(A) / nrow(reference$matrix)) < min_retention) {
        stop("Cohort-wide complete-case filtering dropped too many reference probes.",
             call. = FALSE)
      }
    }
  }

  dots <- list(...)
  backend_verbose <- isTRUE(dots$backend_verbose)
  alias_of <- if (identical(method_id, "houseman_cp")) "epidish_cp" else NA_character_
  if (!is.na(alias_of)) {
    warning("'houseman_cp' is a compatibility alias of 'epidish_cp'; do not count them as independent backends.",
            call. = FALSE)
  }
  constraint <- dots$constraint %||% if (isTRUE(sum_to_one)) "equality" else "inequality"

  k <- ncol(A)
  n <- ncol(B)
  raw_estimates <- matrix(NA_real_, nrow = k, ncol = n,
                          dimnames = list(colnames(A), colnames(B)))
  residual <- stats::setNames(rep(NA_real_, n), colnames(B))
  sample_ret <- stats::setNames(colSums(is.finite(B)) / nrow(reference$matrix), colnames(B))
  convergence <- stats::setNames(vector("list", n), colnames(B))

  backend_results <- list()
  groups <- .group_samples_by_missingness(B)
  mask_group_count <- length(groups)
  backend_nu_by_sample <- stats::setNames(rep(NA_real_, n), colnames(B))
  frozen_nu <- dots$cbs_nu_by_sample
  if (epi_method == "CBS" && !is.null(frozen_nu)) {
    if (is.null(names(frozen_nu)) || !all(colnames(B) %in% names(frozen_nu))) {
      stop("cbs_nu_by_sample must be named for every sample.", call. = FALSE)
    }
    frozen_nu <- frozen_nu[colnames(B)]
    if (any(!is.finite(frozen_nu) | frozen_nu <= 0 | frozen_nu > 1)) {
      stop("cbs_nu_by_sample must contain finite values in (0, 1].", call. = FALSE)
    }
    groups <- unlist(lapply(groups, function(g) {
      lapply(split(g$sample_indices, frozen_nu[g$sample_indices]), function(idx) {
        list(probe_indices = g$probe_indices, sample_indices = idx)
      })
    }), recursive = FALSE)
  }
  start <- proc.time()[[3L]]

  for (grp in groups) {
    pidx <- grp$probe_indices
    sidx <- grp$sample_indices
    ret_g <- length(pidx) / nrow(reference$matrix)
    if (length(pidx) < min_probes || ret_g < min_retention) {
      reason_str <- if (length(pidx) < min_probes) "too_many_missing_probes" else "low_sample_probe_retention"
      for (j in sidx) {
        convergence[[j]] <- list(converged = FALSE, iterations = 0L,
                                 engine = "EpiDISH", reason = reason_str)
      }
      next
    }
    Ag <- A[pidx, , drop = FALSE]
    Bg <- B[pidx, sidx, drop = FALSE]
    run_one_group <- function() {
      EpiDISH::epidish(
        beta.m = Bg, ref.m = Ag, method = epi_method,
        maxit = dots$maxit %||% 50L,
        nu.v = if (epi_method == "CBS" && !is.null(frozen_nu)) {
          unname(frozen_nu[sidx[[1L]]])
        } else dots$nu.v %||% c(0.25, 0.5, 0.75),
        constraint = constraint
      )
    }
    fit_g <- tryCatch({
      if (backend_verbose) run_one_group() else {
        tmp <- NULL
        invisible(utils::capture.output(tmp <- run_one_group()))
        tmp
      }
    }, error = function(e) e)

    if (inherits(fit_g, "error")) {
      for (j in sidx) {
        convergence[[j]] <- list(converged = FALSE, iterations = NA_integer_,
                                 engine = "EpiDISH", reason = conditionMessage(fit_g))
      }
    } else {
      backend_results[[length(backend_results) + 1L]] <- fit_g
      est_g <- t(as.matrix(fit_g$estF))
      est_g <- est_g[colnames(Ag), colnames(Bg), drop = FALSE]
      raw_estimates[, sidx] <- est_g
      for (idx_local in seq_along(sidx)) {
        j <- sidx[[idx_local]]
        if (epi_method == "CBS") backend_nu_by_sample[[j]] <- fit_g$nu[[idx_local]]
        convergence[[j]] <- list(converged = all(is.finite(est_g[, idx_local])),
                                 iterations = NA_integer_, engine = "EpiDISH",
                                 nu = if (epi_method == "CBS") fit_g$nu[[idx_local]] else NA_real_)
      }
    }
  }

  runtime <- proc.time()[[3L]] - start
  estimates <- raw_estimates
  applied_policy <- if (coefficient_policy == "auto") {
    if (isTRUE(sum_to_one)) "simplex" else "raw"
  } else coefficient_policy

  for (j in seq_len(n)) {
    if (!all(is.finite(estimates[, j]))) next
    if (applied_policy == "truncate") {
      estimates[, j] <- pmax(estimates[, j], 0)
    } else if (applied_policy == "simplex") {
      estimates[, j] <- project_simplex(estimates[, j])
    }
    ok <- is.finite(B[, j])
    residual[[j]] <- sqrt(mean((B[ok, j] - as.vector(A[ok, , drop = FALSE] %*% estimates[, j]))^2))
  }

  miss_diag <- diagnose_missingness(input, reference)
  result <- structure(list(
    estimates = estimates,
    raw_estimates = raw_estimates,
    method = method_id,
    canonical_method = if (is.na(alias_of)) method_id else alias_of,
    alias_of = alias_of,
    backend_method = epi_method,
    backend_version = as.character(utils::packageVersion("EpiDISH")),
    reference_id = reference$id,
    platform = input$platform,
    common_probes = rownames(A),
    probe_retention = nrow(A) / nrow(reference$matrix),
    sample_probe_retention = sample_ret,
    missingness_diagnostics = miss_diag,
    na_action = na_action,
    unique_mask_groups = mask_group_count,
    execution_groups = length(groups),
    backend_nu_by_sample = backend_nu_by_sample,
    residual_rmse = residual,
    convergence = convergence,
    runtime_seconds = runtime,
    sum_to_one = sum_to_one,
    coefficient_policy = applied_policy,
    backend_constraint = constraint,
    backend_result = if (length(backend_results) == 1L) backend_results[[1L]] else NULL,
    backend_results = backend_results,
    call = match.call(),
    diagnostics = NULL
  ), class = "MethDeconvResult")
  result$diagnostics <- diagnose_deconvolution(result, reference)
  result$diagnostics$warnings <- unique(c(result$diagnostics$warnings, miss_diag$warnings))
  result
}
