#' Group sample columns by exact finite-probe bitmask
#' @keywords internal
#' @noRd
.group_samples_by_missingness <- function(B) {
  finite_mat <- is.finite(B)
  obs_counts <- colSums(finite_mat)
  if (all(obs_counts == nrow(B))) {
    return(list(list(
      key = "ALL_COMPLETE",
      sample_indices = seq_len(ncol(B)),
      probe_indices = seq_len(nrow(B))
    )))
  }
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
#' @param input A `MethArrayInput`, `MethSeqInput`, or beta matrix.
#' @param reference A `MethReference` object.
#' @param cii_warn_threshold Threshold on `max_cii` (default `4.0`, corresponding
#'   to 2x asymptotic linear-model standard-error inflation) triggering a sample warning flag.
#' @param weights Optional feature-by-sample non-negative observation precision
#'   weight matrix. Automatically extracted when `input` is a non-binary
#'   `MethSeqInput` object; `NULL` runs the exact binary bitmask path.
#' @param ref_weight Optional positive scalar nominal reference precision weight
#'   used to normalize \eqn{\mathrm{CII}_{jc}^{(w)}} (defaults to `input$ref_weight`
#'   when available, or `1.0`).
#' @return A `MethMissingnessDiagnostics` list containing `sample_summary` (`data.frame`),
#'   `cii_matrix` (cell-by-sample matrix), `cii_shape_matrix` (depth-normalized
#'   shape-only CII matrix), and `warnings` (character vector).
#' @examples
#' A <- matrix(runif(180), nrow = 60, ncol = 3,
#'             dimnames = list(paste0("cg", seq_len(60)), c("A", "B", "C")))
#' ref <- create_reference(A, id = "toy", tissue = "synthetic")
#' beta <- cbind(S1 = A[, 1], S2 = A[, 2])
#' beta[1:10, 2] <- NA_real_
#' diagnose_missingness(beta, ref)$sample_summary
#' @export
diagnose_missingness <- function(input, reference, cii_warn_threshold = 4.0,
                                 weights = NULL, ref_weight = NULL) {
  raw_input <- input
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  if (!inherits(reference, "MethReference")) {
    stop("reference must be a MethReference object.", call. = FALSE)
  }
  if (!is.finite(cii_warn_threshold) || cii_warn_threshold < 1) {
    stop("cii_warn_threshold must be a finite number >= 1.", call. = FALSE)
  }
  use_weighted <- FALSE
  if (!is.null(weights)) {
    use_weighted <- TRUE
  } else if (inherits(raw_input, "MethSeqInput") && !is.null(raw_input$weights) &&
             !identical(raw_input$weight_mode, "binary")) {
    weights <- raw_input$weights
    if (is.null(ref_weight)) ref_weight <- raw_input$ref_weight
    use_weighted <- TRUE
  }

  common <- intersect(rownames(reference$matrix), rownames(input$beta))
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

  if (use_weighted) {
    W_in <- as.matrix(weights)
    storage.mode(W_in) <- "double"
    if (is.null(rownames(W_in)) && nrow(W_in) == nrow(input$beta)) {
      rownames(W_in) <- rownames(input$beta)
    }
    if (is.null(colnames(W_in)) && ncol(W_in) == ncol(input$beta)) {
      colnames(W_in) <- colnames(input$beta)
    }
    if (is.null(rownames(W_in)) || is.null(colnames(W_in)) ||
        !all(colnames(B) %in% colnames(W_in))) {
      stop("weights must be a feature-by-sample matrix covering all input sample columns.",
           call. = FALSE)
    }
    if (any(is.infinite(W_in)) || any(W_in[!is.na(W_in)] < 0)) {
      stop("Observation weights must be finite and non-negative.", call. = FALSE)
    }
    W_aligned <- matrix(0.0, nrow(A), ncol(B), dimnames = dimnames(B))
    w_common <- intersect(common, rownames(W_in))
    W_aligned[w_common, ] <- W_in[w_common, colnames(B), drop = FALSE]
    if (any(is.finite(B) & is.na(W_aligned))) {
      stop("Observation weights must not be NA on finite beta observations.", call. = FALSE)
    }
    W_aligned[is.na(W_aligned)] <- 0.0
    B[W_aligned <= 0] <- NA_real_
    w_ref_use <- if (is.null(ref_weight)) 1.0 else as.numeric(ref_weight)
    if (length(w_ref_use) != 1L || !is.finite(w_ref_use) || w_ref_use <= 0) {
      stop("ref_weight must be a positive finite scalar.", call. = FALSE)
    }
    if (exists("cpp_weighted_subspace_identifiability", mode = "function")) {
      sub_diag <- cpp_weighted_subspace_identifiability(A, B, W_aligned,
                                                        ref_weight = w_ref_use,
                                                        ridge = 1e-10)
    } else {
      sub_diag <- .r_weighted_subspace_identifiability_fallback(A, B, W_aligned,
                                                                ref_weight = w_ref_use,
                                                                ridge = 1e-10)
    }
  } else {
    if (exists("cpp_subspace_identifiability", mode = "function")) {
      sub_diag <- cpp_subspace_identifiability(A, B, ridge = 1e-10)
    } else {
      sub_diag <- .r_subspace_identifiability_fallback(A, B, ridge = 1e-10)
    }
  }

  cii_mat <- sub_diag$cii_matrix
  dimnames(cii_mat) <- list(colnames(A), colnames(B))
  cii_shape_mat <- if (!is.null(sub_diag$cii_shape_matrix)) sub_diag$cii_shape_matrix else cii_mat
  dimnames(cii_shape_mat) <- list(colnames(A), colnames(B))
  obs_n <- colSums(is.finite(B))
  p_eff_vec <- if (!is.null(sub_diag$p_eff)) as.numeric(sub_diag$p_eff) else as.numeric(obs_n)
  max_cii_shape_vec <- if (!is.null(sub_diag$max_cii_shape)) {
    as.numeric(sub_diag$max_cii_shape)
  } else {
    as.numeric(sub_diag$max_cii)
  }
  ret_vec <- obs_n / nrow(reference$matrix)
  worst_cell <- apply(cii_mat, 2L, function(v) {
    if (all(is.na(v))) NA_character_ else colnames(A)[[which.max(v)]]
  })
  flagged <- is.finite(sub_diag$max_cii) & (sub_diag$max_cii > cii_warn_threshold)

  sample_summary <- data.frame(
    sample_id = colnames(B),
    observed_probes = as.integer(obs_n),
    effective_probes = p_eff_vec,
    missing_aligned_probes = as.integer(nrow(A) - obs_n),
    sample_probe_retention = as.numeric(ret_vec),
    fir = as.numeric(sub_diag$fir),
    tir = as.numeric(sub_diag$tir),
    subspace_condition_number = as.numeric(sub_diag$subspace_condition_number),
    max_cii = as.numeric(sub_diag$max_cii),
    max_cii_shape = max_cii_shape_vec,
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
    cii_shape_matrix = cii_shape_mat,
    weighted = use_weighted,
    ref_weight = if (use_weighted) w_ref_use else 1.0,
    unique_mask_groups = sub_diag$unique_mask_groups,
    cii_warn_threshold = cii_warn_threshold,
    warnings = warns
  ), class = "MethMissingnessDiagnostics")
}

.r_weighted_subspace_identifiability_fallback <- function(A, B, W, ref_weight = 1.0, ridge = 1e-10) {
  k <- ncol(A)
  n <- ncol(B)
  Ac <- scale(A, center = TRUE, scale = FALSE)
  sig_full <- crossprod(Ac) + diag(ridge, k)
  ld_full <- as.numeric(determinant(sig_full, logarithm = TRUE)$modulus)
  tr_full <- max(sum(diag(sig_full)), 1e-15)
  inv_full_diag <- pmax(diag(solve(sig_full)), 1e-15)

  fir <- tir <- cond_num <- max_cii <- max_cii_sh <- rep(NA_real_, n)
  p_eff <- numeric(n)
  cii_mat <- cii_sh_mat <- matrix(NA_real_, nrow = k, ncol = n)

  for (j in seq_len(n)) {
    ok <- is.finite(B[, j]) & is.finite(W[, j]) & (W[, j] > 0)
    if (!any(ok)) next
    wj <- W[ok, j]
    sw <- sum(wj)
    sw2 <- sum(wj^2)
    if (sw2 > 0) p_eff[[j]] <- (sw^2) / sw2
    if (sum(ok) < k || sw <= 0) next
    As <- A[ok, , drop = FALSE]
    mu_w <- as.numeric(crossprod(wj, As)) / sw
    Asc_w <- sweep(As, 2L, mu_w, "-")
    Asc_nom <- Asc_w * sqrt(wj / ref_weight)
    sig_w <- crossprod(Asc_nom) + diag(ridge, k)
    ld_s <- as.numeric(determinant(sig_w, logarithm = TRUE)$modulus)
    fir[[j]] <- max(0, exp((ld_s - ld_full) / k))
    tir[[j]] <- max(0, sum(diag(sig_w)) / tr_full)
    sv <- svd(Asc_nom, nu = 0L, nv = 0L)$d
    cond_num[[j]] <- if (length(sv) && min(sv) > 1e-15) max(sv) / min(sv) else Inf
    inv_w_diag <- pmax(diag(solve(sig_w)), 0)
    cii_v <- pmin(pmax(inv_w_diag / inv_full_diag, 1e-6), 1e12)
    cii_v[abs(cii_v - 1) < 1e-12] <- 1
    cii_mat[, j] <- cii_v
    max_cii[[j]] <- max(cii_v)

    Asc_sh <- Asc_w * sqrt(wj * (sum(ok) / sw))
    sig_sh <- crossprod(Asc_sh) + diag(ridge, k)
    inv_sh_diag <- pmax(diag(solve(sig_sh)), 0)
    cii_sh <- pmin(pmax(inv_sh_diag / inv_full_diag, 1), 1e12)
    cii_sh_mat[, j] <- cii_sh
    max_cii_sh[[j]] <- max(cii_sh)
  }
  list(
    fir = fir, tir = tir, subspace_condition_number = cond_num,
    max_cii = max_cii, cii_matrix = cii_mat,
    max_cii_shape = max_cii_sh, cii_shape_matrix = cii_sh_mat,
    p_eff = p_eff, unique_mask_groups = n
  )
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

#' Observed-subspace bitmask-grouped EpiDISH adapter
#' @keywords internal
#' @noRd
.deconvolve_epidish_na_aware <- function(
    input, reference, epi_method, method_id,
    min_probes = 50L, min_retention = 0.5,
    sum_to_one = TRUE,
    coefficient_policy = c("auto", "raw", "truncate", "simplex"),
    na_action = c("sample_subspace", "cohort_complete", "fail"),
    probe_offset = NULL,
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
  off_vec <- .validate_probe_offset(probe_offset, rownames(A))
  if (!is.null(off_vec)) {
    B <- sweep(B, 1L, off_vec, "-")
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
