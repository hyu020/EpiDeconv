#' Deconvolve methylation samples
#'
#' @param input Methylation input or beta matrix.
#' @param reference `MethReference` object or an adapter-specific reference.
#' @param method Solver or adapter name. `bvls`, `lasso`, and `elastic_net`
#'   require suggested packages that are not installed automatically.
#' @param sum_to_one Enforce compositional estimates.
#' @param min_probes Minimum common probes.
#' @param min_retention Minimum reference probe retention.
#' @param engine Computational engine. `"auto"` uses the compiled batch solver when available.
#' @param coefficient_policy Post-fit handling of coefficients. `"auto"` preserves
#'   unconstrained OLS/ridge coefficients and uses native constraints for other
#'   methods. `"simplex"` projects estimates to non-negative values summing to one
#'   while retaining unmodified values in `raw_estimates`.
#' @param na_action Missing-probe policy: solve exact sample subspaces,
#'   use the cohort-complete intersection, or fail explicitly. Applies to the ten
#'   common-input solvers; specialised adapters retain their upstream input contracts.
#' @param probe_offset Optional named numeric vector of frozen per-probe
#'   cross-platform residual offsets from [fit_probe_offset()]. Subtracted
#'   without `[0, 1]` clipping on each specimen's observed probe subspace.
#' @param weights Optional feature-by-sample non-negative observation precision
#'   weight matrix. Automatically extracted when `input` is a non-binary
#'   `MethSeqInput` object; `NULL` executes the exact binary bitmask path.
#' @param ... Solver arguments, including `variance_explained` (default `0.99`)
#'   and `max_components` for `pca_pgnnls`, `mask_dispatch` (`"adaptive"`,
#'   `"grouped"`, or `"ungrouped"`), or `group_masks` for `pgnnls`/`pca_pgnnls`.
#' @return A `MethDeconvResult` (or `MethLatentCompositionResult` for `refactor`).
#' @examples
#' reference_file <- system.file("extdata", "example_reference.tsv",
#'                               package = "EpiDeconv")
#' beta_file <- system.file("extdata", "example_beta.tsv",
#'                          package = "EpiDeconv")
#' reference_matrix <- as.matrix(utils::read.delim(reference_file,
#'                                                  row.names = 1,
#'                                                  check.names = FALSE))
#' beta <- as.matrix(utils::read.delim(beta_file, row.names = 1,
#'                                    check.names = FALSE))
#' reference <- create_reference(reference_matrix, id = "example_reference",
#'                               tissue = "synthetic")
#' result <- deconvolve(beta, reference, method = "pgnnls", min_probes = 10)
#' result$estimates
#' @export
deconvolve <- function(input, reference = NULL,
                       method = c("pgnnls", "pca_pgnnls", "ols", "ridge", "bvls", "lasso",
                                  "elastic_net", "epidish_rpc",
                                  "epidish_cp", "epidish_cbs", "houseman_cp",
                                  "methylcc", "refactor", "episcore", "hitimed",
                                  "hibed", "methylresolver", "hmd"),
                       sum_to_one = TRUE, min_probes = 50L, min_retention = 0.5,
                       engine = c("auto", "R", "cpp"),
                       coefficient_policy = c("auto", "raw", "truncate", "simplex"),
                       na_action = c("sample_subspace", "cohort_complete", "fail"),
                       probe_offset = NULL, weights = NULL, ...) {
  method <- match.arg(method)
  engine <- match.arg(engine)
  coefficient_policy <- match.arg(coefficient_policy)
  na_action <- match.arg(na_action)
  dots <- list(...)
  reserved <- intersect(names(dots), c("input", "object", "reference", "method"))
  if (length(reserved)) {
    stop("Do not pass reserved arguments through ...: ", paste(reserved, collapse = ", "),
         call. = FALSE)
  }
  if (!is.null(probe_offset) && method %in% c("hmd", "hitimed", "hibed", "methylresolver", "episcore", "methylcc", "refactor")) {
    stop("probe_offset applies to MethReference subspace solvers.", call. = FALSE)
  }
  if (method == "hmd") {
    if (!coefficient_policy %in% c("auto", "raw")) {
      stop("HMD preserves fixed-parent constraints; coefficient_policy must be 'auto' or 'raw'.", call. = FALSE)
    }
    if (engine == "cpp") stop("HMD uses the R/quadprog engine; use engine = 'auto' or 'R'.", call. = FALSE)
    if (!isTRUE(sum_to_one) && is.null(dots$parent_estimates)) {
      stop("For a partial HMD mass supply parent_estimates explicitly; sum_to_one = FALSE alone is ambiguous.", call. = FALSE)
    }
    return(do.call(deconvolve_hmd, c(list(input = input, reference = reference,
      min_probes = min_probes, min_retention = min_retention), dots)))
  }
  if (method == "hitimed") {
    if (is.null(dots$tumour_type)) {
      stop("method = 'hitimed' requires tumour_type in ...", call. = FALSE)
    }
    tumour_type <- dots$tumour_type
    dots$tumour_type <- NULL
    return(do.call(deconvolve_hitimed,
                   c(list(input = input, tumour_type = tumour_type), dots)))
  }
  if (method == "hibed") {
    return(do.call(deconvolve_hibed, c(list(input = input), dots)))
  }
  if (method == "methylresolver") {
    return(do.call(deconvolve_methylresolver,
                   c(list(input = input, reference = reference), dots)))
  }
  if (method == "episcore") {
    if (is.null(reference)) stop("method = 'episcore' requires a reference matrix.", call. = FALSE)
    return(do.call(deconvolve_episcore,
                   c(list(input = input, reference = reference), dots)))
  }
  if (method == "methylcc") {
    return(do.call(deconvolve_methylcc, c(list(object = input), dots)))
  }
  if (method == "refactor") {
    return(do.call(estimate_refactor, c(list(input = input), dots)))
  }
  if (is.null(reference) || !inherits(reference, "MethReference")) {
    stop("This method requires reference to be a MethReference.", call. = FALSE)
  }
  if (method %in% c("epidish_rpc", "epidish_cp", "epidish_cbs", "houseman_cp")) {
    epi_method <- switch(method,
      epidish_rpc = "RPC", epidish_cp = "CP", epidish_cbs = "CBS",
      houseman_cp = "CP"
    )
    return(.deconvolve_epidish_na_aware(
      input, reference, epi_method = epi_method, method_id = method,
      min_probes = min_probes, min_retention = min_retention,
      sum_to_one = sum_to_one, coefficient_policy = coefficient_policy,
      na_action = na_action, probe_offset = probe_offset, ...
    ))
  }
  raw_input <- input
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  use_weighted <- FALSE
  if (!is.null(weights)) {
    use_weighted <- TRUE
  } else if (inherits(raw_input, "MethSeqInput") && !is.null(raw_input$weights) &&
             !identical(raw_input$weight_mode, "binary")) {
    weights <- raw_input$weights
    use_weighted <- TRUE
  }

  compatibility <- check_compatibility(input, reference, min_probes, min_retention)
  if (!compatibility$compatible) {
    stop("Input/reference incompatibility: ", paste(compatibility$reasons, collapse = ", "), call. = FALSE)
  }
  probes <- compatibility$common_probes
  A <- reference$matrix[probes, , drop = FALSE]
  B <- input$beta[probes, , drop = FALSE]
  keep <- rowSums(is.finite(A)) == ncol(A)
  A <- A[keep, , drop = FALSE]
  B <- B[keep, , drop = FALSE]
  if (nrow(A) < min_probes) stop("Too few complete reference probes after filtering.", call. = FALSE)

  W_aligned <- NULL
  if (use_weighted) {
    W_in <- as.matrix(weights)
    storage.mode(W_in) <- "double"
    if (is.null(rownames(W_in)) && nrow(W_in) == nrow(input$beta)) rownames(W_in) <- rownames(input$beta)
    if (is.null(colnames(W_in)) && ncol(W_in) == ncol(input$beta)) colnames(W_in) <- colnames(input$beta)
    if (is.null(rownames(W_in)) || is.null(colnames(W_in)) ||
        !all(rownames(A) %in% rownames(W_in)) || !all(colnames(B) %in% colnames(W_in))) {
      stop("weights must cover all aligned reference probes and sample columns.", call. = FALSE)
    }
    W_aligned <- W_in[rownames(A), colnames(B), drop = FALSE]
    if (any(is.infinite(W_aligned)) || any(W_aligned[!is.na(W_aligned)] < 0)) {
      stop("Observation weights must be finite and non-negative.", call. = FALSE)
    }
    if (any(is.finite(B) & is.na(W_aligned))) {
      stop("Observation weights must not be NA on finite beta observations.", call. = FALSE)
    }
    W_aligned[is.na(W_aligned)] <- 0.0
    B[W_aligned <= 0] <- NA_real_
  }

  off_vec <- .validate_probe_offset(probe_offset, rownames(A))
  if (!is.null(off_vec)) {
    B <- sweep(B, 1L, off_vec, "-")
  }

  if (any(!is.finite(B)) && na_action == "fail") {
    stop("Missing values detected under na_action = 'fail'.", call. = FALSE)
  }
  if (na_action == "cohort_complete") {
    complete <- rowSums(is.finite(B)) == ncol(B)
    A <- A[complete, , drop = FALSE]
    B <- B[complete, , drop = FALSE]
    if (use_weighted) W_aligned <- W_aligned[complete, , drop = FALSE]
    if (nrow(A) < min_probes || nrow(A) / nrow(reference$matrix) < min_retention) {
      stop("Cohort-wide complete-case filtering dropped too many reference probes.", call. = FALSE)
    }
  }
  estimates <- matrix(NA_real_, ncol(A), ncol(B),
                      dimnames = list(colnames(A), colnames(B)))
  residual <- stats::setNames(rep(NA_real_, ncol(B)), colnames(B))
  convergence <- vector("list", ncol(B))
  pca_metrics <- vector("list", ncol(B))
  start <- proc.time()[[3L]]
  use_pca_cpp <- method == "pca_pgnnls" && engine != "R" &&
    exists(if (use_weighted) "cpp_pca_pgnnls_weighted_subspace_batch" else "cpp_pca_pgnnls_subspace_batch",
           mode = "function")
  use_cpp <- method == "pgnnls" && engine != "R" &&
    exists(if (use_weighted) "cpp_pgnnls_weighted_subspace_batch" else "cpp_pgnnls_subspace_batch",
           mode = "function")
  if (engine == "cpp" && !method %in% c("pgnnls", "pca_pgnnls")) {
    stop("The C++ engine supports pgnnls and pca_pgnnls.", call. = FALSE)
  }
  if (engine == "cpp" && method == "pgnnls" && !use_cpp) {
    stop("The C++ engine is unavailable.", call. = FALSE)
  }
  # Determine adaptive vs explicit mask dispatch for C++17 engines
  req_dispatch <- dots$mask_dispatch
  if (!is.null(req_dispatch)) {
    req_dispatch <- match.arg(req_dispatch, c("adaptive", "grouped", "ungrouped"))
  } else if (!is.null(dots$group_masks)) {
    req_dispatch <- if (isFALSE(dots$group_masks)) "ungrouped" else "grouped"
  } else {
    req_dispatch <- "adaptive"
  }
  cpp_group_flag <- req_dispatch != "ungrouped"
  cpp_adapt_flag <- req_dispatch == "adaptive"
  unique_groups_out <- NA_integer_
  dispatch_mode_used <- if (use_weighted) "R_weighted" else "R_grouped"

  if (use_pca_cpp) {
    if (!is.null(dots$max_components) && (length(dots$max_components) != 1L ||
        !is.finite(dots$max_components) || dots$max_components < 1 ||
        dots$max_components != as.integer(dots$max_components)))
      stop("max_components must be a positive integer.", call. = FALSE)
    min_p_eff <- max(min_probes, ceiling(min_retention * nrow(reference$matrix)))
    if (use_weighted) {
      fit_cpp <- cpp_pca_pgnnls_weighted_subspace_batch(A, B, W_aligned,
        var_thresh = dots$variance_explained %||% 0.99, sum_to_one = sum_to_one,
        min_probes = min_p_eff,
        tol = dots$tol %||% 1e-8, max_iter = dots$max_iter %||% 5000L,
        max_components = dots$max_components %||% 0L)
    } else {
      fit_cpp <- cpp_pca_pgnnls_subspace_batch(A, B,
        var_thresh = dots$variance_explained %||% 0.99, sum_to_one = sum_to_one,
        group_masks = cpp_group_flag,
        min_probes = min_p_eff,
        tol = dots$tol %||% 1e-8, max_iter = dots$max_iter %||% 5000L,
        max_components = dots$max_components %||% 0L,
        adaptive_dispatch = cpp_adapt_flag)
    }
    estimates[,] <- t(fit_cpp$estimates); residual[] <- fit_cpp$full_rmse
    unique_groups_out <- as.integer(fit_cpp$n_unique_groups)
    dispatch_mode_used <- as.character(fit_cpp$dispatch_mode %||% req_dispatch)
    for (j in seq_len(ncol(B))) {
      convergence[[j]] <- list(converged = as.logical(fit_cpp$converged[[j]]),
        iterations = fit_cpp$iterations[[j]], engine = "cpp",
        projected_gradient = fit_cpp$projected_gradient[[j]])
      pca_metrics[[j]] <- c(rank_used = fit_cpp$rank_used[[j]],
        subspace_rmse = fit_cpp$subspace_rmse[[j]], orthogonal_rmse = fit_cpp$orthogonal_rmse[[j]])
    }
  } else if (use_cpp) {
    if (use_weighted) {
      fit_cpp <- cpp_pgnnls_weighted_subspace_batch(
        A, B, W_aligned, nrow(reference$matrix), min_probes, min_retention, sum_to_one,
        tol = dots$tol %||% 1e-8, max_iter = dots$max_iter %||% 5000L)
    } else {
      fit_cpp <- cpp_pgnnls_subspace_batch(
        A, B, nrow(reference$matrix), min_probes, min_retention, sum_to_one,
        tol = dots$tol %||% 1e-8, max_iter = dots$max_iter %||% 5000L,
        group_masks = cpp_group_flag,
        adaptive_dispatch = cpp_adapt_flag)
    }
    estimates[,] <- fit_cpp$estimates
    residual[] <- fit_cpp$residual_rmse
    unique_groups_out <- as.integer(fit_cpp$unique_mask_groups)
    dispatch_mode_used <- as.character(fit_cpp$dispatch_mode %||% req_dispatch)
    for (j in seq_len(ncol(B))) {
      convergence[[j]] <- list(converged = isTRUE(fit_cpp$converged[[j]]),
        iterations = fit_cpp$iterations[[j]], engine = "cpp",
        projected_gradient = fit_cpp$projected_gradient[[j]],
        reason = fit_cpp$status[[j]])
    }
  } else if (use_weighted) {
    unique_groups_out <- ncol(B)
    for (j in seq_len(ncol(B))) {
      idx <- which(is.finite(B[, j]) & is.finite(W_aligned[, j]) & (W_aligned[, j] > 0))
      if (length(idx) < min_probes || length(idx) / nrow(reference$matrix) < min_retention) {
        convergence[[j]] <- list(converged = FALSE, iterations = 0L, engine = "R",
                                 reason = "insufficient_sample_probe_retention")
        next
      }
      wj <- W_aligned[idx, j]
      sj <- sqrt(wj / mean(wj))
      Ag_w <- A[idx, , drop = FALSE] * sj
      bj_w <- B[idx, j] * sj
      if (method == "pca_pgnnls") {
        fit <- .solve_pca_pgnnls_block(Ag_w, matrix(bj_w, ncol = 1L, dimnames = list(rownames(Ag_w), colnames(B)[j])),
          variance_explained = dots$variance_explained %||% 0.99,
          max_components = dots$max_components, sum_to_one = sum_to_one,
          tol = dots$tol %||% 1e-8, max_iter = dots$max_iter %||% 5000L,
          engine = "R")
        estimates[, j] <- fit$estimates[, 1L]
        residual[[j]] <- fit$full_rmse[[1L]]
        convergence[[j]] <- list(converged = fit$converged[[1L]],
          iterations = fit$iterations[[1L]], engine = fit$engine,
          projected_gradient = fit$projected_gradient[[1L]])
        pca_metrics[[j]] <- c(rank_used = fit$rank_used,
          subspace_rmse = fit$subspace_rmse[[1L]], orthogonal_rmse = fit$orthogonal_rmse[[1L]])
      } else {
        x <- switch(method,
          pgnnls = .solve_pgnnls(Ag_w, bj_w, sum_to_one = sum_to_one, ...),
          ols = .solve_ols(Ag_w, bj_w, sum_to_one = sum_to_one),
          ridge = .solve_ridge(Ag_w, bj_w, sum_to_one = sum_to_one, ...),
          bvls = .solve_bvls(Ag_w, bj_w, sum_to_one = sum_to_one, ...),
          lasso = .solve_glmnet(Ag_w, bj_w, alpha = 1, sum_to_one = sum_to_one, ...),
          elastic_net = .solve_glmnet(Ag_w, bj_w, alpha = 0.5, sum_to_one = sum_to_one, ...))
        estimates[, j] <- x
        residual[[j]] <- sqrt(mean((bj_w - as.vector(Ag_w %*% x))^2))
        convergence[[j]] <- list(converged = all(is.finite(x)) &&
          (isTRUE(attr(x, "converged")) || !method %in% c("pgnnls", "bvls", "lasso", "elastic_net")),
          iterations = attr(x, "iterations") %||% NA_integer_, engine = "R",
          projected_gradient = attr(x, "projected_gradient") %||% NA_real_)
      }
    }
  } else {
    groups <- .group_samples_by_missingness(B)
    unique_groups_out <- length(groups)
    for (grp in groups) {
      idx <- grp$probe_indices
      cols <- grp$sample_indices
      if (length(idx) < min_probes || length(idx) / nrow(reference$matrix) < min_retention) {
        for (j in cols) convergence[[j]] <- list(converged = FALSE,
          iterations = 0L, engine = "R", reason = "insufficient_sample_probe_retention")
        next
      }
      Ag <- A[idx, , drop = FALSE]
      Bg <- B[idx, cols, drop = FALSE]
      if (method == "pca_pgnnls") {
        fit <- .solve_pca_pgnnls_block(Ag, Bg,
          variance_explained = dots$variance_explained %||% 0.99,
          max_components = dots$max_components, sum_to_one = sum_to_one,
          tol = dots$tol %||% 1e-8, max_iter = dots$max_iter %||% 5000L,
          engine = engine)
        estimates[, cols] <- fit$estimates
        residual[cols] <- fit$full_rmse
        for (q in seq_along(cols)) {
          j <- cols[[q]]
          convergence[[j]] <- list(converged = fit$converged[[q]],
            iterations = fit$iterations[[q]], engine = fit$engine,
            projected_gradient = fit$projected_gradient[[q]])
          pca_metrics[[j]] <- c(rank_used = fit$rank_used,
            subspace_rmse = fit$subspace_rmse[[q]], orthogonal_rmse = fit$orthogonal_rmse[[q]])
        }
      } else {
        for (j in cols) {
          bj <- B[idx, j]
          x <- switch(method,
            pgnnls = .solve_pgnnls(Ag, bj, sum_to_one = sum_to_one, ...),
            ols = .solve_ols(Ag, bj, sum_to_one = sum_to_one),
            ridge = .solve_ridge(Ag, bj, sum_to_one = sum_to_one, ...),
            bvls = .solve_bvls(Ag, bj, sum_to_one = sum_to_one, ...),
            lasso = .solve_glmnet(Ag, bj, alpha = 1, sum_to_one = sum_to_one, ...),
            elastic_net = .solve_glmnet(Ag, bj, alpha = 0.5, sum_to_one = sum_to_one, ...))
          estimates[, j] <- x
          residual[[j]] <- sqrt(mean((bj - as.vector(Ag %*% x))^2))
          convergence[[j]] <- list(converged = all(is.finite(x)) &&
            (isTRUE(attr(x, "converged")) || !method %in% c("pgnnls", "bvls", "lasso", "elastic_net")),
            iterations = attr(x, "iterations") %||% NA_integer_, engine = "R",
            projected_gradient = attr(x, "projected_gradient") %||% NA_real_)
        }
      }
    }
  }
  raw_estimates <- estimates
  applied_policy <- coefficient_policy
  if (applied_policy == "auto") applied_policy <- "raw"
  if (applied_policy == "truncate") {
    estimates[is.finite(estimates)] <- pmax(estimates[is.finite(estimates)], 0)
  } else if (applied_policy == "simplex") {
    for (j in seq_len(ncol(estimates))) {
      if (all(is.finite(estimates[, j]))) estimates[, j] <- project_simplex(estimates[, j])
    }
  }
  if (applied_policy != "raw") {
    for (j in seq_len(ncol(B))) {
      ok <- is.finite(B[, j])
      if (all(is.finite(estimates[, j])) && any(ok)) {
        dif_j <- B[ok, j] - as.vector(A[ok, , drop = FALSE] %*% estimates[, j])
        if (use_weighted) {
          wj <- W_aligned[ok, j]
          uj <- wj / mean(wj)
          residual[[j]] <- sqrt(mean(uj * (dif_j^2)))
        } else {
          residual[[j]] <- sqrt(mean(dif_j^2))
        }
      }
    }
  }
  runtime <- proc.time()[[3L]] - start
  names(convergence) <- colnames(B)
  miss_diag <- diagnose_missingness(
    raw_input, reference,
    weights = if (use_weighted) W_aligned else NULL,
    ref_weight = if (inherits(raw_input, "MethSeqInput")) raw_input$ref_weight else NULL
  )
  if (!use_weighted && (use_cpp || use_pca_cpp) && isTRUE(cpp_adapt_flag) && !is.null(miss_diag$unique_mask_groups)) {
    unique_groups_out <- as.integer(miss_diag$unique_mask_groups)
  }
  result <- structure(list(
    estimates = estimates,
    raw_estimates = raw_estimates,
    method = method,
    reference_id = reference$id,
    platform = input$platform,
    common_probes = rownames(A),
    probe_retention = nrow(A) / nrow(reference$matrix),
    sample_probe_retention = colSums(is.finite(B)) / nrow(reference$matrix),
    na_action = na_action, unique_mask_groups = unique_groups_out,
    mask_dispatch = dispatch_mode_used,
    missingness_diagnostics = miss_diag,
    pca_diagnostics = if (method == "pca_pgnnls") pca_metrics else NULL,
    residual_rmse = residual,
    convergence = convergence,
    runtime_seconds = runtime,
    sum_to_one = sum_to_one,
    coefficient_policy = applied_policy,
    call = match.call(),
    diagnostics = NULL
  ), class = "MethDeconvResult")
  result$diagnostics <- diagnose_deconvolution(result, reference)
  result
}

`%||%` <- function(x, y) if (is.null(x)) y else x

#' Run several compatible methods
#'
#' @param input Methylation input.
#' @param reference `MethReference` or adapter-specific reference.
#' @param methods Character vector of methods.
#' @param continue_on_error Preserve failures as `MethDeconvFailure` records.
#' @param method_args Named list of method-specific argument lists.
#' @param ... Passed to [deconvolve()].
#' @return Named list of `MethDeconvResult` or `MethDeconvFailure` objects.
#' @examples
#' A <- matrix(runif(180), nrow = 60, ncol = 3,
#'             dimnames = list(paste0("cg", seq_len(60)), c("A", "B", "C")))
#' ref <- create_reference(A, id = "toy", tissue = "synthetic")
#' beta <- A %*% matrix(c(0.2, 0.3, 0.5), ncol = 1,
#'                      dimnames = list(c("A", "B", "C"), "S1"))
#' fits <- deconvolve_many(beta, ref, methods = c("pgnnls", "pca_pgnnls"))
#' names(fits)
#' @export
deconvolve_many <- function(input, reference = NULL,
                            methods = c("pgnnls", "ols", "ridge", "epidish_rpc"),
                            continue_on_error = TRUE, method_args = list(), ...) {
  if (!is.character(methods) || !length(methods) || anyNA(methods) || any(methods == "")) {
    stop("methods must be a non-empty character vector.", call. = FALSE)
  }
  if (!is.list(method_args) || (length(method_args) && is.null(names(method_args)))) {
    stop("method_args must be a named list.", call. = FALSE)
  }
  common_args <- list(...)
  reserved <- intersect(names(common_args), c("input", "reference", "method"))
  if (length(reserved)) {
    stop("Do not pass reserved arguments through ...: ", paste(reserved, collapse = ", "),
         call. = FALSE)
  }
  out <- lapply(methods, function(m) {
    specific <- method_args[[m]] %||% list()
    if (!is.list(specific)) stop("Each method_args entry must be a list.", call. = FALSE)
    args <- utils::modifyList(common_args, specific)
    tryCatch(do.call(deconvolve,
                     c(list(input = input, reference = reference, method = m), args)),
             error = function(e) {
      if (!continue_on_error) stop(e)
      structure(list(method = m, error = conditionMessage(e)), class = "MethDeconvFailure")
    })
  })
  names(out) <- methods
  out
}

#' @export
print.MethDeconvResult <- function(x, ...) {
  cat("<MethDeconvResult>\n")
  cat(" method:    ", x$method, "\n", sep = "")
  if (!is.null(x$alias_of) && !is.na(x$alias_of)) {
    cat(" alias of:  ", x$alias_of, "\n", sep = "")
  }
  cat(" reference: ", x$reference_id, "\n", sep = "")
  cat(" samples:   ", ncol(x$estimates), "\n", sep = "")
  cat(" cell types:", nrow(x$estimates), "\n")
  cat(" probes:    ", length(x$common_probes), "\n", sep = "")
  if (identical(x$method, "hmd")) {
    cat(" output:    model profile contributions\n")
    cat(" reporting: ", x$reporting_status, "\n", sep = "")
    cat(" parents:   ", nrow(x$parent_estimates), "\n", sep = "")
    cat(" unresolved model mass: ", mean(colSums(x$unresolved_mass), na.rm = TRUE), "\n", sep = "")
  }
  invisible(x)
}

#' @export
summary.MethDeconvResult <- function(object, ...) {
  out <- list(
    method = object$method,
    reference_id = object$reference_id,
    dimensions = dim(object$estimates),
    residual_rmse = summary(object$residual_rmse),
    runtime_seconds = object$runtime_seconds,
    diagnostics = object$diagnostics
  )
  if (identical(object$method, "hmd")) {
    out$estimate_type <- object$estimate_type
    out$parent_strategy <- object$parent_strategy
    out$reporting_status <- object$reporting_status
    out$parent_estimates <- object$parent_estimates
    out$unresolved_mass <- object$unresolved_mass
    out$numerical_diagnostics <- object$numerical_diagnostics
  }
  out
}
