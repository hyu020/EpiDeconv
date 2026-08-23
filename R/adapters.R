.deconvolve_epidish <- function(input, reference, epi_method, method_id,
                                min_probes = 50L, min_retention = 0.5,
                                sum_to_one = TRUE,
                                coefficient_policy = c("auto", "raw", "truncate", "simplex"), ...) {
  if (!requireNamespace("EpiDISH", quietly = TRUE)) {
    stop("Method '", method_id,
         "' requires the Bioconductor package EpiDISH.", call. = FALSE)
  }
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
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
    stop("EpiDISH adapters currently require a complete beta matrix after probe matching.",
         call. = FALSE)
  }

  dots <- list(...)
  backend_verbose <- isTRUE(dots$backend_verbose)
  coefficient_policy <- match.arg(coefficient_policy)
  alias_of <- if (identical(method_id, "houseman_cp")) "epidish_cp" else NA_character_
  if (!is.na(alias_of)) {
    warning("'houseman_cp' is a compatibility alias of 'epidish_cp'; do not treat them as independent algorithms.",
            call. = FALSE)
  }
  constraint <- dots$constraint %||% if (isTRUE(sum_to_one)) "equality" else "inequality"
  start <- proc.time()[[3L]]
  run_backend <- function() EpiDISH::epidish(
      beta.m = B, ref.m = A, method = epi_method,
      maxit = dots$maxit %||% 50L,
      nu.v = dots$nu.v %||% c(0.25, 0.5, 0.75),
      constraint = constraint
    )
  if (backend_verbose) {
    fit <- run_backend()
  } else {
    invisible(utils::capture.output(fit <- run_backend()))
  }
  runtime <- proc.time()[[3L]] - start
  raw_estimates <- t(as.matrix(fit$estF))
  raw_estimates <- raw_estimates[colnames(A), colnames(B), drop = FALSE]
  estimates <- raw_estimates
  applied_policy <- coefficient_policy
  if (applied_policy == "auto") applied_policy <- if (isTRUE(sum_to_one)) "simplex" else "raw"
  if (applied_policy == "truncate") {
    estimates[is.finite(estimates)] <- pmax(estimates[is.finite(estimates)], 0)
  } else if (applied_policy == "simplex") {
    for (j in seq_len(ncol(estimates))) {
      if (all(is.finite(estimates[, j]))) estimates[, j] <- project_simplex(estimates[, j])
    }
  }
  residual <- sqrt(colMeans((B - A %*% estimates)^2))
  convergence <- lapply(colnames(B), function(x) {
    list(converged = TRUE, iterations = NA_integer_, engine = "EpiDISH")
  })
  names(convergence) <- colnames(B)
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
    residual_rmse = residual,
    convergence = convergence,
    runtime_seconds = runtime,
    sum_to_one = sum_to_one,
    coefficient_policy = applied_policy,
    backend_constraint = constraint,
    call = match.call(),
    backend_result = fit,
    diagnostics = NULL
  ), class = "MethDeconvResult")
  result$diagnostics <- diagnose_deconvolution(result, reference)
  result
}
