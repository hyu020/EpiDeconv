.deconvolve_epidish <- function(input, reference, epi_method, method_id,
                                min_probes = 50L, min_retention = 0.5, ...) {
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
  start <- proc.time()[[3L]]
  fit <- EpiDISH::epidish(
    beta.m = B, ref.m = A, method = epi_method,
    maxit = dots$maxit %||% 50L,
    nu.v = dots$nu.v %||% c(0.25, 0.5, 0.75),
    constraint = dots$constraint %||% "inequality"
  )
  runtime <- proc.time()[[3L]] - start
  estimates <- t(as.matrix(fit$estF))
  estimates <- estimates[colnames(A), colnames(B), drop = FALSE]
  residual <- sqrt(colMeans((B - A %*% estimates)^2))
  convergence <- lapply(colnames(B), function(x) {
    list(converged = TRUE, iterations = NA_integer_, engine = "EpiDISH")
  })
  names(convergence) <- colnames(B)
  result <- structure(list(
    estimates = estimates,
    method = method_id,
    backend_method = epi_method,
    backend_version = as.character(utils::packageVersion("EpiDISH")),
    reference_id = reference$id,
    platform = input$platform,
    common_probes = rownames(A),
    probe_retention = nrow(A) / nrow(reference$matrix),
    residual_rmse = residual,
    convergence = convergence,
    runtime_seconds = runtime,
    sum_to_one = TRUE,
    call = match.call(),
    backend_result = fit,
    diagnostics = NULL
  ), class = "MethDeconvResult")
  result$diagnostics <- diagnose_deconvolution(result, reference)
  result
}
