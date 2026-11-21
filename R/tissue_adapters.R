.standard_external_result <- function(estimates, method, backend, runtime,
                                      reference_id = paste0(backend, "_internal"),
                                      backend_result = NULL, platform = "unknown",
                                      input_samples = NULL,
                                      scale = c("auto", "fraction", "percent")) {
  scale <- match.arg(scale)
  estimates <- as.matrix(estimates)
  storage.mode(estimates) <- "double"
  if (!nrow(estimates) || !ncol(estimates) || is.null(rownames(estimates)) ||
      is.null(colnames(estimates)) || anyNA(rownames(estimates)) ||
      anyNA(colnames(estimates)) || any(rownames(estimates) == "") ||
      any(colnames(estimates) == "")) {
    stop("The external backend returned an unnamed or empty estimate matrix.", call. = FALSE)
  }
  if (anyDuplicated(rownames(estimates)) || anyDuplicated(colnames(estimates))) {
    stop("The external backend returned duplicated cell or sample names.", call. = FALSE)
  }
  finite_values <- estimates[is.finite(estimates)]
  if (!length(finite_values)) stop("The external backend returned no finite estimates.", call. = FALSE)
  if (scale == "percent" || (scale == "auto" && max(finite_values) > 1.5)) {
    estimates <- estimates / 100
  }
  if (any(estimates < -1e-8, na.rm = TRUE)) {
    stop("The external backend returned negative fractions.", call. = FALSE)
  }
  estimates[is.finite(estimates) & estimates < 0] <- 0
  if (!is.null(input_samples)) {
    if (!setequal(colnames(estimates), input_samples)) {
      stop("External backend sample names do not match the input.", call. = FALSE)
    }
    estimates <- estimates[, input_samples, drop = FALSE]
  }
  residual <- stats::setNames(rep(NA_real_, ncol(estimates)), colnames(estimates))
  convergence <- lapply(colnames(estimates), function(x) {
    list(converged = TRUE, iterations = NA_integer_, engine = backend)
  })
  names(convergence) <- colnames(estimates)
  structure(list(
    estimates = estimates, method = method,
    backend_version = as.character(utils::packageVersion(backend)),
    reference_id = reference_id, platform = platform,
    common_probes = character(), probe_retention = NA_real_,
    residual_rmse = residual, convergence = convergence,
    runtime_seconds = runtime, sum_to_one = TRUE, call = match.call(),
    backend_result = backend_result,
    diagnostics = list(
      warnings = if (any(abs(colSums(estimates, na.rm = TRUE) - 1) > 1e-4))
        "composition_sum_error" else character(),
      sum_to_one_error = abs(colSums(estimates, na.rm = TRUE) - 1),
      reconstruction_rmse = residual
    )
  ), class = "MethDeconvResult")
}

#' Tumour microenvironment deconvolution with HiTIMED
#' @param input Methylation input or CpG-by-sample beta matrix.
#' @param tumour_type TCGA-style tumour code supported by HiTIMED.
#' @param layer Hierarchical resolution layer from 1 to 6.
#' @param tissue_type `tumor` or a non-tumour label understood by HiTIMED.
#' @return A standardized MethDeconvResult.
#' @export
deconvolve_hitimed <- function(input, tumour_type, layer = 6L, tissue_type = "tumor") {
  if (!requireNamespace("HiTIMED", quietly = TRUE)) {
    stop("deconvolve_hitimed() requires the HiTIMED package from SalasLab.", call. = FALSE)
  }
  layer <- as.integer(layer)
  if (length(layer) != 1L || is.na(layer) || !layer %in% 1:6) {
    stop("layer must be an integer from 1 to 6.", call. = FALSE)
  }
  if (length(tumour_type) != 1L || is.na(tumour_type) || !nzchar(tumour_type)) {
    stop("tumour_type must be one non-empty tumour code.", call. = FALSE)
  }
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  beta <- input$beta
  hitimed_fun <- HiTIMED::HiTIMED_deconvolution
  if (!exists("query", envir = environment(hitimed_fun), inherits = TRUE)) {
    if (!requireNamespace("AnnotationHub", quietly = TRUE) ||
        !requireNamespace("ExperimentHub", quietly = TRUE)) {
      stop("HiTIMED requires AnnotationHub and ExperimentHub.", call. = FALSE)
    }
    compatibility_env <- new.env(parent = environment(hitimed_fun))
    compatibility_env$query <- AnnotationHub::query
    compatibility_env$ExperimentHub <- ExperimentHub::ExperimentHub
    environment(hitimed_fun) <- compatibility_env
  }
  start <- proc.time()[[3L]]
  backend <- hitimed_fun(beta, tumour_type, h = layer, tissue_type = tissue_type)
  runtime <- proc.time()[[3L]] - start
  estimates <- t(as.matrix(backend))
  .standard_external_result(estimates, "hitimed", "HiTIMED", runtime,
                            reference_id = paste0("HiTIMED_", tumour_type, "_h", layer),
                            backend_result = backend, platform = input$platform,
                            input_samples = colnames(beta), scale = "percent")
}

#' Brain cell deconvolution with HiBED
#' @param input Methylation input or CpG-by-sample beta matrix.
#' @param layer Hierarchical resolution layer, 1 or 2.
#' @return A standardized MethDeconvResult.
#' @export
deconvolve_hibed <- function(input, layer = 2L) {
  if (!requireNamespace("HiBED", quietly = TRUE)) {
    stop("deconvolve_hibed() requires the HiBED package from SalasLab.", call. = FALSE)
  }
  layer <- as.integer(layer)
  if (length(layer) != 1L || is.na(layer) || !layer %in% 1:2) {
    stop("layer must be 1 or 2.", call. = FALSE)
  }
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  beta <- input$beta
  start <- proc.time()[[3L]]
  backend <- HiBED::HiBED_deconvolution(beta, h = layer)
  runtime <- proc.time()[[3L]] - start
  .standard_external_result(t(as.matrix(backend)), "hibed", "HiBED", runtime,
                            reference_id = paste0("HiBED_h", layer),
                            backend_result = backend, platform = input$platform,
                            input_samples = colnames(beta), scale = "percent")
}

#' Robust tumour-mixture deconvolution with MethylResolver
#' @param input Methylation input or CpG-by-sample beta matrix.
#' @param reference Optional CpG-by-cell-type signature; defaults to the upstream package reference.
#' @param alpha Least-trimmed-squares alpha grid.
#' @param absolute Estimate purity-scaled absolute fractions.
#' @param ... Additional arguments passed to MethylResolver.
#' @return A standardized MethDeconvResult.
#' @export
deconvolve_methylresolver <- function(input, reference = NULL,
                                      alpha = seq(0.5, 0.9, by = 0.05),
                                      absolute = FALSE, ...) {
  if (!requireNamespace("MethylResolver", quietly = TRUE)) {
    stop("deconvolve_methylresolver() requires the upstream MethylResolver package.",
         call. = FALSE)
  }
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  beta <- input$beta
  original_samples <- colnames(beta)
  if (ncol(beta) == 1L) {
    duplicate <- beta
    colnames(duplicate) <- paste0(original_samples, "__technical_duplicate")
    beta <- cbind(beta, duplicate)
  }
  work <- tempfile("methylresolver_")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)
  output_name <- "result"
  args <- list(methylMix = beta, betaPrime = FALSE, outputPath = paste0(work, "/"),
               outputName = output_name, doPar = FALSE, numCores = 1,
               alpha = alpha, absolute = absolute)
  if (!is.null(reference)) args$methylSig <- as.matrix(reference)
  # Explicit data lookup avoids dependence on objects attached to the user's
  # search path by library(MethylResolver).
  upstream_data <- new.env(parent = emptyenv())
  if (is.null(reference)) {
    utils::data("MethylSig", package = "MethylResolver", envir = upstream_data)
    args$methylSig <- upstream_data$MethylSig
  }
  if (isTRUE(absolute) && is.null(list(...)$purityModel)) {
    utils::data("RFmodel", package = "MethylResolver", envir = upstream_data)
    args$purityModel <- upstream_data$RFmodel
  }
  # Upstream uses only these rows, but its generic factor conversion otherwise
  # copies every CpG before subsetting, which is costly for large cohorts.
  signature_probes <- intersect(rownames(args$methylSig), rownames(beta))
  args$methylMix <- beta[signature_probes, , drop = FALSE]
  args <- c(args, list(...))
  start <- proc.time()[[3L]]
  backend_return <- do.call(MethylResolver::MethylResolver, args)
  runtime <- proc.time()[[3L]] - start
  output_file <- file.path(work, paste0(output_name, ".txt"))
  if (!file.exists(output_file)) stop("MethylResolver did not create its expected result.", call. = FALSE)
  backend <- utils::read.delim(output_file, row.names = 1L, check.names = FALSE)
  backend <- backend[original_samples, , drop = FALSE]
  metric_columns <- c("RMSE1", "R1", "RMSE2", "R2")
  fraction_columns <- setdiff(names(backend), metric_columns)
  if (!absolute) fraction_columns <- fraction_columns[!grepl("^abs_|^Purity$", fraction_columns)]
  if (absolute) fraction_columns <- fraction_columns[grepl("^abs_|^Purity$", fraction_columns)]
  estimates <- t(as.matrix(backend[, fraction_columns, drop = FALSE]))
  .standard_external_result(estimates, "methylresolver", "MethylResolver", runtime,
                            reference_id = if (is.null(reference)) "MethylResolver_internal" else "user_reference",
                            backend_result = list(table = backend, return_value = backend_return),
                            platform = input$platform, input_samples = original_samples,
                            scale = "fraction")
}

#' Solid-tissue deconvolution with EpiSCORE
#' @param input Methylation input or beta matrix.
#' @param reference Gene-level EpiSCORE reference with a final weight column.
#' @param array_type `450k`, `850k`, or `EPICv2`; inferred from input when omitted.
#' @param preaggregated Input is already a gene-by-sample matrix.
#' @param use_weights Use EpiSCORE reference weights.
#' @param weight_threshold Informative-gene weight threshold.
#' @return A standardized MethDeconvResult.
#' @export
deconvolve_episcore <- function(input, reference,
                                array_type = NULL,
                                preaggregated = FALSE, use_weights = TRUE,
                                weight_threshold = 0.4) {
  if (!requireNamespace("EpiSCORE", quietly = TRUE)) {
    stop("deconvolve_episcore() requires EpiSCORE from aet21/EpiSCORE.", call. = FALSE)
  }
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  beta <- input$beta
  if (is.null(array_type)) {
    if (preaggregated) {
      array_type <- "450k"
    } else {
      array_type <- switch(input$platform,
                           `450K` = "450k", EPICv1 = "850k", EPICv2 = "EPICv2",
                           stop("array_type is required when the input platform is unknown.",
                                call. = FALSE))
    }
  }
  array_type <- match.arg(array_type, c("450k", "850k", "EPICv2"))
  reference <- as.matrix(reference)
  storage.mode(reference) <- "double"
  if (ncol(reference) < 2L || is.null(rownames(reference)) ||
      is.null(colnames(reference)) || anyNA(reference)) {
    stop("reference must be a complete gene-by-cell matrix with a final weight column.",
         call. = FALSE)
  }
  weights <- reference[, ncol(reference)]
  if (use_weights && (any(weights < 0 | weights > 1) ||
      sum(weights > weight_threshold) < 10L)) {
    stop("The final reference column must contain [0,1] weights with at least 10 informative genes.",
         call. = FALSE)
  }
  start <- proc.time()[[3L]]
  if (preaggregated) {
    gene_beta <- beta
  } else {
    aggregate_fun <- EpiSCORE::constAvBetaTSS
    dataset <- switch(array_type, `450k` = "probeInfo450k",
                      `850k` = "probeInfo850k", EPICv2 = "probeInfoEPICv2")
    compatibility_env <- new.env(parent = environment(aggregate_fun))
    utils::data(list = dataset, package = "EpiSCORE", envir = compatibility_env)
    compatibility_env$data <- function(...) invisible(NULL)
    environment(aggregate_fun) <- compatibility_env
    gene_beta <- aggregate_fun(beta, type = array_type)
  }
  if (length(intersect(rownames(gene_beta), rownames(reference))) < 10L) {
    stop("Fewer than 10 genes overlap the EpiSCORE input and reference.", call. = FALSE)
  }
  backend <- EpiSCORE::wRPC(gene_beta, as.matrix(reference), useW = use_weights,
                            wth = weight_threshold)
  runtime <- proc.time()[[3L]] - start
  .standard_external_result(t(as.matrix(backend$estF)), "episcore", "EpiSCORE", runtime,
                            reference_id = "EpiSCORE_user_reference",
                            backend_result = backend, platform = input$platform,
                            input_samples = colnames(beta), scale = "fraction")
}
