#' Estimate whole-blood cell composition with methylCC
#' @param object A methylCC-supported RGChannelSet, GenomicMethylSet, or BSseq object.
#' @param ... Passed to `methylCC::estimatecc()`.
#' @return A standardized MethDeconvResult containing six blood-cell fractions.
#' @export
deconvolve_methylcc <- function(object, ...) {
  if (!requireNamespace("methylCC", quietly = TRUE)) {
    stop("deconvolve_methylcc() requires the Bioconductor package methylCC.",
         call. = FALSE)
  }
  dots <- list(...)
  if (is.null(dots$find_dmrs_object) && !isTRUE(dots$demo)) {
    dots$find_dmrs_object <- prepare_methylcc_dmrs()
  }
  start <- proc.time()[[3L]]
  backend <- do.call(methylCC::estimatecc, c(list(object = object), dots))
  counts <- as.matrix(methylCC::cell_counts(backend))
  estimates <- t(counts)
  if (!nrow(estimates) || !ncol(estimates) || any(!is.finite(estimates)) ||
      any(estimates < -1e-8)) {
    stop("methylCC returned invalid cell-fraction estimates.", call. = FALSE)
  }
  runtime <- proc.time()[[3L]] - start
  convergence <- lapply(colnames(estimates), function(x) {
    list(converged = TRUE, iterations = NA_integer_, engine = "methylCC")
  })
  names(convergence) <- colnames(estimates)
  structure(list(
    estimates = estimates, method = "methylcc",
    backend_version = as.character(utils::packageVersion("methylCC")),
    reference_id = "methylCC_internal", platform = "unknown",
    common_probes = character(), probe_retention = NA_real_,
    residual_rmse = stats::setNames(rep(NA_real_, ncol(estimates)), colnames(estimates)),
    convergence = convergence, runtime_seconds = runtime, sum_to_one = TRUE,
    call = match.call(), backend_result = backend, diagnostics = list(
      warnings = character(), sum_to_one_error = abs(colSums(estimates) - 1)
    )
  ), class = "MethDeconvResult")
}

#' Prepare the default methylCC blood DMR model
#' @param cache_file Optional RDS cache path.
#' @param overwrite Recompute an existing cache.
#' @return The upstream methylCC DMR object.
#' @export
prepare_methylcc_dmrs <- function(cache_file = NULL, overwrite = FALSE) {
  if (!is.null(cache_file) && file.exists(cache_file) && !overwrite) {
    return(readRDS(cache_file))
  }
  needed <- c("methylCC", "minfi", "FlowSorted.Blood.450k")
  missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Preparing methylCC DMRs requires: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  data_env <- new.env(parent = emptyenv())
  utils::data("FlowSorted.Blood.450k", package = "FlowSorted.Blood.450k",
              envir = data_env)
  rg <- data_env[["FlowSorted.Blood.450k"]]
  training <- minfi::preprocessIllumina(rg)
  training <- minfi::mapToGenome(training, mergeManifest = FALSE)
  if (!exists(".find_dmrs", envir = asNamespace("methylCC"), inherits = FALSE)) {
    stop("The installed methylCC version no longer exposes the required DMR builder; ",
         "supply find_dmrs_object explicitly or install a supported methylCC version.",
         call. = FALSE)
  }
  find_dmrs <- get(".find_dmrs", envir = asNamespace("methylCC"), inherits = FALSE)
  model <- suppressWarnings(find_dmrs(
    verbose = FALSE, include_cpgs = FALSE, include_dmrs = TRUE,
    mset_train_flow_sort = training
  ))
  if (!is.null(cache_file)) {
    dir.create(dirname(cache_file), recursive = TRUE, showWarnings = FALSE)
    saveRDS(model, cache_file, compress = "xz")
  }
  model
}

#' Estimate reference-free latent composition components with ReFACTor
#' @param input Methylation input or CpG-by-sample beta matrix.
#' @param k Assumed number of latent sources.
#' @param sparsity Number of selected signal CpGs.
#' @param covariates Optional sample-by-covariate design matrix.
#' @param ... Passed to `TCA::refactor()`.
#' @return A standardized latent-component result. Components are not labelled cell fractions.
#' @export
estimate_refactor <- function(input, k, sparsity = 500L, covariates = NULL, ...) {
  if (!requireNamespace("TCA", quietly = TRUE)) {
    stop("estimate_refactor() requires the CRAN package TCA.", call. = FALSE)
  }
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  X <- input$beta
  keep <- rowSums(is.finite(X)) == ncol(X) & apply(X, 1L, stats::sd) > 0
  X <- X[keep, , drop = FALSE]
  if (nrow(X) < sparsity) sparsity <- nrow(X)
  start <- proc.time()[[3L]]
  backend <- TCA::refactor(X, k = k, sparsity = sparsity, C = covariates,
                           log_file = NULL, verbose = FALSE, ...)
  runtime <- proc.time()[[3L]] - start
  structure(list(
    scores = backend$scores, loadings = backend$coeffs,
    ranked_features = backend$ranked_list, method = "refactor",
    labelled = FALSE, runtime_seconds = runtime,
    backend_version = as.character(utils::packageVersion("TCA")),
    backend_result = backend, call = match.call()
  ), class = "MethLatentCompositionResult")
}
