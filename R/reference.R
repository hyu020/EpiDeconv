#' Create a validated methylation reference
#'
#' @param matrix CpG-by-cell-type reference matrix.
#' @param id Stable reference identifier.
#' @param tissue Tissue or biological context.
#' @param platform Compatible platform labels.
#' @param metadata Optional provenance metadata.
#' @param harmonize Normalize EPIC v2 suffixes and collapse duplicate probes.
#' @param duplicate_strategy Duplicate collapsing strategy.
#' @return A `MethReference` object.
#' @examples
#' reference_matrix <- matrix(c(0.1, 0.8, 0.2, 0.7, 0.3, 0.6), nrow = 3,
#'                            dimnames = list(
#'                              paste0("cg", sprintf("%08d", 1:3)),
#'                              c("cell_a", "cell_b")))
#' create_reference(reference_matrix, id = "toy_reference", tissue = "synthetic")
#' @export
create_reference <- function(matrix, id, tissue, platform = "unknown", metadata = list(),
                             harmonize = TRUE,
                             duplicate_strategy = c("mean", "median")) {
  duplicate_strategy <- match.arg(duplicate_strategy)
  matrix <- as.matrix(matrix)
  storage.mode(matrix) <- "double"
  if (is.null(rownames(matrix)) || is.null(colnames(matrix))) {
    stop("Reference matrix requires CpG row names and cell-type column names.", call. = FALSE)
  }
  if (anyNA(rownames(matrix)) || any(rownames(matrix) == "") ||
      anyNA(colnames(matrix)) || any(colnames(matrix) == "")) {
    stop("Reference CpG and cell-type names must be non-empty.", call. = FALSE)
  }
  if (anyDuplicated(colnames(matrix))) {
    stop("Reference cell-type names must be unique.", call. = FALSE)
  }
  if (ncol(matrix) < 2L) stop("Reference requires at least two cell types.", call. = FALSE)
  if (length(id) != 1L || is.na(id) || !nzchar(id)) {
    stop("id must be one non-empty value.", call. = FALSE)
  }
  if (length(tissue) != 1L || is.na(tissue) || !nzchar(tissue)) {
    stop("tissue must be one non-empty value.", call. = FALSE)
  }
  allowed_platforms <- c("450K", "EPICv1", "EPICv2", "sequencing", "unknown")
  if (!length(platform) || anyNA(platform) || any(!platform %in% allowed_platforms)) {
    stop("platform must contain only 450K, EPICv1, EPICv2, sequencing, or unknown.", call. = FALSE)
  }
  if (!is.list(metadata)) stop("metadata must be a list.", call. = FALSE)
  harmonization <- NULL
  if (harmonize) {
    matrix <- harmonize_probes(matrix, strategy = duplicate_strategy, normalize_ids = TRUE)
    harmonization <- attr(matrix, "probe_harmonization")
    attr(matrix, "probe_harmonization") <- NULL
  } else if (anyDuplicated(rownames(matrix))) {
    stop("Duplicated reference CpG names require harmonize = TRUE.", call. = FALSE)
  }
  finite <- is.finite(matrix)
  if (any(matrix[finite] < 0 | matrix[finite] > 1)) {
    stop("Reference methylation values must lie in [0, 1].", call. = FALSE)
  }
  structure(
    list(matrix = matrix, id = as.character(id), tissue = as.character(tissue),
         platform = unique(as.character(platform)), metadata = metadata,
         probe_harmonization = harmonization),
    class = "MethReference"
  )
}

#' Check compatibility between input and reference
#'
#' @param input Methylation input or beta matrix.
#' @param reference `MethReference` object.
#' @param min_probes Minimum common probes.
#' @param min_retention Minimum fraction of reference probes retained.
#' @return A `MethCompatibility` record.
#' @examples
#' A <- matrix(runif(120), nrow = 60, ncol = 2,
#'             dimnames = list(paste0("cg", seq_len(60)), c("A", "B")))
#' ref <- create_reference(A, id = "toy", tissue = "synthetic")
#' check_compatibility(A[, 1, drop = FALSE], ref, min_probes = 20)
#' @export
check_compatibility <- function(input, reference, min_probes = 50L, min_retention = 0.5) {
  min_probes <- as.integer(min_probes)
  if (length(min_probes) != 1L || is.na(min_probes) || min_probes < 1L) {
    stop("min_probes must be a positive integer.", call. = FALSE)
  }
  if (length(min_retention) != 1L || !is.finite(min_retention) ||
      min_retention < 0 || min_retention > 1) {
    stop("min_retention must lie in [0, 1].", call. = FALSE)
  }
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  if (!inherits(reference, "MethReference")) stop("reference must be a MethReference.", call. = FALSE)
  common <- intersect(rownames(reference$matrix), rownames(input$beta))
  retention <- length(common) / nrow(reference$matrix)
  platform_ok <- input$platform == "unknown" || "unknown" %in% reference$platform ||
    input$platform %in% reference$platform
  reasons <- character()
  if (length(common) < min_probes) reasons <- c(reasons, "too_few_common_probes")
  if (retention < min_retention) reasons <- c(reasons, "low_reference_probe_retention")
  if (!platform_ok) reasons <- c(reasons, "platform_not_declared_compatible")
  structure(list(
    compatible = !length(reasons), reasons = reasons, common_probes = common,
    n_common = length(common), retention = retention, platform_ok = platform_ok,
    input_platform = input$platform, reference_id = reference$id
  ), class = "MethCompatibility")
}
