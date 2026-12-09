#' Validate and standardize methylation input
#'
#' @param x A CpG-by-sample numeric matrix or a supported Bioconductor object.
#' @param platform Optional platform label.
#' @param metadata Optional sample metadata data frame.
#' @param harmonize Normalize EPIC v2 suffixes and collapse duplicate probe IDs.
#' @param duplicate_strategy Strategy used when normalized probe IDs are duplicated.
#' @return A standardized methylation input object.
#' @examples
#' beta <- matrix(c(0.1, 0.8, 0.2, 0.7), nrow = 2,
#'                dimnames = list(c("cg00000001", "cg00000002"),
#'                                c("sample_1", "sample_2")))
#' read_methylation(beta, platform = "unknown")
#' @export
read_methylation <- function(x, platform = NULL, metadata = NULL,
                             harmonize = TRUE,
                             duplicate_strategy = c("mean", "median")) {
  duplicate_strategy <- match.arg(duplicate_strategy)
  if (!is.logical(harmonize) || length(harmonize) != 1L || is.na(harmonize)) {
    stop("harmonize must be TRUE or FALSE.", call. = FALSE)
  }
  beta <- as_beta_matrix(x)
  if (is.null(rownames(beta)) || anyNA(rownames(beta)) || any(rownames(beta) == "")) {
    stop("The beta matrix must have non-empty CpG row names.", call. = FALSE)
  }
  if (is.null(colnames(beta)) || anyNA(colnames(beta)) || any(colnames(beta) == "")) {
    stop("The beta matrix must have non-empty sample column names.", call. = FALSE)
  }
  if (anyDuplicated(colnames(beta))) {
    stop("Sample names must be unique.", call. = FALSE)
  }
  if (is.null(platform)) platform <- detect_platform(beta)
  platform <- match.arg(platform, c("450K", "EPICv1", "EPICv2", "sequencing", "unknown"))
  harmonization <- list(
    applied = FALSE, input_probes = nrow(beta), normalized_ids = 0L,
    collapsed_probes = 0L, output_probes = nrow(beta)
  )
  if (harmonize) {
    beta <- harmonize_probes(beta, strategy = duplicate_strategy, normalize_ids = TRUE)
    harmonization <- attr(beta, "probe_harmonization") %||% harmonization
    attr(beta, "probe_harmonization") <- NULL
  } else if (anyDuplicated(rownames(beta))) {
    stop("Duplicated CpG row names require harmonize = TRUE.", call. = FALSE)
  }
  finite <- is.finite(beta)
  if (any(beta[finite] < 0 | beta[finite] > 1)) {
    stop("Finite beta values must lie in [0, 1].", call. = FALSE)
  }
  if (!is.null(metadata)) {
    if (!is.data.frame(metadata)) stop("metadata must be a data.frame.", call. = FALSE)
    if (is.null(rownames(metadata)) || !all(colnames(beta) %in% rownames(metadata))) {
      stop("metadata row names must contain every sample name.", call. = FALSE)
    }
    metadata <- metadata[colnames(beta), , drop = FALSE]
  }
  structure(
    list(beta = beta, platform = platform, metadata = metadata,
         probe_harmonization = harmonization),
    class = "MethArrayInput"
  )
}

#' Convert supported input to a beta matrix
#' @param x Input object.
#' @return Numeric matrix.
#' @export
as_beta_matrix <- function(x) {
  if (inherits(x, "MethArrayInput")) return(x$beta)
  if (inherits(x, "MethArrayPreprocess")) return(x$input$beta)
  if (is.data.frame(x)) x <- as.matrix(x)
  if (is.matrix(x)) {
    storage.mode(x) <- "double"
    return(x)
  }
  if (inherits(x, "SummarizedExperiment")) {
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      stop("SummarizedExperiment is required to read this object.", call. = FALSE)
    }
    assays <- SummarizedExperiment::assayNames(x)
    candidate <- intersect(c("Beta", "beta", "betas"), assays)
    if (!length(candidate)) stop("No beta assay was found.", call. = FALSE)
    return(as.matrix(SummarizedExperiment::assay(x, candidate[[1L]])))
  }
  if (inherits(x, c("MethylSet", "GenomicMethylSet", "GenomicRatioSet"))) {
    if (!requireNamespace("minfi", quietly = TRUE)) {
      stop("minfi is required to extract beta values from this object.", call. = FALSE)
    }
    return(as.matrix(minfi::getBeta(x)))
  }
  if (inherits(x, "RGChannelSet")) {
    stop("RGChannelSet input must first be processed with preprocess_idat().", call. = FALSE)
  }
  stop("Unsupported methylation input class: ", paste(class(x), collapse = "/"), call. = FALSE)
}

#' Normalize Illumina probe identifiers
#'
#' EPIC v2 manifests can append design suffixes such as `_TC21` to canonical
#' CpG identifiers. This function removes only that terminal suffix pattern.
#' @param ids Character vector of probe identifiers.
#' @return Normalized probe identifiers.
#' @export
normalize_probe_ids <- function(ids) {
  if (is.factor(ids)) ids <- as.character(ids)
  if (!is.character(ids) || anyNA(ids) || any(ids == "")) {
    stop("ids must be non-empty, non-missing character values.", call. = FALSE)
  }
  sub("_[A-Za-z]{2}[0-9]+$", "", ids, perl = TRUE)
}

#' Detect the likely Illumina methylation array platform
#' @param x Matrix or vector of probe identifiers.
#' @return One of 450K, EPICv1, EPICv2, or unknown.
#' @export
detect_platform <- function(x) {
  probes <- if (is.matrix(x) || is.data.frame(x)) rownames(x) else as.character(x)
  probes <- probes[!is.na(probes)]
  if (any(grepl("_[A-Za-z]{2}[0-9]+$", probes, perl = TRUE))) return("EPICv2")
  n <- length(unique(probes))
  if (n >= 900000L) return("EPICv2")
  if (n >= 700000L) return("EPICv1")
  if (n >= 400000L && n <= 550000L) return("450K")
  "unknown"
}

#' Harmonize duplicate probe identifiers
#' @param beta CpG-by-sample beta matrix.
#' @param strategy Duplicate collapsing strategy.
#' Detection P values rank technical detectability. They do not guarantee minimum
#' cross-platform methylation error in discordant replicate families. Report
#' replicate disagreement and compare mean/median sensitivity when appropriate.
#' @param detection_p Optional matrix matching beta.
#' @param normalize_ids Normalize terminal EPIC v2 suffixes before collapsing.
#' @return Matrix with unique probe row names.
#' @export
harmonize_probes <- function(beta,
                             strategy = c("mean", "median", "min", "best_detection"),
                             detection_p = NULL, normalize_ids = TRUE) {
  strategy <- match.arg(strategy)
  if (!is.logical(normalize_ids) || length(normalize_ids) != 1L || is.na(normalize_ids)) {
    stop("normalize_ids must be TRUE or FALSE.", call. = FALSE)
  }
  beta <- as_beta_matrix(beta)
  raw_ids <- rownames(beta)
  if (is.null(raw_ids) || anyNA(raw_ids) || any(raw_ids == "")) {
    stop("beta must have non-empty probe row names.", call. = FALSE)
  }
  if (is.null(colnames(beta)) || anyNA(colnames(beta)) || any(colnames(beta) == "")) {
    stop("beta must have non-empty sample column names.", call. = FALSE)
  }
  ids <- if (normalize_ids) normalize_probe_ids(raw_ids) else raw_ids
  if (!is.null(detection_p)) {
    detection_p <- as.matrix(detection_p)
    if (!identical(dim(detection_p), dim(beta)) ||
        !identical(rownames(detection_p), raw_ids) ||
        !identical(colnames(detection_p), colnames(beta))) {
      stop("detection_p dimensions and dimnames must exactly match beta.", call. = FALSE)
    }
  }
  normalized_n <- sum(ids != raw_ids)
  if (!anyDuplicated(ids)) {
    rownames(beta) <- ids
    attr(beta, "probe_harmonization") <- list(
      applied = normalized_n > 0L, input_probes = nrow(beta),
      normalized_ids = normalized_n, collapsed_probes = 0L,
      output_probes = nrow(beta)
    )
    return(beta)
  }
  groups <- split(seq_along(ids), factor(ids, levels = unique(ids)))
  collapse_one <- function(idx) {
    if (length(idx) == 1L) return(beta[idx, ])
    block <- beta[idx, , drop = FALSE]
    if (strategy == "mean") {
      value <- colMeans(block, na.rm = TRUE)
      value[is.nan(value)] <- NA_real_
      return(value)
    }
    if (strategy == "median") {
      value <- apply(block, 2L, stats::median, na.rm = TRUE)
      value[is.nan(value)] <- NA_real_
      return(value)
    }
    if (strategy == "min") {
      return(vapply(seq_len(ncol(block)), function(j) {
        value <- block[, j]
        value <- value[is.finite(value)]
        if (length(value)) min(value) else NA_real_
      }, numeric(1)))
    }
    if (is.null(detection_p)) {
      stop("best_detection requires a detection_p matrix matching beta.", call. = FALSE)
    }
    p <- detection_p[idx, , drop = FALSE]
    vapply(seq_len(ncol(block)), function(j) {
      ok <- which(is.finite(p[, j]) & is.finite(block[, j]))
      if (!length(ok)) return(NA_real_)
      block[ok[which.min(p[ok, j])], j]
    }, numeric(1))
  }
  out <- t(vapply(groups, collapse_one, numeric(ncol(beta))))
  colnames(out) <- colnames(beta)
  attr(out, "probe_harmonization") <- list(
    applied = TRUE, input_probes = nrow(beta), normalized_ids = normalized_n,
    collapsed_probes = nrow(beta) - nrow(out), output_probes = nrow(out)
  )
  out
}
