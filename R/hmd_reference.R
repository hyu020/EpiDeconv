.hmd_groups <- function(groups, cells) {
  if (is.null(groups) || !is.character(groups) || is.null(names(groups)) ||
      anyNA(groups) || any(!nzchar(groups)) || anyNA(names(groups)) ||
      anyDuplicated(names(groups)) || !setequal(names(groups), cells)) {
    stop("groups must be a named character vector mapping every reference cell to one parent.", call. = FALSE)
  }
  groups[cells]
}

.hmd_group_matrix <- function(groups) {
  parents <- unique(unname(groups))
  out <- outer(parents, unname(groups), `==`) * 1
  dimnames(out) <- list(parents, names(groups))
  out
}

#' Create a hierarchical methylation reference
#'
#' Adds an explicit disjoint child-to-parent mapping without changing the
#' underlying methylation reference. Each child belongs to exactly one parent.
#' @param reference A MethReference from [create_reference()].
#' @param groups Named character vector: names are reference cell types and
#'   values are parent names. Its order need not match reference columns.
#' @param reporting_calibration Optional object from [calibrate_hmd_reporting()].
#' @param metadata Additional reference metadata, supplied as a list.
#' @return A MethHierarchicalReference inheriting from MethReference.
#' @export
create_hierarchical_reference <- function(reference, groups,
                                          reporting_calibration = NULL,
                                          metadata = list()) {
  if (!inherits(reference, "MethReference")) {
    stop("reference must be a MethReference.", call. = FALSE)
  }
  if (!is.list(metadata)) stop("metadata must be a list.", call. = FALSE)
  reference$groups <- .hmd_groups(groups, colnames(reference$matrix))
  if (!is.null(reporting_calibration) &&
      !inherits(reporting_calibration, "HMDReportingCalibration")) {
    stop("reporting_calibration must come from calibrate_hmd_reporting().", call. = FALSE)
  }
  reference$reporting_calibration <- reporting_calibration
  reference$metadata <- utils::modifyList(reference$metadata, metadata)
  class(reference) <- c("MethHierarchicalReference", "MethReference")
  reference
}

.hmd_context <- function(reference, groups, platform, specimen, denominator, settings) {
  list(reference_id = reference$id, reference_matrix = reference$matrix,
       groups = groups, platform = platform, specimen = specimen,
       denominator = denominator, settings = settings,
       preprocessing = reference$metadata$preprocessing %||% "unspecified")
}

.hmd_weights <- function(weights, reference, probes, samples) {
  if (is.null(weights)) return(NULL)
  if (!is.numeric(weights) || any(!is.finite(weights)) || any(weights < 0)) {
    stop("weights must be finite non-negative numeric values.", call. = FALSE)
  }
  if (is.matrix(weights)) {
    if (is.null(rownames(weights))) {
      if (nrow(weights) != nrow(reference$matrix)) stop("Unnamed weights need one row per reference probe.", call. = FALSE)
      rownames(weights) <- rownames(reference$matrix)
    }
    if (is.null(colnames(weights))) {
      if (ncol(weights) != length(samples)) stop("weights need one column per sample.", call. = FALSE)
      colnames(weights) <- samples
    }
    if (!all(probes %in% rownames(weights)) || !all(samples %in% colnames(weights)) ||
        anyDuplicated(rownames(weights)) || anyDuplicated(colnames(weights))) {
      stop("Weight matrix names must cover fitted probes and samples uniquely.", call. = FALSE)
    }
    return(weights[probes, samples, drop = FALSE])
  }
  if (is.null(names(weights))) {
    if (length(weights) != nrow(reference$matrix)) stop("Unnamed weights need one value per reference probe.", call. = FALSE)
    names(weights) <- rownames(reference$matrix)
  }
  if (anyDuplicated(names(weights)) || !all(probes %in% names(weights))) {
    stop("Weight names must uniquely cover fitted probes.", call. = FALSE)
  }
  weights[probes]
}
