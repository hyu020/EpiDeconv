#' Compute observation precision weights from sequencing read coverage
#'
#' Maps per-locus sequencing read depth \eqn{n_{ij}} (or user-supplied weights)
#' to non-negative precision weights \eqn{w_{ij}} together with a nominal
#' reference weight \eqn{w_{\mathrm{ref}}} for weighted Fisher information and
#' collinearity inflation (\eqn{\mathrm{CII}_{jc}^{(w)}}) diagnostics.
#'
#' @param coverage Numeric or integer feature-by-sample matrix of non-negative
#'   read depths (ignored when `weight_mode = "custom"`).
#' @param weight_mode Weighting rule: `"eb_var"` (empirical-Bayes Beta-Binomial
#'   inverse-variance weights \eqn{n / (1 + (n - 1)\phi)}, default for sequencing),
#'   `"capped_cov"` (\eqn{\min(n, n_{\mathrm{cap}})}), `"binary"` (\eqn{\mathbb{I}(n > 0)}),
#'   or `"custom"`.
#' @param phi Biological overdispersion parameter in `[0, 1)` for `"eb_var"`
#'   (default `0.03`).
#' @param cov_cap Positive depth cap for `"capped_cov"` (default `30`).
#' @param ref_depth Nominal reference read depth used to normalize
#'   \eqn{\mathrm{CII}_{jc}^{(w)}} under `"eb_var"` (default `30`).
#' @param custom_weights Optional feature-by-sample non-negative weight matrix
#'   when `weight_mode = "custom"`.
#' @param ref_weight Optional positive scalar nominal reference weight override.
#' @return A list containing `weights` (numeric matrix), `ref_weight` (positive
#'   scalar), and `weight_mode`.
#' @examples
#' cov_mat <- matrix(c(0, 2, 15, 40), nrow = 2,
#'                   dimnames = list(c("cg1", "cg2"), c("S1", "S2")))
#' compute_precision_weights(cov_mat, weight_mode = "eb_var")
#' @export
compute_precision_weights <- function(coverage = NULL,
                                      weight_mode = c("eb_var", "capped_cov", "binary", "custom"),
                                      phi = 0.03,
                                      cov_cap = 30,
                                      ref_depth = 30,
                                      custom_weights = NULL,
                                      ref_weight = NULL) {
  weight_mode <- match.arg(weight_mode)
  if (weight_mode == "custom") {
    if (is.null(custom_weights)) {
      stop("custom_weights must be supplied when weight_mode = 'custom'.", call. = FALSE)
    }
    W <- as.matrix(custom_weights)
    storage.mode(W) <- "double"
    if (any(!is.finite(W) | W < 0)) {
      stop("custom_weights must contain finite non-negative numbers.", call. = FALSE)
    }
    w_ref <- if (is.null(ref_weight)) 1.0 else as.numeric(ref_weight)
  } else {
    if (is.null(coverage)) {
      stop("coverage must be supplied unless weight_mode = 'custom'.", call. = FALSE)
    }
    C <- as.matrix(coverage)
    storage.mode(C) <- "double"
    if (any(is.infinite(C)) || any(C[!is.na(C)] < 0)) {
      stop("coverage must contain non-negative finite values (or NA for unobserved entries).", call. = FALSE)
    }
    C[is.na(C)] <- 0.0
    if (weight_mode == "binary") {
      W <- ifelse(C > 0, 1.0, 0.0)
      w_ref <- if (is.null(ref_weight)) 1.0 else as.numeric(ref_weight)
    } else if (weight_mode == "capped_cov") {
      if (length(cov_cap) != 1L || !is.finite(cov_cap) || cov_cap <= 0) {
        stop("cov_cap must be a positive finite scalar.", call. = FALSE)
      }
      W <- pmin(C, as.numeric(cov_cap))
      W[C <= 0] <- 0.0
      w_ref <- if (is.null(ref_weight)) as.numeric(cov_cap) else as.numeric(ref_weight)
    } else {
      if (length(phi) != 1L || !is.finite(phi) || phi < 0 || phi >= 1) {
        stop("phi must be a finite scalar in [0, 1).", call. = FALSE)
      }
      if (length(ref_depth) != 1L || !is.finite(ref_depth) || ref_depth <= 0) {
        stop("ref_depth must be a positive finite scalar.", call. = FALSE)
      }
      W <- matrix(0.0, nrow = nrow(C), ncol = ncol(C), dimnames = dimnames(C))
      pos <- C > 0
      W[pos] <- C[pos] / (1.0 + (C[pos] - 1.0) * phi)
      w_ref <- if (is.null(ref_weight)) {
        as.numeric(ref_depth) / (1.0 + (as.numeric(ref_depth) - 1.0) * phi)
      } else {
        as.numeric(ref_weight)
      }
    }
    dimnames(W) <- dimnames(C)
  }
  if (length(w_ref) != 1L || !is.finite(w_ref) || w_ref <= 0) {
    stop("ref_weight must be a positive finite scalar.", call. = FALSE)
  }
  list(
    weights = W,
    ref_weight = w_ref,
    weight_mode = weight_mode,
    phi = phi,
    cov_cap = cov_cap,
    ref_depth = ref_depth
  )
}

#' Construct a standardized sequencing methylation input object
#'
#' Converts paired methylated-read (`M_mat`) and total-coverage (`Cov_mat`)
#' matrices from bisulfite or enzymatic methylation sequencing (WGBS, RRBS,
#' EM-seq, or targeted cfDNA sequencing) into a `MethSeqInput` object carrying
#' observed methylation ratios (`NA` where `Cov_mat == 0`) and observation
#' precision weights.
#'
#' @param M_mat Numeric or integer feature-by-sample methylated read count matrix.
#' @param Cov_mat Numeric or integer feature-by-sample total read coverage matrix.
#' @param feature_ids Optional character vector of feature/CpG identifiers when
#'   `M_mat` has no row names.
#' @param sample_ids Optional character vector of sample identifiers when `M_mat`
#'   has no column names.
#' @param weight_mode Precision weighting rule passed to [compute_precision_weights()].
#' @param phi Overdispersion parameter for `"eb_var"` (default `0.03`).
#' @param cov_cap Depth cap for `"capped_cov"` (default `30`).
#' @param ref_depth Nominal reference depth for `"eb_var"` (default `30`).
#' @param custom_weights Optional custom weight matrix when `weight_mode = "custom"`.
#' @param ref_weight Optional positive scalar nominal reference weight override.
#' @param metadata Optional sample metadata `data.frame` indexed by sample ID.
#' @return An object of class `c("MethSeqInput", "MethArrayInput")`.
#' @examples
#' M <- matrix(c(0, 1, 12, 3), nrow = 2,
#'             dimnames = list(c("cg00000001", "cg00000002"), c("S1", "S2")))
#' C <- matrix(c(0, 2, 15, 30), nrow = 2, dimnames = dimnames(M))
#' seq_in <- as_meth_seq_input(M, C, weight_mode = "eb_var")
#' seq_in$beta
#' @export
as_meth_seq_input <- function(M_mat,
                              Cov_mat,
                              feature_ids = NULL,
                              sample_ids = NULL,
                              weight_mode = c("eb_var", "capped_cov", "binary", "custom"),
                              phi = 0.03,
                              cov_cap = 30,
                              ref_depth = 30,
                              custom_weights = NULL,
                              ref_weight = NULL,
                              metadata = NULL) {
  weight_mode <- match.arg(weight_mode)
  M <- as.matrix(M_mat)
  C <- as.matrix(Cov_mat)
  storage.mode(M) <- "double"
  storage.mode(C) <- "double"
  if (!identical(dim(M), dim(C))) {
    stop("M_mat and Cov_mat must have identical dimensions.", call. = FALSE)
  }
  if (!is.null(feature_ids)) {
    if (length(feature_ids) != nrow(M)) stop("feature_ids length must match nrow(M_mat).", call. = FALSE)
    rownames(M) <- rownames(C) <- as.character(feature_ids)
  } else if (is.null(rownames(M)) && !is.null(rownames(C))) {
    rownames(M) <- rownames(C)
  } else if (!is.null(rownames(M)) && is.null(rownames(C))) {
    rownames(C) <- rownames(M)
  }
  if (!is.null(sample_ids)) {
    if (length(sample_ids) != ncol(M)) stop("sample_ids length must match ncol(M_mat).", call. = FALSE)
    colnames(M) <- colnames(C) <- as.character(sample_ids)
  } else if (is.null(colnames(M)) && !is.null(colnames(C))) {
    colnames(M) <- colnames(C)
  } else if (!is.null(colnames(M)) && is.null(colnames(C))) {
    colnames(C) <- colnames(M)
  }
  if (is.null(rownames(M)) || anyNA(rownames(M)) || any(rownames(M) == "") || anyDuplicated(rownames(M))) {
    stop("Feature row names must be non-empty and unique.", call. = FALSE)
  }
  if (is.null(colnames(M)) || anyNA(colnames(M)) || any(colnames(M) == "") || anyDuplicated(colnames(M))) {
    stop("Sample column names must be non-empty and unique.", call. = FALSE)
  }
  if (!identical(rownames(M), rownames(C)) || !identical(colnames(M), colnames(C))) {
    stop("M_mat and Cov_mat must have identical row and column names.", call. = FALSE)
  }
  if (any(is.infinite(M)) || any(is.infinite(C))) {
    stop("M_mat and Cov_mat must not contain Inf/-Inf.", call. = FALSE)
  }
  na_pair <- is.na(M) | is.na(C)
  M[na_pair] <- 0.0
  C[na_pair] <- 0.0
  if (any(M < 0) || any(C < 0)) {
    stop("M_mat and Cov_mat must be non-negative.", call. = FALSE)
  }
  if (any(M > C + 1e-12)) {
    stop("Methylated counts M_mat cannot exceed total coverage Cov_mat.", call. = FALSE)
  }
  M <- pmin(M, C)

  beta <- matrix(NA_real_, nrow = nrow(M), ncol = ncol(M), dimnames = dimnames(M))
  pos <- C > 0
  beta[pos] <- M[pos] / C[pos]

  if (!is.null(custom_weights)) {
    custom_weights <- as.matrix(custom_weights)
    if (!identical(dim(custom_weights), dim(C))) {
      stop("custom_weights must match the dimensions of Cov_mat.", call. = FALSE)
    }
    dimnames(custom_weights) <- dimnames(C)
    custom_weights[!pos] <- 0.0
  }

  w_info <- compute_precision_weights(
    coverage = C,
    weight_mode = weight_mode,
    phi = phi,
    cov_cap = cov_cap,
    ref_depth = ref_depth,
    custom_weights = custom_weights,
    ref_weight = ref_weight
  )

  if (!is.null(metadata)) {
    if (!is.data.frame(metadata)) stop("metadata must be a data.frame.", call. = FALSE)
    if (is.null(rownames(metadata)) || !all(colnames(beta) %in% rownames(metadata))) {
      stop("metadata row names must contain every sample name.", call. = FALSE)
    }
    metadata <- metadata[colnames(beta), , drop = FALSE]
  }

  harmonization <- list(
    applied = FALSE,
    input_probes = nrow(beta),
    normalized_ids = 0L,
    collapsed_probes = 0L,
    output_probes = nrow(beta)
  )

  structure(
    list(
      beta = beta,
      methylated = M,
      coverage = C,
      weights = w_info$weights,
      ref_weight = w_info$ref_weight,
      weight_mode = w_info$weight_mode,
      weight_params = list(phi = phi, cov_cap = cov_cap, ref_depth = ref_depth),
      modality = "sequencing",
      platform = "sequencing",
      metadata = metadata,
      probe_harmonization = harmonization
    ),
    class = c("MethSeqInput", "MethArrayInput")
  )
}

#' Randomly extract target CpG loci from wgbstools binary .beta files
#'
#' Streams 2-byte unsigned `(methylated_count, total_coverage)` pairs at
#' specified 1-based genomic CpG indices without loading full 29.4M-CpG files
#' into memory, returning a ready-to-deconvolve `MethSeqInput` object.
#'
#' @param files Character vector of `.beta` file paths.
#' @param cpg_indices Integer vector of 1-based CpG indices into the `.beta`
#'   genome index.
#' @param feature_ids Optional character vector of feature/CpG names (defaults
#'   to `paste0("cpg_", cpg_indices)`).
#' @param sample_ids Optional character vector of sample names (defaults to
#'   cleaned file basenames).
#' @param weight_mode Precision weighting rule passed to [as_meth_seq_input()].
#' @param phi Overdispersion parameter for `"eb_var"` (default `0.03`).
#' @param cov_cap Depth cap for `"capped_cov"` (default `30`).
#' @param ref_depth Nominal reference depth for `"eb_var"` (default `30`).
#' @param metadata Optional sample metadata `data.frame`.
#' @return A `MethSeqInput` object.
#' @examples
#' tmp <- tempfile(fileext = ".beta")
#' writeBin(as.raw(c(3L, 10L, 0L, 0L, 180L, 200L)), tmp)
#' obj <- read_wgbstools_beta(tmp, cpg_indices = c(1L, 3L),
#'                            feature_ids = c("cg1", "cg3"), sample_ids = "S1")
#' unlink(tmp)
#' obj$coverage
#' @export
read_wgbstools_beta <- function(files,
                                cpg_indices,
                                feature_ids = NULL,
                                sample_ids = NULL,
                                weight_mode = c("eb_var", "capped_cov", "binary"),
                                phi = 0.03,
                                cov_cap = 30,
                                ref_depth = 30,
                                metadata = NULL) {
  weight_mode <- match.arg(weight_mode)
  if (!is.character(files) || !length(files) || anyNA(files)) {
    stop("files must be a non-empty character vector of file paths.", call. = FALSE)
  }
  if (!is.numeric(cpg_indices) || !length(cpg_indices) || any(!is.finite(cpg_indices))) {
    stop("cpg_indices must be a non-empty vector of positive 1-based integers.", call. = FALSE)
  }
  idx_int <- as.integer(cpg_indices)
  if (any(idx_int < 1L) || any(idx_int != cpg_indices)) {
    stop("cpg_indices must contain positive 1-based integers.", call. = FALSE)
  }
  if (is.null(feature_ids)) {
    feature_ids <- make.unique(paste0("cpg_", idx_int))
  }
  if (is.null(sample_ids)) {
    sample_ids <- make.unique(sub("\\.(hg38\\.|hg19\\.)?beta$", "", basename(files)))
  }
  raw <- cpp_read_wgbstools_beta_subset(files, idx_int)
  M <- raw$methylated
  C <- raw$coverage
  dimnames(M) <- dimnames(C) <- list(feature_ids, sample_ids)
  as_meth_seq_input(
    M_mat = M,
    Cov_mat = C,
    weight_mode = weight_mode,
    phi = phi,
    cov_cap = cov_cap,
    ref_depth = ref_depth,
    metadata = metadata
  )
}
