#' Two-stage hierarchical tumour deconvolution
#'
#' This conditional-beta workflow is distinct from [deconvolve_hmd()], which
#' solves a global quadratic program conditional on fixed parent masses.
#' @param input Methylation input.
#' @param broad_reference Reference whose columns include tumour and a target non-tumour compartment.
#' @param fine_reference Reference for conditional subtypes within the target compartment.
#' @param compartment Name of the broad non-tumour compartment.
#' @param method Solver method.
#' @param min_compartment Minimum broad fraction required for conditional fitting.
#' @param clip Clip reconstructed conditional beta values to [0, 1].
#' @param ... Passed to deconvolve.
#' @return Hierarchical result.
#' @export
hierarchical_deconvolution <- function(input, broad_reference, fine_reference,
                                       compartment = "Immune", method = "pgnnls",
                                       min_compartment = 1e-4, clip = TRUE, ...) {
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  if (!inherits(broad_reference, "MethReference") ||
      !inherits(fine_reference, "MethReference")) {
    stop("broad_reference and fine_reference must be MethReference objects.", call. = FALSE)
  }
  if (length(min_compartment) != 1L || !is.finite(min_compartment) ||
      min_compartment <= 0 || min_compartment >= 1) {
    stop("min_compartment must lie in (0, 1).", call. = FALSE)
  }
  stage1 <- deconvolve(input, broad_reference, method = method, ...)
  if (!compartment %in% rownames(stage1$estimates)) {
    stop("compartment is not present in the broad reference.", call. = FALSE)
  }
  other <- setdiff(colnames(broad_reference$matrix), compartment)
  if (!length(other)) stop("The broad reference needs at least one non-target compartment.", call. = FALSE)
  probes <- Reduce(intersect, list(
    rownames(input$beta), rownames(broad_reference$matrix), rownames(fine_reference$matrix)
  ))
  broad_matrix <- broad_reference$matrix[probes, , drop = FALSE]
  fine_matrix <- fine_reference$matrix[probes, , drop = FALSE]
  complete <- rowSums(is.finite(broad_matrix)) == ncol(broad_matrix) &
    rowSums(is.finite(fine_matrix)) == ncol(fine_matrix)
  probes <- probes[complete]
  dots <- list(...)
  min_probes <- as.integer(dots$min_probes %||% 50L)
  if (length(probes) < min_probes) {
    stop("Too few probes shared by input, broad reference and fine reference.", call. = FALSE)
  }
  samples <- intersect(colnames(input$beta), colnames(stage1$estimates))
  broad_fraction <- as.numeric(stage1$estimates[compartment, samples, drop = TRUE])
  names(broad_fraction) <- samples
  valid <- is.finite(broad_fraction) & broad_fraction >= min_compartment
  if (!any(valid)) {
    stop("No sample has a sufficiently large target compartment for conditional fitting.",
         call. = FALSE)
  }
  valid_samples <- samples[valid]
  observed <- input$beta[probes, valid_samples, drop = FALSE]
  non_target <- broad_reference$matrix[probes, other, drop = FALSE] %*%
    stage1$estimates[other, valid_samples, drop = FALSE]
  conditional_beta <- sweep(observed - non_target, 2L,
                            broad_fraction[valid_samples], `/`)
  if (clip) conditional_beta <- pmin(pmax(conditional_beta, 0), 1)
  conditional_input <- read_methylation(
    conditional_beta, platform = input$platform, metadata = if (is.null(input$metadata)) NULL else
      input$metadata[valid_samples, , drop = FALSE]
  )
  stage2 <- deconvolve(conditional_input, fine_reference, method = method, ...)
  total <- sweep(stage2$estimates, 2L, broad_fraction[valid_samples], `*`)
  structure(list(
    stage1 = stage1,
    stage2_conditional = stage2,
    total_sample_fractions = total,
    conditional_input = conditional_input,
    excluded_samples = setdiff(samples, valid_samples),
    compartment = compartment,
    method = method
  ), class = "HierarchicalMethDeconvResult")
}
