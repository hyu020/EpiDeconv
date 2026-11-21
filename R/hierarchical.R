#' Two-stage hierarchical compartment deconvolution
#'
#' Reconstructs a conditional compartment profile after subtracting broad
#' non-target reference contributions, then estimates subtype fractions within
#' the target compartment.
#'
#' @param input Methylation input or beta matrix.
#' @param broad_reference `MethReference` whose columns include the target compartment.
#' @param fine_reference `MethReference` for subtypes within the target compartment.
#' @param compartment Column name in `broad_reference` to decompose.
#' @param method Solver passed to [deconvolve()].
#' @param min_compartment_fraction Compartment mass threshold below which fine
#'   subtypes are withheld as `NA`.
#' @param ... Additional arguments passed to [deconvolve()].
#' @return A `MethHierarchicalDeconvResult` containing Stage-1 broad estimates,
#'   Stage-2 conditional subtype estimates, and total sample fractions.
#' @examples
#' probes <- paste0("cg", seq_len(60))
#' sub_a <- runif(60, 0.2, 0.8); sub_b <- runif(60, 0.2, 0.8); tum <- runif(60, 0.1, 0.5)
#' names(sub_a) <- names(sub_b) <- names(tum) <- probes
#' imm <- 0.4 * sub_a + 0.6 * sub_b
#' broad <- create_reference(cbind(Tumour = tum, Immune = imm), "broad", "synthetic")
#' fine <- create_reference(cbind(Tcell = sub_a, Myeloid = sub_b), "fine", "synthetic")
#' beta <- matrix(0.5 * tum + 0.5 * imm, ncol = 1, dimnames = list(probes, "S1"))
#' fit_h <- hierarchical_deconvolution(
#'   beta, broad, fine, compartment = "Immune", min_probes = 30
#' )
#' fit_h$total_sample_fractions
#' @export
hierarchical_deconvolution <- function(input, broad_reference, fine_reference,
                                       compartment = "Immune", method = "pgnnls",
                                       min_compartment_fraction = 0.05, ...) {
  if (!inherits(broad_reference, "MethReference") ||
      !inherits(fine_reference, "MethReference")) {
    stop("broad_reference and fine_reference must be MethReference objects.", call. = FALSE)
  }
  if (!is.finite(min_compartment_fraction) || min_compartment_fraction < 0 ||
      min_compartment_fraction >= 1) {
    stop("min_compartment_fraction must lie in [0, 1).", call. = FALSE)
  }
  if (!inherits(input, "MethArrayInput")) input <- read_methylation(input)
  if (!compartment %in% colnames(broad_reference$matrix)) {
    stop("compartment is not present in broad_reference: ", compartment, call. = FALSE)
  }
  stage1 <- deconvolve(input, broad_reference, method = method, sum_to_one = TRUE, ...)
  other_cells <- setdiff(colnames(broad_reference$matrix), compartment)
  probes <- Reduce(intersect, list(rownames(input$beta),
                                   rownames(broad_reference$matrix),
                                   rownames(fine_reference$matrix)))
  min_probes_used <- list(...)$min_probes %||% 50L
  if (length(probes) < min_probes_used) {
    stop("Too few common probes across input, broad_reference, and fine_reference.", call. = FALSE)
  }
  compartment_mass <- stage1$estimates[compartment, ]
  valid <- is.finite(compartment_mass) & compartment_mass >= min_compartment_fraction
  conditional_beta <- matrix(NA_real_, nrow = length(probes), ncol = ncol(input$beta),
                             dimnames = list(probes, colnames(input$beta)))
  if (any(valid)) {
    subtracted <- broad_reference$matrix[probes, other_cells, drop = FALSE] %*%
      stage1$estimates[other_cells, valid, drop = FALSE]
    raw <- sweep(input$beta[probes, valid, drop = FALSE] - subtracted,
                 2L, compartment_mass[valid], `/`)
    conditional_beta[, valid] <- pmin(pmax(raw, 0), 1)
  }
  fine_sub <- create_reference(fine_reference$matrix[probes, , drop = FALSE],
                               paste0(fine_reference$id, "_conditional"),
                               fine_reference$tissue, fine_reference$platform,
                               harmonize = FALSE)
  conditional_estimates <- matrix(NA_real_, nrow = ncol(fine_sub$matrix), ncol = ncol(input$beta),
                                  dimnames = list(colnames(fine_sub$matrix), colnames(input$beta)))
  stage2 <- NULL
  if (any(valid)) {
    stage2_input <- read_methylation(conditional_beta[, valid, drop = FALSE],
                                     platform = input$platform, harmonize = FALSE)
    stage2 <- deconvolve(stage2_input, fine_sub, method = method, sum_to_one = TRUE, ...)
    conditional_estimates[, valid] <- stage2$estimates
  }
  total <- sweep(conditional_estimates, 2L, compartment_mass, `*`)
  structure(list(
    stage1 = stage1,
    stage2_conditional = list(estimates = conditional_estimates, fit = stage2),
    total_sample_fractions = total,
    compartment = compartment,
    withheld_samples = colnames(input$beta)[!valid]
  ), class = "MethHierarchicalDeconvResult")
}
