#' Simulate methylation mixtures from a reference
#' @param reference MethReference.
#' @param proportions Cell-type-by-sample matrix.
#' @param noise_sd Gaussian noise standard deviation.
#' @param seed Random seed.
#' @return MethArrayInput with truth attribute.
#' @export
simulate_mixtures <- function(reference, proportions, noise_sd = 0, seed = 1L) {
  if (!inherits(reference, "MethReference")) stop("reference must be a MethReference.", call. = FALSE)
  proportions <- as.matrix(proportions)
  if (!identical(rownames(proportions), colnames(reference$matrix))) {
    stop("proportion rows must exactly match reference cell types.", call. = FALSE)
  }
  if (any(!is.finite(proportions)) || any(proportions < 0) ||
      any(abs(colSums(proportions) - 1) > 1e-8)) {
    stop("Each proportion column must be non-negative and sum to one.", call. = FALSE)
  }
  if (length(noise_sd) != 1L || !is.finite(noise_sd) || noise_sd < 0) {
    stop("noise_sd must be one non-negative finite value.", call. = FALSE)
  }
  seed <- as.integer(seed)
  if (length(seed) != 1L || is.na(seed)) stop("seed must be one integer.", call. = FALSE)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)
  beta <- reference$matrix %*% proportions
  if (noise_sd > 0) beta <- beta + matrix(stats::rnorm(length(beta), sd = noise_sd), nrow(beta))
  beta <- pmin(pmax(beta, 0), 1)
  rownames(beta) <- rownames(reference$matrix)
  colnames(beta) <- colnames(proportions)
  ans <- read_methylation(beta, platform = reference$platform[[1L]] %||% "unknown")
  attr(ans, "truth") <- proportions
  ans
}

#' Benchmark estimated against known fractions
#' @param estimate MethDeconvResult or numeric matrix.
#' @param truth Cell-type-by-sample truth matrix.
#' @return Per-cell and overall metrics.
#' @export
benchmark_deconvolution <- function(estimate, truth) {
  if (inherits(estimate, "MethDeconvResult")) estimate <- estimate$estimates
  estimate <- as.matrix(estimate)
  truth <- as.matrix(truth)
  cells <- intersect(rownames(estimate), rownames(truth))
  samples <- intersect(colnames(estimate), colnames(truth))
  if (!length(cells) || !length(samples)) stop("No common cells or samples.", call. = FALSE)
  e <- estimate[cells, samples, drop = FALSE]
  t <- truth[cells, samples, drop = FALSE]
  per_cell <- do.call(rbind, lapply(cells, function(cell) {
    ok <- is.finite(e[cell, ]) & is.finite(t[cell, ])
    err <- e[cell, ok] - t[cell, ok]
    if (!length(err)) {
      return(data.frame(
        cell_type = cell, n = 0L, mae = NA_real_, rmse = NA_real_,
        bias = NA_real_, pearson = NA_real_, spearman = NA_real_
      ))
    }
    data.frame(
      cell_type = cell,
      n = sum(ok),
      mae = mean(abs(err)),
      rmse = sqrt(mean(err^2)),
      bias = mean(err),
      pearson = if (sum(ok) >= 3L) stats::cor(e[cell, ok], t[cell, ok]) else NA_real_,
      spearman = if (sum(ok) >= 3L) stats::cor(e[cell, ok], t[cell, ok], method = "spearman") else NA_real_
    )
  }))
  list(
    per_cell = per_cell,
    macro_mae = mean(per_cell$mae, na.rm = TRUE),
    macro_rmse = mean(per_cell$rmse, na.rm = TRUE),
    overall_mae = mean(abs(e - t), na.rm = TRUE),
    overall_rmse = sqrt(mean((e - t)^2, na.rm = TRUE))
  )
}
