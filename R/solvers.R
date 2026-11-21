#' Project a vector onto the probability simplex
#'
#' @param x Numeric vector.
#' @param z Desired sum (default `1`).
#' @return Non-negative numeric vector summing to `z`.
#' @examples
#' project_simplex(c(-0.2, 0.5, 0.9))
#' @export
project_simplex <- function(x, z = 1) {
  if (!is.numeric(x) || !length(x) || any(!is.finite(x))) {
    stop("x must be a non-empty finite numeric vector.", call. = FALSE)
  }
  if (!is.finite(z) || z <= 0) stop("z must be positive.", call. = FALSE)
  u <- sort(x, decreasing = TRUE)
  cssv <- cumsum(u) - z
  rho_candidates <- which(u - cssv / seq_along(u) > 0)
  if (!length(rho_candidates)) return(rep(z / length(x), length(x)))
  rho <- max(rho_candidates)
  theta <- cssv[[rho]] / rho
  pmax(x - theta, 0)
}

.solve_ols <- function(A, b, sum_to_one = TRUE) {
  if (!sum_to_one) {
    return(tryCatch(as.vector(qr.solve(A, b)),
                    error = function(e) rep(NA_real_, ncol(A))))
  }
  gram <- crossprod(A)
  rhs <- as.vector(crossprod(A, b))
  k <- ncol(A)
  kkt <- rbind(cbind(gram, rep(1, k)), c(rep(1, k), 0))
  solution <- tryCatch(qr.solve(kkt, c(rhs, 1)),
                       error = function(e) rep(NA_real_, k + 1L))
  as.vector(solution[seq_len(k)])
}

.solve_ridge <- function(A, b, lambda = 1e-6, sum_to_one = TRUE) {
  if (length(lambda) != 1L || !is.finite(lambda) || lambda < 0) {
    stop("lambda must be one non-negative finite value.", call. = FALSE)
  }
  gram <- crossprod(A) + diag(lambda, ncol(A))
  rhs <- as.vector(crossprod(A, b))
  if (!sum_to_one) {
    return(tryCatch(as.vector(solve(gram, rhs)),
                    error = function(e) rep(NA_real_, ncol(A))))
  }
  k <- ncol(A)
  kkt <- rbind(cbind(gram, rep(1, k)), c(rep(1, k), 0))
  solution <- tryCatch(solve(kkt, c(rhs, 1)),
                       error = function(e) rep(NA_real_, k + 1L))
  as.vector(solution[seq_len(k)])
}

.solve_bvls <- function(A, b, sum_to_one = TRUE, lower = 0, upper = 1) {
  if (!requireNamespace("bvls", quietly = TRUE)) {
    stop("Method 'bvls' requires the suggested package 'bvls'.", call. = FALSE)
  }
  k <- ncol(A)
  lower <- rep_len(as.numeric(lower), k)
  upper <- rep_len(as.numeric(upper), k)
  if (any(!is.finite(lower)) || any(!is.finite(upper)) || any(lower > upper)) {
    stop("lower and upper must define finite valid coefficient bounds.", call. = FALSE)
  }
  fit <- bvls::bvls(A, b, bl = lower, bu = upper)
  x <- as.numeric(stats::coef(fit))
  if (sum_to_one) x <- project_simplex(x)
  attr(x, "converged") <- all(is.finite(x))
  x
}

.solve_glmnet <- function(A, b, alpha, sum_to_one = TRUE, lambda = NULL,
                          nfolds = 5L) {
  if (!requireNamespace("glmnet", quietly = TRUE)) {
    stop("Methods 'lasso' and 'elastic_net' require the suggested package 'glmnet'.",
         call. = FALSE)
  }
  if (length(alpha) != 1L || !is.finite(alpha) || alpha < 0 || alpha > 1) {
    stop("alpha must be one finite value in [0, 1].", call. = FALSE)
  }
  if (!is.null(lambda)) {
    if (length(lambda) != 1L || !is.finite(lambda) || lambda < 0) {
      stop("lambda must be NULL or one non-negative finite value.", call. = FALSE)
    }
    fit <- glmnet::glmnet(
      x = A, y = b, alpha = alpha, lambda = lambda, intercept = FALSE,
      standardize = FALSE, lower.limits = 0
    )
    x <- as.numeric(stats::coef(fit, s = lambda))[-1L]
  } else {
    nfolds <- as.integer(nfolds)
    if (length(nfolds) != 1L || is.na(nfolds) || nfolds < 3L) {
      stop("nfolds must be an integer of at least 3.", call. = FALSE)
    }
    nfolds <- min(nfolds, nrow(A))
    if (!is.null(rownames(A)) && !anyNA(rownames(A)) && !anyDuplicated(rownames(A))) {
      ord <- order(rownames(A))
      foldid <- integer(nrow(A))
      foldid[ord] <- ((seq_len(nrow(A)) - 1L) %% nfolds) + 1L
    } else {
      foldid <- ((seq_len(nrow(A)) - 1L) %% nfolds) + 1L
    }
    fit <- glmnet::cv.glmnet(
      x = A, y = b, alpha = alpha, foldid = foldid, intercept = FALSE,
      standardize = FALSE, lower.limits = 0
    )
    x <- as.numeric(stats::coef(fit, s = "lambda.min"))[-1L]
  }
  x <- pmax(x, 0)
  if (sum_to_one) x <- project_simplex(x)
  attr(x, "converged") <- all(is.finite(x))
  x
}

.solve_pgnnls <- function(A, b, sum_to_one = TRUE, tol = 1e-8, max_iter = 5000L) {
  max_iter <- as.integer(max_iter)
  if (length(max_iter) != 1L || is.na(max_iter) || max_iter < 1L) {
    stop("max_iter must be a positive integer.", call. = FALSE)
  }
  if (length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("tol must be a positive finite value.", call. = FALSE)
  }
  k <- ncol(A)
  gram <- crossprod(A)
  rhs <- crossprod(A, b)
  eig <- eigen(gram, symmetric = TRUE, only.values = TRUE)$values
  lipschitz <- max(eig, 1e-12)
  x <- rep(if (sum_to_one) 1 / k else 0, k)
  y <- x
  t_old <- 1
  converged <- FALSE
  iterations <- max_iter
  projected_gradient <- Inf
  for (iter in seq_len(max_iter)) {
    grad <- as.vector(gram %*% y - rhs)
    candidate <- y - grad / lipschitz
    x_new <- if (sum_to_one) project_simplex(candidate) else pmax(candidate, 0)
    grad_new <- as.vector(gram %*% x_new - rhs)
    stationary_step <- if (sum_to_one) {
      project_simplex(x_new - grad_new / lipschitz)
    } else {
      pmax(x_new - grad_new / lipschitz, 0)
    }
    projected_gradient <- max(abs(stationary_step - x_new))
    scale <- 1 + max(abs(x_new))
    if (projected_gradient <= tol * scale) {
      x <- x_new
      converged <- TRUE
      iterations <- iter
      break
    }
    t_new <- (1 + sqrt(1 + 4 * t_old^2)) / 2
    y <- x_new + ((t_old - 1) / t_new) * (x_new - x)
    x <- x_new
    t_old <- t_new
  }
  attr(x, "converged") <- converged
  attr(x, "iterations") <- iterations
  attr(x, "projected_gradient") <- projected_gradient
  x
}
