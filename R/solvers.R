#' Project a vector onto the probability simplex
#' @param x Numeric vector.
#' @param z Desired sum.
#' @return Non-negative vector summing to z.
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

.solve_pgnnls <- function(A, b, sum_to_one = TRUE, tol = 1e-9, max_iter = 5000L) {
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
  for (iter in seq_len(max_iter)) {
    grad <- as.vector(gram %*% y - rhs)
    candidate <- y - grad / lipschitz
    x_new <- if (sum_to_one) project_simplex(candidate) else pmax(candidate, 0)
    if (max(abs(x_new - x)) <= tol * (1 + max(abs(x)))) {
      x <- x_new
      converged <- TRUE
      break
    }
    t_new <- (1 + sqrt(1 + 4 * t_old^2)) / 2
    y <- x_new + ((t_old - 1) / t_new) * (x_new - x)
    x <- x_new
    t_old <- t_new
  }
  attr(x, "iterations") <- iter
  attr(x, "converged") <- converged
  x
}
