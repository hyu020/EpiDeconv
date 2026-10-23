.hmd_simplex <- function(v, mass) {
  if (mass == 0) return(rep(0, length(v)))
  if (length(v) == 1L) return(mass)
  # Translation invariance avoids cancellation for tiny positive parent masses.
  v <- v - max(v)
  u <- sort(v, decreasing = TRUE)
  cs <- cumsum(u)
  rho <- max(which(u - (cs - mass) / seq_along(u) > 0))
  pmax(v - (cs[rho] - mass) / rho, 0)
}

.hmd_parent <- function(X, y, groups, strategy) {
  G <- .hmd_group_matrix(groups)
  if (strategy == "child_cone") {
    z <- nnls::nnls(X, y)$x
    if (sum(z) > 0) z <- z / sum(z)
    return(as.vector(G %*% z))
  }
  parents <- rownames(G)
  P <- vapply(parents, function(g) rowMeans(X[, groups == g, drop = FALSE]), numeric(nrow(X)))
  between <- apply(P, 1L, stats::var)
  if (length(parents) == 1L) between <- rep(0, nrow(X))
  within <- Reduce(`+`, lapply(parents, function(g) {
    a <- X[, groups == g, drop = FALSE]
    if (ncol(a) == 1L) rep(0, nrow(a)) else apply(a, 1L, stats::var)
  })) / length(parents)
  center <- if (any(between > 0)) stats::median(between[between > 0]) else 0
  score <- between / (within + center * .05 + 1e-16)
  ix <- order(score, decreasing = TRUE)[seq_len(min(nrow(X), max(100L, floor(nrow(X) * .40))))]
  scale <- max(abs(c(P[ix, , drop = FALSE], y[ix])))
  if (scale <= 0) return(rep(0, length(parents)))
  if (ncol(P) == 1L) return(1)
  as.vector(cpp_pgnnls_batch(P[ix, , drop = FALSE] / scale,
                            matrix(y[ix] / scale, ncol = 1L), TRUE,
                            tol = 1e-10, max_iter = 10000L)$estimates)
}

.hmd_fixed_qp <- function(X, y, groups, parent, weights = NULL,
                           lambda = 0, tol = 1e-8, max_iter = 20000L,
                           solver = "auto") {
  G <- .hmd_group_matrix(groups)
  parent <- as.numeric(parent)
  zall <- rep(0, ncol(X))
  ridge <- max(lambda, 1e-10)
  activep <- which(parent > 0)
  if (!length(activep)) {
    return(list(estimate = zall, diagnostic = list(solver = "zero_parent",
      mass_error = 0, nonnegative_error = 0, KKT_relative = 0,
      ridge = ridge, iterations = 0L, status = "ZERO_MODELED_MASS")))
  }
  active <- which(colSums(G[activep, , drop = FALSE]) > 0)
  w <- sqrt(pmax(weights %||% rep(1, nrow(X)), 1e-12))
  Xw <- X * w
  DD <- crossprod(Xw)[active, active, drop = FALSE]
  dd <- as.vector(crossprod(Xw, y * w))[active]
  scale <- max(diag(DD))
  if (!is.finite(scale) || scale <= 0) scale <- 1
  D <- DD / scale + diag(ridge, length(active))
  d <- dd / scale
  Ga <- G[activep, active, drop = FALSE]
  project <- function(v) {
    for (k in seq_along(activep)) {
      ix <- which(Ga[k, ] > 0)
      v[ix] <- .hmd_simplex(v[ix], parent[activep[k]])
    }
    v
  }
  fit <- if (solver == "projected_gradient") NULL else tryCatch(
    quadprog::solve.QP(D, d, cbind(t(Ga), diag(length(active))),
                      c(parent[activep], rep(0, length(active))), meq = length(activep)),
    error = function(e) NULL)
  if (is.null(fit)) {
    z <- project(rep(0, length(active)))
    lip <- max(eigen(D, symmetric = TRUE, only.values = TRUE)$values)
    for (it in seq_len(max_iter)) {
      zn <- project(z - as.vector(D %*% z - d) / lip)
      change <- max(abs(zn - z))
      z <- zn
      if (change < min(tol * .001, 1e-11)) break
    }
    backend <- "projected_gradient_fallback"
    iterations <- it
  } else {
    z <- as.numeric(fit$solution)
    backend <- "quadprog_fixed_parent_global"
    iterations <- fit$iterations[[1L]]
  }
  lip <- max(rowSums(abs(D)))
  kkt <- max(abs(z - project(z - as.vector(D %*% z - d) / lip))) * lip
  zall[active] <- z
  mass_error <- max(abs(as.vector(G %*% zall) - parent))
  negative <- max(0, -min(zall))
  valid <- mass_error <= tol && negative <= tol && kkt <= 1e-6
  list(estimate = zall, diagnostic = list(solver = backend,
    mass_error = mass_error, nonnegative_error = negative, KKT_relative = kkt,
    ridge = ridge, iterations = iterations,
    status = if (valid) "VALID" else "NUMERICAL_UNCERTAINTY"))
}
