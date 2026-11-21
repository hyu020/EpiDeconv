#include <RcppArmadillo.h>

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]

arma::vec simplex_projection(const arma::vec& v) {
  arma::vec u = arma::sort(v, "descend");
  arma::vec cssv = arma::cumsum(u) - 1.0;
  int rho = -1;
  for (arma::uword i = 0; i < u.n_elem; ++i) {
    if (u(i) - cssv(i) / static_cast<double>(i + 1) > 0.0) rho = static_cast<int>(i);
  }
  if (rho < 0) return arma::vec(v.n_elem, arma::fill::value(1.0 / v.n_elem));
  const double theta = cssv(rho) / static_cast<double>(rho + 1);
  return arma::clamp(v - theta, 0.0, arma::datum::inf);
}

// [[Rcpp::export]]
Rcpp::List cpp_pgnnls_batch(const arma::mat& A, const arma::mat& B,
                            const bool sum_to_one = true,
                            const double tol = 1e-8,
                            const int max_iter = 5000) {
  if (A.n_rows != B.n_rows) Rcpp::stop("A and B must have the same number of rows.");
  if (A.n_cols < 1) Rcpp::stop("A must contain at least one reference column.");
  if (max_iter < 1) Rcpp::stop("max_iter must be a positive integer.");
  if (!std::isfinite(tol) || tol <= 0.0) Rcpp::stop("tol must be positive and finite.");
  const arma::uword k = A.n_cols;
  const arma::uword n = B.n_cols;
  arma::mat gram = A.t() * A;
  arma::mat rhs(A.n_cols, B.n_cols);
  for (arma::uword j = 0; j < B.n_cols; ++j) rhs.col(j) = A.t() * B.col(j);
  arma::vec eigval;
  arma::eig_sym(eigval, gram);
  const double lipschitz = std::max(eigval.max(), 1e-12);
  arma::mat X(k, n, arma::fill::zeros);
  if (sum_to_one) X.fill(1.0 / static_cast<double>(k));
  arma::mat Y = X;
  double t_old = 1.0;
  Rcpp::IntegerVector iterations(n, max_iter);
  Rcpp::LogicalVector converged(n, false);
  Rcpp::NumericVector projected_gradient(n, R_PosInf);

  for (int iter = 1; iter <= max_iter; ++iter) {
    arma::mat grad(Y.n_rows, Y.n_cols);
    for (arma::uword j = 0; j < Y.n_cols; ++j) grad.col(j) = gram * Y.col(j) - rhs.col(j);
    arma::mat candidate = Y - grad / lipschitz;
    arma::mat Xnew(k, n);
    for (arma::uword j = 0; j < n; ++j) {
      if (converged[j]) {
        Xnew.col(j) = X.col(j);
        continue;
      }
      Xnew.col(j) = sum_to_one ? simplex_projection(candidate.col(j))
                               : arma::clamp(candidate.col(j), 0.0, arma::datum::inf);
      const arma::vec grad_new = gram * Xnew.col(j) - rhs.col(j);
      const arma::vec stationary = sum_to_one
        ? simplex_projection(Xnew.col(j) - grad_new / lipschitz)
        : arma::clamp(Xnew.col(j) - grad_new / lipschitz,
                      0.0, arma::datum::inf);
      projected_gradient[j] = arma::abs(stationary - Xnew.col(j)).max();
      const double scale = 1.0 + arma::abs(Xnew.col(j)).max();
      if (projected_gradient[j] <= tol * scale) {
        converged[j] = true;
        iterations[j] = iter;
      }
    }
    const double t_new = (1.0 + std::sqrt(1.0 + 4.0 * t_old * t_old)) / 2.0;
    Y = Xnew + ((t_old - 1.0) / t_new) * (Xnew - X);
    X = Xnew;
    t_old = t_new;
    bool all_done = true;
    for (arma::uword j = 0; j < n; ++j) if (!converged[j]) { all_done = false; break; }
    if (all_done) break;
  }
  return Rcpp::List::create(
    Rcpp::Named("estimates") = X,
    Rcpp::Named("iterations") = iterations,
    Rcpp::Named("converged") = converged,
    Rcpp::Named("projected_gradient") = projected_gradient
  );
}
