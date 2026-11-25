// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]
#include <RcppArmadillo.h>
#include <unordered_map>
#include <vector>
#include <cstdint>
#include <cmath>

namespace {
struct BitmaskKeyPCA {
  std::vector<uint64_t> words;
  bool operator==(const BitmaskKeyPCA& o) const { return words == o.words; }
};
struct BitmaskHashPCA {
  std::size_t operator()(const BitmaskKeyPCA& k) const noexcept {
    std::size_t h = k.words.size();
    for (uint64_t w : k.words) {
      w ^= w >> 33; w *= 0xff51afd7ed558ccdULL; w ^= w >> 33;
      h ^= static_cast<std::size_t>(w) + 0x9e3779b9 + (h << 6) + (h >> 2);
    }
    return h;
  }
};
arma::vec simplex_pca(const arma::vec& v) {
  arma::vec u = arma::sort(v, "descend");
  double cssv = 0; arma::uword rho = 0;
  for (arma::uword k = 0; k < u.n_elem; ++k) {
    cssv += u[k];
    if (u[k] - (cssv - 1.0) / (k + 1.0) > 0) rho = k;
  }
  const double theta = (arma::sum(u.head(rho + 1)) - 1) / (rho + 1.0);
  return arma::clamp(v - theta, 0.0, arma::datum::inf);
}
}

// Reference-only SVD and Gram matrix cached once per exact observed-bitmask.
// Each right-hand side and stopping rule is evaluated independently of group size.
// [[Rcpp::export]]
Rcpp::List cpp_pca_pgnnls_subspace_batch(
    const arma::mat& A, const arma::mat& B, const double var_thresh = 0.99,
    const bool sum_to_one = true, const bool group_masks = true,
    const int min_probes = 50, const double tol = 1e-8,
    const int max_iter = 2000, const int max_components = 0) {
  if (A.n_rows != B.n_rows || A.n_cols < 2 || A.n_rows == 0 || B.n_cols == 0 || !A.is_finite())
    Rcpp::stop("A and B must have matching rows and A must be finite with at least two columns.");
  if (!std::isfinite(var_thresh) || var_thresh <= 0 || var_thresh > 1)
    Rcpp::stop("variance threshold must lie in (0, 1].");
  if (!std::isfinite(tol) || tol <= 0 || max_iter < 1 || min_probes < 1 || max_components < 0)
    Rcpp::stop("Invalid solver controls; component count must be positive when supplied.");
  const arma::uword P = A.n_rows, K = A.n_cols, N = B.n_cols;
  arma::mat estimates(K, N, arma::fill::value(arma::datum::nan));
  arma::ivec n_obs(N, arma::fill::zeros), iterations(N, arma::fill::zeros), rank_used(N, arma::fill::zeros);
  arma::uvec converged(N, arma::fill::zeros);
  arma::vec pg(N, arma::fill::value(arma::datum::nan)), full_rmse = pg, sub_rmse = pg, orth_rmse = pg;
  std::vector<std::vector<arma::uword>> groups;
  std::vector<arma::uvec> rows;
  std::unordered_map<BitmaskKeyPCA, std::size_t, BitmaskHashPCA> cache;
  for (arma::uword j = 0; j < N; ++j) {
    BitmaskKeyPCA key{std::vector<uint64_t>((P + 63) / 64, 0ULL)};
    std::vector<arma::uword> obs;
    for (arma::uword i = 0; i < P; ++i) {
      const double v = B(i, j);
      if (std::isfinite(v) && v >= 0 && v <= 1) {
        key.words[i >> 6] |= 1ULL << (i & 63); obs.push_back(i);
      }
    }
    n_obs[j] = obs.size();
    if (n_obs[j] < min_probes) continue;
    auto it = cache.find(key);
    if (group_masks && it != cache.end()) groups[it->second].push_back(j);
    else {
      if (group_masks) cache.emplace(std::move(key), groups.size());
      groups.push_back({j}); rows.push_back(arma::conv_to<arma::uvec>::from(obs));
    }
  }
  for (std::size_t g = 0; g < groups.size(); ++g) {
    Rcpp::checkUserInterrupt();
    const arma::mat Ag = A.rows(rows[g]);
    const arma::vec mu = arma::mean(Ag, 1);
    const arma::mat Ac = Ag.each_col() - mu;
    arma::mat U, V; arma::vec s;
    if (!arma::svd_econ(U, s, V, Ac, "left")) Rcpp::stop("Reference SVD failed.");
    const double total = arma::dot(s, s);
    if (total <= std::numeric_limits<double>::epsilon()) Rcpp::stop("Reference columns have zero variance.");
    arma::uword r_var = 1; double accum = s[0] * s[0];
    while (r_var < s.n_elem && accum / total < var_thresh) { accum += s[r_var] * s[r_var]; ++r_var; }
    arma::uword r = std::min(r_var, std::min<arma::uword>(K - 1, arma::accu(s > 1e-10)));
    if (max_components > 0) r = std::min<arma::uword>(r, max_components);
    r = std::max<arma::uword>(1, r);
    arma::mat basis = U.cols(0, r - 1);
    arma::mat Z;
    if (sum_to_one) Z = basis.t() * Ac;
    else {
      basis = arma::orth(arma::join_rows(mu, basis));
      Z = basis.t() * Ag;
    }
    const arma::mat Q = Z.t() * Z;
    arma::vec eig; arma::eig_sym(eig, Q);
    const double L = std::max(eig.max(), 1e-12);
    for (arma::uword j : groups[g]) {
      arma::vec bj(rows[g].n_elem);
      for (arma::uword i = 0; i < rows[g].n_elem; ++i) bj[i] = B(rows[g][i], j);
      const arma::vec target = sum_to_one ? arma::vec(basis.t() * (bj - mu)) : arma::vec(basis.t() * bj);
      const arma::vec rhs = Z.t() * target;
      arma::vec p(K, arma::fill::value(sum_to_one ? 1.0 / K : 0.0)), y = p;
      double t = 1;
      for (int it = 1; it <= max_iter; ++it) {
        const arma::vec candidate = y - (Q * y - rhs) / L;
        arma::vec pn = sum_to_one ? simplex_pca(candidate) : arma::clamp(candidate, 0.0, arma::datum::inf);
        const arma::vec step = pn - (Q * pn - rhs) / L;
        const arma::vec projected = sum_to_one ? simplex_pca(step) : arma::clamp(step, 0.0, arma::datum::inf);
        pg[j] = arma::norm(projected - pn, "inf"); iterations[j] = it;
        if (pg[j] <= tol * (1 + arma::norm(pn, "inf"))) { p = pn; converged[j] = 1; break; }
        const double tn = 0.5 * (1 + std::sqrt(1 + 4 * t * t));
        y = pn + (t - 1) / tn * (pn - p); p = pn; t = tn;
      }
      estimates.col(j) = p; rank_used[j] = r;
      const double full = arma::accu(arma::square(bj - Ag * p));
      const double sub = arma::accu(arma::square(target - Z * p));
      full_rmse[j] = std::sqrt(full / Ag.n_rows);
      sub_rmse[j] = std::sqrt(sub / target.n_elem);
      orth_rmse[j] = std::sqrt(std::max(0.0, full - sub) / Ag.n_rows);
    }
  }
  return Rcpp::List::create(Rcpp::Named("estimates") = estimates.t(),
    Rcpp::Named("n_obs") = n_obs, Rcpp::Named("n_unique_groups") = static_cast<int>(groups.size()),
    Rcpp::Named("converged") = converged, Rcpp::Named("iterations") = iterations,
    Rcpp::Named("projected_gradient") = pg, Rcpp::Named("rank_used") = rank_used,
    Rcpp::Named("full_rmse") = full_rmse, Rcpp::Named("subspace_rmse") = sub_rmse,
    Rcpp::Named("orthogonal_rmse") = orth_rmse);
}
