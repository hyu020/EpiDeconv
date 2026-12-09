// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]
#include <RcppArmadillo.h>
#include <unordered_map>
#include <vector>
#include <cstdint>
#include <cmath>
#include <algorithm>

namespace {
struct BitmaskKeyPCA {
  std::vector<uint64_t> words;
  bool operator==(const BitmaskKeyPCA& o) const noexcept { return words == o.words; }
};
struct BitmaskHashPCA {
  std::size_t operator()(const BitmaskKeyPCA& k) const noexcept {
    std::size_t h = k.words.size();
    for (uint64_t w : k.words) {
      w ^= w >> 33; w *= 0xff51afd7ed558ccdULL; w ^= w >> 33;
      h ^= static_cast<std::size_t>(w) + 0x9e3779b9u + (h << 6) + (h >> 2);
    }
    return h;
  }
};
inline arma::vec simplex_pca(const arma::vec& v) {
  arma::vec u = arma::sort(v, "descend");
  double cssv = 0; arma::uword rho = 0;
  for (arma::uword k = 0; k < u.n_elem; ++k) {
    cssv += u[k];
    if (u[k] - (cssv - 1.0) / (k + 1.0) > 0) rho = k;
  }
  const double theta = (arma::sum(u.head(rho + 1)) - 1) / (rho + 1.0);
  return arma::clamp(v - theta, 0.0, arma::datum::inf);
}

inline void factor_pca_subspace(const arma::mat& Ag,
                                const arma::uword K,
                                const double var_thresh,
                                const bool sum_to_one,
                                const int max_components,
                                arma::vec& mu,
                                arma::mat& basis,
                                arma::mat& Z,
                                arma::mat& Q,
                                double& L,
                                arma::uword& r) {
  mu = arma::mean(Ag, 1);
  const arma::mat Ac = Ag.each_col() - mu;
  arma::mat U, V; arma::vec s;
  if (!arma::svd_econ(U, s, V, Ac, "left")) Rcpp::stop("Reference SVD failed.");
  const double total = arma::dot(s, s);
  if (total <= std::numeric_limits<double>::epsilon()) Rcpp::stop("Reference columns have zero variance.");
  arma::uword r_var = 1; double accum = s[0] * s[0];
  while (r_var < s.n_elem && accum / total < var_thresh) { accum += s[r_var] * s[r_var]; ++r_var; }
  r = std::min(r_var, std::min<arma::uword>(K - 1, arma::accu(s > 1e-10)));
  if (max_components > 0) r = std::min<arma::uword>(r, static_cast<arma::uword>(max_components));
  r = std::max<arma::uword>(1, r);
  basis = U.cols(0, r - 1);
  if (sum_to_one) Z = basis.t() * Ac;
  else {
    basis = arma::orth(arma::join_rows(mu, basis));
    Z = basis.t() * Ag;
  }
  Q = Z.t() * Z;
  arma::vec eig; arma::eig_sym(eig, Q);
  L = std::max(eig.max(), 1e-12);
}

inline void solve_pca_sample(const arma::mat& Ag,
                             const arma::vec& bj,
                             const arma::vec& mu,
                             const arma::mat& basis,
                             const arma::mat& Z,
                             const arma::mat& Q,
                             const double L,
                             const arma::uword K,
                             const arma::uword r,
                             const bool sum_to_one,
                             const double tol,
                             const int max_iter,
                             arma::vec& p_out,
                             int& iter_out,
                             arma::uword& conv_out,
                             double& pg_out,
                             int& rank_out,
                             double& full_rmse_out,
                             double& sub_rmse_out,
                             double& orth_rmse_out) {
  const arma::vec target = sum_to_one ? arma::vec(basis.t() * (bj - mu)) : arma::vec(basis.t() * bj);
  const arma::vec rhs = Z.t() * target;
  arma::vec p(K, arma::fill::value(sum_to_one ? 1.0 / K : 0.0)), y = p;
  double t = 1.0;
  conv_out = 0u;
  iter_out = 0;
  pg_out = arma::datum::nan;
  for (int it = 1; it <= max_iter; ++it) {
    const arma::vec candidate = y - (Q * y - rhs) / L;
    arma::vec pn = sum_to_one ? simplex_pca(candidate) : arma::clamp(candidate, 0.0, arma::datum::inf);
    const arma::vec step = pn - (Q * pn - rhs) / L;
    const arma::vec projected = sum_to_one ? simplex_pca(step) : arma::clamp(step, 0.0, arma::datum::inf);
    pg_out = arma::norm(projected - pn, "inf"); iter_out = it;
    if (pg_out <= tol * (1 + arma::norm(pn, "inf"))) { p = pn; conv_out = 1u; break; }
    const double tn = 0.5 * (1 + std::sqrt(1 + 4 * t * t));
    y = pn + (t - 1) / tn * (pn - p); p = pn; t = tn;
  }
  p_out = p;
  rank_out = static_cast<int>(r);
  const double full = arma::accu(arma::square(bj - Ag * p));
  const double sub = arma::accu(arma::square(target - Z * p));
  full_rmse_out = std::sqrt(full / Ag.n_rows);
  sub_rmse_out = std::sqrt(sub / target.n_elem);
  orth_rmse_out = std::sqrt(std::max(0.0, full - sub) / Ag.n_rows);
}
} // namespace

// Reference-only SVD and Gram matrix cached once per exact observed-bitmask when
// mask recurrence is high (|G| <= 0.5 N), or solved directly per sample under high entropy.
// [[Rcpp::export]]
Rcpp::List cpp_pca_pgnnls_subspace_batch(
    const arma::mat& A, const arma::mat& B, const double var_thresh = 0.99,
    const bool sum_to_one = true, const bool group_masks = true,
    const int min_probes = 50, const double tol = 1e-8,
    const int max_iter = 2000, const int max_components = 0,
    const bool adaptive_dispatch = false) {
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

  auto run_direct_from = [&](arma::uword start_j, int& elig_counter) {
    std::vector<arma::uword> obs_loc;
    obs_loc.reserve(P);
    arma::vec mu_l, p_l, bj_l;
    arma::mat basis_l, Z_l, Q_l;
    for (arma::uword j = start_j; j < N; ++j) {
      if ((j & 63u) == 0u) Rcpp::checkUserInterrupt();
      obs_loc.clear();
      const double* col_ptr = B.colptr(j);
      for (arma::uword i = 0; i < P; ++i) {
        const double v = col_ptr[i];
        if (std::isfinite(v)) obs_loc.push_back(i);
      }
      n_obs[j] = static_cast<int>(obs_loc.size());
      if (n_obs[j] < min_probes) continue;
      ++elig_counter;
      const arma::uvec ridx = arma::conv_to<arma::uvec>::from(obs_loc);
      const arma::mat Ag = A.rows(ridx);
      bj_l.set_size(ridx.n_elem);
      for (arma::uword i = 0; i < ridx.n_elem; ++i) bj_l[i] = col_ptr[ridx[i]];
      double L = 1.0; arma::uword r = 1;
      factor_pca_subspace(Ag, K, var_thresh, sum_to_one, max_components, mu_l, basis_l, Z_l, Q_l, L, r);
      int it_j = 0, rk_j = 0; arma::uword cv_j = 0; double pg_j = 0, fr_j = 0, sr_j = 0, or_j = 0;
      solve_pca_sample(Ag, bj_l, mu_l, basis_l, Z_l, Q_l, L, K, r, sum_to_one, tol, max_iter,
                       p_l, it_j, cv_j, pg_j, rk_j, fr_j, sr_j, or_j);
      estimates.col(j) = p_l; iterations[j] = it_j; converged[j] = cv_j;
      pg[j] = pg_j; rank_used[j] = rk_j; full_rmse[j] = fr_j; sub_rmse[j] = sr_j; orth_rmse[j] = or_j;
    }
  };

  if (!group_masks && !adaptive_dispatch) {
    int n_elig = 0;
    run_direct_from(0u, n_elig);
    return Rcpp::List::create(Rcpp::Named("estimates") = estimates.t(),
      Rcpp::Named("n_obs") = n_obs, Rcpp::Named("n_unique_groups") = n_elig,
      Rcpp::Named("dispatch_mode") = "ungrouped",
      Rcpp::Named("converged") = converged, Rcpp::Named("iterations") = iterations,
      Rcpp::Named("projected_gradient") = pg, Rcpp::Named("rank_used") = rank_used,
      Rcpp::Named("full_rmse") = full_rmse, Rcpp::Named("subspace_rmse") = sub_rmse,
      Rcpp::Named("orthogonal_rmse") = orth_rmse);
  }

  std::vector<std::vector<arma::uword>> groups;
  std::vector<arma::uvec> rows;
  std::unordered_map<BitmaskKeyPCA, std::size_t, BitmaskHashPCA> cache;
  groups.reserve(std::min<arma::uword>(N, 64u));
  rows.reserve(std::min<arma::uword>(N, 64u));
  int n_elig = 0;
  std::vector<arma::uword> obs;
  obs.reserve(P);
  bool early_ungrouped = false;
  arma::uword bailout_next_j = N;

  for (arma::uword j = 0; j < N; ++j) {
    BitmaskKeyPCA key{std::vector<uint64_t>((P + 63) / 64, 0ULL)};
    obs.clear();
    const double* col_ptr = B.colptr(j);
    for (arma::uword i = 0; i < P; ++i) {
      const double v = col_ptr[i];
      if (std::isfinite(v)) {
        key.words[i >> 6] |= 1ULL << (i & 63); obs.push_back(i);
      }
    }
    n_obs[j] = static_cast<int>(obs.size());
    if (n_obs[j] < min_probes) continue;
    ++n_elig;
    auto it = cache.find(key);
    if (it != cache.end()) groups[it->second].push_back(j);
    else {
      cache.emplace(std::move(key), groups.size());
      groups.push_back({j}); rows.push_back(arma::conv_to<arma::uvec>::from(obs));
    }
    // Exact pigeonhole bailout: once |G| > 0.5 * N, |G| > 0.5 * N_elig is guaranteed
    if (adaptive_dispatch && static_cast<double>(groups.size()) > 0.5 * static_cast<double>(N)) {
      early_ungrouped = true;
      bailout_next_j = j + 1u;
      break;
    }
  }

  arma::vec mu, p_out, bj;
  arma::mat basis, Z, Q;
  for (std::size_t g = 0; g < groups.size(); ++g) {
    if ((g & 31u) == 0u) Rcpp::checkUserInterrupt();
    const arma::mat Ag = A.rows(rows[g]);
    double L = 1.0; arma::uword r = 1;
    factor_pca_subspace(Ag, K, var_thresh, sum_to_one, max_components, mu, basis, Z, Q, L, r);
    bj.set_size(rows[g].n_elem);
    for (arma::uword j : groups[g]) {
      const double* col_ptr = B.colptr(j);
      for (arma::uword i = 0; i < rows[g].n_elem; ++i) bj[i] = col_ptr[rows[g][i]];
      int it_j = 0, rk_j = 0; arma::uword cv_j = 0; double pg_j = 0, fr_j = 0, sr_j = 0, or_j = 0;
      solve_pca_sample(Ag, bj, mu, basis, Z, Q, L, K, r, sum_to_one, tol, max_iter,
                       p_out, it_j, cv_j, pg_j, rk_j, fr_j, sr_j, or_j);
      estimates.col(j) = p_out; iterations[j] = it_j; converged[j] = cv_j;
      pg[j] = pg_j; rank_used[j] = rk_j; full_rmse[j] = fr_j; sub_rmse[j] = sr_j; orth_rmse[j] = or_j;
    }
  }

  if (early_ungrouped && bailout_next_j < N) {
    cache.clear();
    run_direct_from(bailout_next_j, n_elig);
  }

  const bool execute_grouped = adaptive_dispatch
    ? (!early_ungrouped && (static_cast<double>(groups.size()) <= 0.5 * static_cast<double>(std::max(n_elig, 1))))
    : true;
  const int reported_groups = early_ungrouped ? n_elig : static_cast<int>(groups.size());

  return Rcpp::List::create(Rcpp::Named("estimates") = estimates.t(),
    Rcpp::Named("n_obs") = n_obs, Rcpp::Named("n_unique_groups") = reported_groups,
    Rcpp::Named("dispatch_mode") = execute_grouped ? "grouped" : "ungrouped",
    Rcpp::Named("converged") = converged, Rcpp::Named("iterations") = iterations,
    Rcpp::Named("projected_gradient") = pg, Rcpp::Named("rank_used") = rank_used,
    Rcpp::Named("full_rmse") = full_rmse, Rcpp::Named("subspace_rmse") = sub_rmse,
    Rcpp::Named("orthogonal_rmse") = orth_rmse);
}

//' Precision-weighted reference-PCA subspace pGNNLS batch solver
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::List cpp_pca_pgnnls_weighted_subspace_batch(
    const arma::mat& A, const arma::mat& B, const arma::mat& W,
    const double var_thresh = 0.99, const bool sum_to_one = true,
    const int min_probes = 50, const double tol = 1e-8,
    const int max_iter = 2000, const int max_components = 0) {
  if (A.n_rows != B.n_rows || W.n_rows != B.n_rows || W.n_cols != B.n_cols ||
      A.n_cols < 2 || A.n_rows == 0 || B.n_cols == 0 || !A.is_finite()) {
    Rcpp::stop("A, B, and W must have matching dimensions and A must be finite with >= 2 columns.");
  }
  if (!std::isfinite(var_thresh) || var_thresh <= 0 || var_thresh > 1) {
    Rcpp::stop("variance threshold must lie in (0, 1].");
  }
  if (!std::isfinite(tol) || tol <= 0 || max_iter < 1 || min_probes < 1 || max_components < 0) {
    Rcpp::stop("Invalid solver controls; component count must be positive when supplied.");
  }

  for (arma::uword idx = 0; idx < W.n_elem; ++idx) {
    const double wv = W[idx];
    if (std::isinf(wv) || (std::isfinite(wv) && wv < 0.0)) {
      Rcpp::stop("Observation weights W must be finite and non-negative.");
    }
    if (std::isfinite(B[idx]) && std::isnan(wv)) {
      Rcpp::stop("Observation weights W must not be NA on finite beta observations.");
    }
  }

  const arma::uword P = A.n_rows, K = A.n_cols, N = B.n_cols;
  arma::mat estimates(K, N, arma::fill::value(arma::datum::nan));
  arma::ivec n_obs(N, arma::fill::zeros), iterations(N, arma::fill::zeros), rank_used(N, arma::fill::zeros);
  arma::uvec converged(N, arma::fill::zeros);
  arma::vec pg(N, arma::fill::value(arma::datum::nan)), full_rmse = pg, sub_rmse = pg, orth_rmse = pg;
  arma::vec p_eff(N, arma::fill::zeros);

  std::vector<arma::uword> obs_loc;
  obs_loc.reserve(P);
  arma::vec mu_l, p_l, bj_w, w_sub, s_sub;
  arma::mat basis_l, Z_l, Q_l;
  int n_elig = 0;

  for (arma::uword j = 0; j < N; ++j) {
    if ((j & 63u) == 0u) Rcpp::checkUserInterrupt();
    obs_loc.clear();
    const double* b_ptr = B.colptr(j);
    const double* w_ptr = W.colptr(j);
    double sw = 0.0, sw2 = 0.0;
    for (arma::uword i = 0; i < P; ++i) {
      if (std::isfinite(b_ptr[i]) && std::isfinite(w_ptr[i]) && w_ptr[i] > 0.0) {
        obs_loc.push_back(i);
        const double wi = w_ptr[i];
        sw += wi;
        sw2 += wi * wi;
      }
    }
    n_obs[j] = static_cast<int>(obs_loc.size());
    if (sw2 > 0.0) p_eff[j] = (sw * sw) / sw2;
    if (n_obs[j] < min_probes) continue;
    ++n_elig;

    const arma::uvec ridx = arma::conv_to<arma::uvec>::from(obs_loc);
    w_sub.set_size(ridx.n_elem);
    bj_w.set_size(ridx.n_elem);
    for (arma::uword i = 0; i < ridx.n_elem; ++i) {
      w_sub[i] = w_ptr[ridx[i]];
      bj_w[i] = b_ptr[ridx[i]];
    }
    const double w_mean = arma::mean(w_sub);
    s_sub = arma::sqrt(w_sub / w_mean);

    arma::mat Ag_w = A.rows(ridx);
    Ag_w.each_col() %= s_sub;
    bj_w %= s_sub;

    double L = 1.0; arma::uword r = 1;
    factor_pca_subspace(Ag_w, K, var_thresh, sum_to_one, max_components,
                        mu_l, basis_l, Z_l, Q_l, L, r);
    int it_j = 0, rk_j = 0; arma::uword cv_j = 0;
    double pg_j = 0, fr_j = 0, sr_j = 0, or_j = 0;
    solve_pca_sample(Ag_w, bj_w, mu_l, basis_l, Z_l, Q_l, L, K, r, sum_to_one,
                     tol, max_iter, p_l, it_j, cv_j, pg_j, rk_j, fr_j, sr_j, or_j);
    estimates.col(j) = p_l; iterations[j] = it_j; converged[j] = cv_j;
    pg[j] = pg_j; rank_used[j] = rk_j;
    full_rmse[j] = fr_j; sub_rmse[j] = sr_j; orth_rmse[j] = or_j;
  }

  return Rcpp::List::create(
    Rcpp::Named("estimates") = estimates.t(),
    Rcpp::Named("n_obs") = n_obs,
    Rcpp::Named("p_eff") = p_eff,
    Rcpp::Named("n_unique_groups") = n_elig,
    Rcpp::Named("dispatch_mode") = "weighted_direct",
    Rcpp::Named("converged") = converged,
    Rcpp::Named("iterations") = iterations,
    Rcpp::Named("projected_gradient") = pg,
    Rcpp::Named("rank_used") = rank_used,
    Rcpp::Named("full_rmse") = full_rmse,
    Rcpp::Named("subspace_rmse") = sub_rmse,
    Rcpp::Named("orthogonal_rmse") = orth_rmse
  );
}
