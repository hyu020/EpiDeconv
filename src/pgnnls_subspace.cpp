#include <RcppArmadillo.h>
#include <unordered_map>
#include <vector>
#include <string>
#include <cstdint>
#include <cmath>
#include <algorithm>

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]

namespace {

struct WordMaskKey {
  std::vector<uint64_t> words;
  bool operator==(const WordMaskKey& o) const noexcept { return words == o.words; }
};

struct WordMaskHash {
  std::size_t operator()(const WordMaskKey& k) const noexcept {
    std::size_t h = k.words.size();
    for (uint64_t w : k.words) {
      w ^= w >> 33;
      w *= 0xff51afd7ed558ccdULL;
      w ^= w >> 33;
      h ^= static_cast<std::size_t>(w) + 0x9e3779b9u + (h << 6) + (h >> 2);
    }
    return h;
  }
};

inline arma::vec project_unit_simplex_cpp(const arma::vec& v) {
  arma::vec u = arma::sort(v, "descend");
  arma::vec cssv = arma::cumsum(u) - 1.0;
  int rho = -1;
  for (arma::uword i = 0; i < u.n_elem; ++i) {
    if (u(i) - cssv(i) / static_cast<double>(i + 1) > 0.0) {
      rho = static_cast<int>(i);
    }
  }
  if (rho < 0) {
    return arma::vec(v.n_elem, arma::fill::value(1.0 / static_cast<double>(v.n_elem)));
  }
  const double theta = cssv(static_cast<arma::uword>(rho)) / static_cast<double>(rho + 1);
  return arma::clamp(v - theta, 0.0, arma::datum::inf);
}

inline void solve_fista_single(const arma::mat& A_sub,
                               const arma::vec& b_sub,
                               const arma::mat& gram,
                               const double lipschitz,
                               const bool sum_to_one,
                               const double tol,
                               const int max_iter,
                               arma::vec& x_out,
                               int& iter_out,
                               bool& conv_out,
                               double& pg_out,
                               double& rmse_out) {
  const arma::uword k = A_sub.n_cols;
  const arma::vec rhs = A_sub.t() * b_sub;
  arma::vec x(k, arma::fill::value(sum_to_one ? (1.0 / static_cast<double>(k)) : 0.0));
  arma::vec y = x;
  double t_old = 1.0;
  iter_out = max_iter;
  conv_out = false;
  pg_out = arma::datum::inf;

  for (int iter = 1; iter <= max_iter; ++iter) {
    const arma::vec grad = gram * y - rhs;
    const arma::vec candidate = y - grad / lipschitz;
    const arma::vec x_new = sum_to_one
      ? project_unit_simplex_cpp(candidate)
      : arma::clamp(candidate, 0.0, arma::datum::inf);

    const arma::vec grad_new = gram * x_new - rhs;
    const arma::vec stationary = sum_to_one
      ? project_unit_simplex_cpp(x_new - grad_new / lipschitz)
      : arma::clamp(x_new - grad_new / lipschitz, 0.0, arma::datum::inf);

    pg_out = arma::abs(stationary - x_new).max();
    const double scale = 1.0 + arma::abs(x_new).max();
    if (pg_out <= tol * scale) {
      x = x_new;
      conv_out = true;
      iter_out = iter;
      break;
    }
    const double t_new = (1.0 + std::sqrt(1.0 + 4.0 * t_old * t_old)) / 2.0;
    y = x_new + ((t_old - 1.0) / t_new) * (x_new - x);
    x = x_new;
    t_old = t_new;
  }

  x_out = x;
  const arma::vec resid = b_sub - A_sub * x;
  rmse_out = std::sqrt(arma::mean(arma::square(resid)));
}

inline void solve_fista_block(const arma::mat& A_sub,
                              const arma::mat& B_sub,
                              const bool sum_to_one,
                              const double tol,
                              const int max_iter,
                              arma::mat& X_out,
                              arma::ivec& iter_out,
                              arma::uvec& conv_out,
                              arma::vec& pg_out,
                              arma::vec& rmse_out) {
  const arma::uword k = A_sub.n_cols;
  const arma::uword m = B_sub.n_cols;
  const arma::mat gram = A_sub.t() * A_sub;
  arma::vec eigval;
  arma::eig_sym(eigval, gram);
  const double lipschitz = std::max(eigval.max(), 1e-12);

  X_out.set_size(k, m);
  iter_out.set_size(m);
  conv_out.set_size(m);
  pg_out.set_size(m);
  rmse_out.set_size(m);

  arma::vec xj;
  for (arma::uword j = 0; j < m; ++j) {
    int it_j = max_iter;
    bool cv_j = false;
    double pg_j = arma::datum::inf;
    double rm_j = NA_REAL;
    solve_fista_single(A_sub, B_sub.col(j), gram, lipschitz,
                       sum_to_one, tol, max_iter, xj, it_j, cv_j, pg_j, rm_j);
    X_out.col(j) = xj;
    iter_out(j) = it_j;
    conv_out(j) = cv_j ? 1u : 0u;
    pg_out(j) = pg_j;
    rmse_out(j) = rm_j;
  }
}

inline WordMaskKey build_word_mask(const double* col_ptr,
                                   const arma::uword p,
                                   arma::uvec& finite_idx) {
  WordMaskKey key{std::vector<uint64_t>((p + 63u) / 64u, 0ULL)};
  arma::uword cnt = 0u;
  for (arma::uword i = 0; i < p; ++i) {
    if (std::isfinite(col_ptr[i])) {
      key.words[i >> 6u] |= (1ULL << (i & 63u));
      ++cnt;
    }
  }
  finite_idx.set_size(cnt);
  arma::uword pos = 0u;
  for (arma::uword i = 0; i < p; ++i) {
    if (std::isfinite(col_ptr[i])) {
      finite_idx(pos++) = i;
    }
  }
  return key;
}

inline void extract_finite_idx(const double* col_ptr,
                               const arma::uword p,
                               arma::uvec& finite_idx) {
  arma::uword cnt = 0u;
  for (arma::uword i = 0; i < p; ++i) {
    if (std::isfinite(col_ptr[i])) ++cnt;
  }
  finite_idx.set_size(cnt);
  arma::uword pos = 0u;
  for (arma::uword i = 0; i < p; ++i) {
    if (std::isfinite(col_ptr[i])) finite_idx(pos++) = i;
  }
}

} // namespace

//' Adaptive and bitmask-grouped NA-aware subspace pGNNLS batch solver
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::List cpp_pgnnls_subspace_batch(const arma::mat& A,
                                     const arma::mat& B,
                                     const int total_ref_probes,
                                     const int min_probes = 50,
                                     const double min_retention = 0.5,
                                     const bool sum_to_one = true,
                                     const double tol = 1e-8,
                                     const int max_iter = 5000,
                                     const bool group_masks = true,
                                     const bool adaptive_dispatch = false) {
  if (A.n_rows != B.n_rows) Rcpp::stop("A and B must have identical row counts.");
  if (A.n_cols < 1) Rcpp::stop("A must have at least one column.");
  if (!A.is_finite()) Rcpp::stop("A must be complete and finite.");
  if (total_ref_probes < 1) Rcpp::stop("total_ref_probes must be >= 1.");
  if (min_probes < 1) Rcpp::stop("min_probes must be >= 1.");
  if (!std::isfinite(min_retention) || min_retention < 0.0 || min_retention > 1.0) {
    Rcpp::stop("min_retention must lie in [0, 1].");
  }
  if (!std::isfinite(tol) || tol <= 0.0) Rcpp::stop("tol must be positive and finite.");
  if (max_iter < 1) Rcpp::stop("max_iter must be >= 1.");

  const arma::uword p = A.n_rows;
  const arma::uword k = A.n_cols;
  const arma::uword n = B.n_cols;

  arma::mat estimates(k, n, arma::fill::value(NA_REAL));
  Rcpp::NumericVector residual_rmse(n, NA_REAL);
  Rcpp::IntegerVector iterations(n, 0);
  Rcpp::LogicalVector converged(n, false);
  Rcpp::NumericVector projected_gradient(n, NA_REAL);
  Rcpp::IntegerVector observed_probes(n, 0);
  Rcpp::NumericVector sample_retention(n, 0.0);
  Rcpp::CharacterVector status(n, "VALID");

  // Fast check for complete matrix (0 missing entries across all samples)
  if (B.is_finite()) {
    const int p_obs = static_cast<int>(p);
    const double ret = static_cast<double>(p_obs) / static_cast<double>(total_ref_probes);
    std::fill(observed_probes.begin(), observed_probes.end(), p_obs);
    std::fill(sample_retention.begin(), sample_retention.end(), ret);
    if (p_obs < min_probes || ret < min_retention) {
      const char* st = (p_obs < min_probes) ? "INSUFFICIENT_OBSERVED_PROBES" : "LOW_SAMPLE_PROBE_RETENTION";
      for (arma::uword j = 0; j < n; ++j) status[j] = st;
      return Rcpp::List::create(
        Rcpp::Named("estimates") = estimates,
        Rcpp::Named("residual_rmse") = residual_rmse,
        Rcpp::Named("iterations") = iterations,
        Rcpp::Named("converged") = converged,
        Rcpp::Named("projected_gradient") = projected_gradient,
        Rcpp::Named("observed_probes") = observed_probes,
        Rcpp::Named("sample_retention") = sample_retention,
        Rcpp::Named("unique_mask_groups") = 0,
        Rcpp::Named("dispatch_mode") = "none",
        Rcpp::Named("status") = status
      );
    }
    const bool do_group = adaptive_dispatch ? (1.0 <= 0.5 * static_cast<double>(n)) : group_masks;
    if (do_group) {
      arma::mat X_grp;
      arma::ivec iter_grp;
      arma::uvec conv_grp;
      arma::vec pg_grp, rmse_grp;
      solve_fista_block(A, B, sum_to_one, tol, max_iter, X_grp, iter_grp, conv_grp, pg_grp, rmse_grp);
      estimates = X_grp;
      for (arma::uword j = 0; j < n; ++j) {
        iterations[j] = iter_grp(j);
        converged[j] = (conv_grp(j) == 1u);
        projected_gradient[j] = pg_grp(j);
        residual_rmse[j] = rmse_grp(j);
        status[j] = converged[j] ? "VALID" : "MAX_ITER_UNCONVERGED";
      }
      return Rcpp::List::create(
        Rcpp::Named("estimates") = estimates,
        Rcpp::Named("residual_rmse") = residual_rmse,
        Rcpp::Named("iterations") = iterations,
        Rcpp::Named("converged") = converged,
        Rcpp::Named("projected_gradient") = projected_gradient,
        Rcpp::Named("observed_probes") = observed_probes,
        Rcpp::Named("sample_retention") = sample_retention,
        Rcpp::Named("unique_mask_groups") = 1,
        Rcpp::Named("dispatch_mode") = "grouped",
        Rcpp::Named("status") = status
      );
    }
  }

  // Explicit ungrouped mode: zero hashing, direct sample-wise C++17 subspace solve
  if (!group_masks && !adaptive_dispatch) {
    int n_elig = 0;
    arma::uvec fidx;
    arma::vec xj, bj, eigval;
    for (arma::uword j = 0; j < n; ++j) {
      extract_finite_idx(B.colptr(j), p, fidx);
      const int p_obs = static_cast<int>(fidx.n_elem);
      const double ret = static_cast<double>(p_obs) / static_cast<double>(total_ref_probes);
      observed_probes[j] = p_obs;
      sample_retention[j] = ret;
      if (p_obs < min_probes || ret < min_retention) {
        status[j] = (p_obs < min_probes) ? "INSUFFICIENT_OBSERVED_PROBES" : "LOW_SAMPLE_PROBE_RETENTION";
        continue;
      }
      ++n_elig;
      const arma::mat A_sub = A.rows(fidx);
      bj.set_size(fidx.n_elem);
      const double* col_ptr = B.colptr(j);
      for (arma::uword ii = 0; ii < fidx.n_elem; ++ii) bj(ii) = col_ptr[fidx(ii)];
      const arma::mat gram = A_sub.t() * A_sub;
      arma::eig_sym(eigval, gram);
      const double lipschitz = std::max(eigval.max(), 1e-12);
      int it_j = max_iter;
      bool cv_j = false;
      double pg_j = arma::datum::inf, rm_j = NA_REAL;
      solve_fista_single(A_sub, bj, gram, lipschitz, sum_to_one, tol, max_iter, xj, it_j, cv_j, pg_j, rm_j);
      estimates.col(j) = xj;
      iterations[j] = it_j;
      converged[j] = cv_j;
      projected_gradient[j] = pg_j;
      residual_rmse[j] = rm_j;
      status[j] = cv_j ? "VALID" : "MAX_ITER_UNCONVERGED";
    }
    return Rcpp::List::create(
      Rcpp::Named("estimates") = estimates,
      Rcpp::Named("residual_rmse") = residual_rmse,
      Rcpp::Named("iterations") = iterations,
      Rcpp::Named("converged") = converged,
      Rcpp::Named("projected_gradient") = projected_gradient,
      Rcpp::Named("observed_probes") = observed_probes,
      Rcpp::Named("sample_retention") = sample_retention,
      Rcpp::Named("unique_mask_groups") = n_elig,
      Rcpp::Named("dispatch_mode") = "ungrouped",
      Rcpp::Named("status") = status
    );
  }

  // Grouped or Adaptive mode: compute exact 64-bit word equivalence classes |G|
  struct MaskGroup {
    arma::uvec probe_idx;
    std::vector<arma::uword> sample_cols;
  };
  std::unordered_map<WordMaskKey, std::size_t, WordMaskHash> key_to_group;
  std::vector<MaskGroup> groups;
  groups.reserve(std::min<arma::uword>(n, 64u));
  arma::uword n_elig = 0u;

  bool early_ungrouped = false;
  arma::uword bailout_next_j = n;

  for (arma::uword j = 0; j < n; ++j) {
    arma::uvec fidx;
    WordMaskKey key = build_word_mask(B.colptr(j), p, fidx);
    const int p_obs = static_cast<int>(fidx.n_elem);
    const double ret = static_cast<double>(p_obs) / static_cast<double>(total_ref_probes);
    observed_probes[j] = p_obs;
    sample_retention[j] = ret;
    if (p_obs < min_probes || ret < min_retention) {
      status[j] = (p_obs < min_probes) ? "INSUFFICIENT_OBSERVED_PROBES" : "LOW_SAMPLE_PROBE_RETENTION";
      continue;
    }
    ++n_elig;
    auto it = key_to_group.find(key);
    if (it == key_to_group.end()) {
      key_to_group.emplace(std::move(key), groups.size());
      MaskGroup mg;
      mg.probe_idx = std::move(fidx);
      mg.sample_cols.push_back(j);
      groups.push_back(std::move(mg));
    } else {
      groups[it->second].sample_cols.push_back(j);
    }
    if (adaptive_dispatch && static_cast<double>(groups.size()) > 0.5 * static_cast<double>(n)) {
      early_ungrouped = true;
      bailout_next_j = j + 1u;
      break;
    }
  }

  const bool execute_grouped = adaptive_dispatch
    ? (!early_ungrouped && (static_cast<double>(groups.size()) <= 0.5 * static_cast<double>(std::max<arma::uword>(n_elig, 1u))))
    : true;

  if (execute_grouped) {
    for (const auto& grp : groups) {
      arma::uvec scol(grp.sample_cols);
      arma::mat A_sub = A.rows(grp.probe_idx);
      arma::mat B_sub = B.submat(grp.probe_idx, scol);

      arma::mat X_grp;
      arma::ivec iter_grp;
      arma::uvec conv_grp;
      arma::vec pg_grp, rmse_grp;
      solve_fista_block(A_sub, B_sub, sum_to_one, tol, max_iter,
                        X_grp, iter_grp, conv_grp, pg_grp, rmse_grp);

      for (arma::uword idx = 0; idx < scol.n_elem; ++idx) {
        const arma::uword j = scol(idx);
        estimates.col(j) = X_grp.col(idx);
        iterations[j] = iter_grp(idx);
        converged[j] = (conv_grp(idx) == 1u);
        projected_gradient[j] = pg_grp(idx);
        residual_rmse[j] = rmse_grp(idx);
        status[j] = converged[j] ? "VALID" : "MAX_ITER_UNCONVERGED";
      }
    }
  } else {
    arma::vec xj, bj, eigval;
    for (const auto& grp : groups) {
      const arma::mat A_sub = A.rows(grp.probe_idx);
      const arma::mat gram = A_sub.t() * A_sub;
      arma::eig_sym(eigval, gram);
      const double lipschitz = std::max(eigval.max(), 1e-12);
      bj.set_size(grp.probe_idx.n_elem);
      for (arma::uword j : grp.sample_cols) {
        const double* col_ptr = B.colptr(j);
        for (arma::uword ii = 0; ii < grp.probe_idx.n_elem; ++ii) bj(ii) = col_ptr[grp.probe_idx(ii)];
        int it_j = max_iter;
        bool cv_j = false;
        double pg_j = arma::datum::inf, rm_j = NA_REAL;
        solve_fista_single(A_sub, bj, gram, lipschitz, sum_to_one, tol, max_iter, xj, it_j, cv_j, pg_j, rm_j);
        estimates.col(j) = xj;
        iterations[j] = it_j;
        converged[j] = cv_j;
        projected_gradient[j] = pg_j;
        residual_rmse[j] = rm_j;
        status[j] = cv_j ? "VALID" : "MAX_ITER_UNCONVERGED";
      }
    }
    if (early_ungrouped && bailout_next_j < n) {
      key_to_group.clear();
      arma::uvec fidx;
      for (arma::uword j = bailout_next_j; j < n; ++j) {
        extract_finite_idx(B.colptr(j), p, fidx);
        const int p_obs = static_cast<int>(fidx.n_elem);
        const double ret = static_cast<double>(p_obs) / static_cast<double>(total_ref_probes);
        observed_probes[j] = p_obs;
        sample_retention[j] = ret;
        if (p_obs < min_probes || ret < min_retention) {
          status[j] = (p_obs < min_probes) ? "INSUFFICIENT_OBSERVED_PROBES" : "LOW_SAMPLE_PROBE_RETENTION";
          continue;
        }
        ++n_elig;
        const arma::mat A_sub = A.rows(fidx);
        bj.set_size(fidx.n_elem);
        const double* col_ptr = B.colptr(j);
        for (arma::uword ii = 0; ii < fidx.n_elem; ++ii) bj(ii) = col_ptr[fidx(ii)];
        const arma::mat gram = A_sub.t() * A_sub;
        arma::eig_sym(eigval, gram);
        const double lipschitz = std::max(eigval.max(), 1e-12);
        int it_j = max_iter;
        bool cv_j = false;
        double pg_j = arma::datum::inf, rm_j = NA_REAL;
        solve_fista_single(A_sub, bj, gram, lipschitz, sum_to_one, tol, max_iter, xj, it_j, cv_j, pg_j, rm_j);
        estimates.col(j) = xj;
        iterations[j] = it_j;
        converged[j] = cv_j;
        projected_gradient[j] = pg_j;
        residual_rmse[j] = rm_j;
        status[j] = cv_j ? "VALID" : "MAX_ITER_UNCONVERGED";
      }
    }
  }

  const int reported_groups = early_ungrouped ? static_cast<int>(n_elig) : static_cast<int>(groups.size());

  return Rcpp::List::create(
    Rcpp::Named("estimates") = estimates,
    Rcpp::Named("residual_rmse") = residual_rmse,
    Rcpp::Named("iterations") = iterations,
    Rcpp::Named("converged") = converged,
    Rcpp::Named("projected_gradient") = projected_gradient,
    Rcpp::Named("observed_probes") = observed_probes,
    Rcpp::Named("sample_retention") = sample_retention,
    Rcpp::Named("unique_mask_groups") = reported_groups,
    Rcpp::Named("dispatch_mode") = execute_grouped ? "grouped" : "ungrouped",
    Rcpp::Named("status") = status
  );
}

//' Compute per-sample Fisher Information Retention (FIR) and Cell-Specific Identifiability Inflation (CII)
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::List cpp_subspace_identifiability(const arma::mat& A,
                                        const arma::mat& B,
                                        const double ridge = 1e-10) {
  if (A.n_rows != B.n_rows) Rcpp::stop("A and B must have identical row counts.");
  const arma::uword p = A.n_rows;
  const arma::uword k = A.n_cols;
  const arma::uword n = B.n_cols;
  if (!A.is_finite()) Rcpp::stop("A must be complete and finite.");
  if (!std::isfinite(ridge) || ridge <= 0) Rcpp::stop("ridge must be positive and finite.");
  if (p < 2u || k < 2u) Rcpp::stop("A must have at least 2 rows and 2 columns.");

  arma::rowvec mu_full = arma::mean(A, 0);
  arma::mat A_centered = A.each_row() - mu_full;
  arma::mat sigma_full = A_centered.t() * A_centered + ridge * arma::eye<arma::mat>(k, k);

  double logdet_full = 0.0;
  double sign_full = 0.0;
  arma::log_det(logdet_full, sign_full, sigma_full);
  const double trace_full = std::max(arma::trace(sigma_full), 1e-15);

  arma::mat inv_full = arma::inv_sympd(sigma_full);
  arma::vec diag_inv_full = arma::clamp(inv_full.diag(), 1e-15, arma::datum::inf);

  if (B.is_finite()) {
    arma::vec sv_full = arma::svd(A_centered);
    const double cond_full = (sv_full.n_elem > 0u && sv_full.min() > 1e-15)
      ? (sv_full.max() / sv_full.min()) : arma::datum::inf;
    Rcpp::NumericVector fir(n, 1.0);
    Rcpp::NumericVector tir(n, 1.0);
    Rcpp::NumericVector cond_num(n, cond_full);
    Rcpp::NumericVector max_cii(n, 1.0);
    arma::mat cii_mat(k, n, arma::fill::ones);
    return Rcpp::List::create(
      Rcpp::Named("fir") = fir,
      Rcpp::Named("tir") = tir,
      Rcpp::Named("subspace_condition_number") = cond_num,
      Rcpp::Named("max_cii") = max_cii,
      Rcpp::Named("cii_matrix") = cii_mat,
      Rcpp::Named("unique_mask_groups") = 1
    );
  }

  Rcpp::NumericVector fir(n, NA_REAL);
  Rcpp::NumericVector tir(n, NA_REAL);
  Rcpp::NumericVector cond_num(n, NA_REAL);
  Rcpp::NumericVector max_cii(n, NA_REAL);
  arma::mat cii_mat(k, n, arma::fill::value(NA_REAL));

  struct DiagGroup {
    arma::uvec probe_idx;
    std::vector<arma::uword> cols;
  };
  std::unordered_map<WordMaskKey, std::size_t, WordMaskHash> key_map;
  std::vector<DiagGroup> dgroups;
  dgroups.reserve(std::min<arma::uword>(n, 64u));

  for (arma::uword j = 0; j < n; ++j) {
    arma::uvec fidx;
    WordMaskKey key = build_word_mask(B.colptr(j), p, fidx);
    if (fidx.n_elem < k) continue;
    auto it = key_map.find(key);
    if (it == key_map.end()) {
      key_map.emplace(std::move(key), dgroups.size());
      DiagGroup dg;
      dg.probe_idx = std::move(fidx);
      dg.cols.push_back(j);
      dgroups.push_back(std::move(dg));
    } else {
      dgroups[it->second].cols.push_back(j);
    }
  }

  for (const auto& dg : dgroups) {
    arma::mat As = A.rows(dg.probe_idx);
    arma::rowvec mus = arma::mean(As, 0);
    arma::mat Asc = As.each_row() - mus;
    arma::mat sig_s = Asc.t() * Asc + ridge * arma::eye<arma::mat>(k, k);

    double logdet_s = 0.0;
    double sign_s = 0.0;
    arma::log_det(logdet_s, sign_s, sig_s);
    const double fir_v = (sign_s > 0.0 && sign_full > 0.0)
      ? std::min(1.0, std::max(0.0, std::exp((logdet_s - logdet_full) / static_cast<double>(k))))
      : NA_REAL;
    const double tir_v = std::min(1.0, std::max(0.0, arma::trace(sig_s) / trace_full));

    arma::vec sv = arma::svd(Asc);
    const double cond_v = (sv.n_elem > 0u && sv.min() > 1e-15)
      ? (sv.max() / sv.min()) : arma::datum::inf;

    arma::mat inv_s = arma::inv_sympd(sig_s);
    arma::vec diag_inv_s = arma::clamp(inv_s.diag(), 0.0, arma::datum::inf);
    arma::vec cii_v = arma::clamp(diag_inv_s / diag_inv_full, 1.0, 1e12);
    const double max_c = cii_v.max();

    for (arma::uword j : dg.cols) {
      fir[j] = fir_v;
      tir[j] = tir_v;
      cond_num[j] = cond_v;
      max_cii[j] = max_c;
      cii_mat.col(j) = cii_v;
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("fir") = fir,
    Rcpp::Named("tir") = tir,
    Rcpp::Named("subspace_condition_number") = cond_num,
    Rcpp::Named("max_cii") = max_cii,
    Rcpp::Named("cii_matrix") = cii_mat,
    Rcpp::Named("unique_mask_groups") = static_cast<int>(dgroups.size())
  );
}

//' Scale-invariant precision-weighted observed-subspace pGNNLS batch solver
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::List cpp_pgnnls_weighted_subspace_batch(const arma::mat& A,
                                              const arma::mat& B,
                                              const arma::mat& W,
                                              const int total_ref_probes,
                                              const int min_probes = 50,
                                              const double min_retention = 0.5,
                                              const bool sum_to_one = true,
                                              const double tol = 1e-8,
                                              const int max_iter = 5000) {
  if (A.n_rows != B.n_rows || W.n_rows != B.n_rows || W.n_cols != B.n_cols) {
    Rcpp::stop("A, B, and W must have compatible dimensions (rows(A) == rows(B) == rows(W), cols(B) == cols(W)).");
  }
  if (A.n_cols < 1) Rcpp::stop("A must have at least one column.");
  if (!A.is_finite()) Rcpp::stop("A must be complete and finite.");
  if (total_ref_probes < 1) Rcpp::stop("total_ref_probes must be >= 1.");
  if (min_probes < 1) Rcpp::stop("min_probes must be >= 1.");
  if (!std::isfinite(min_retention) || min_retention < 0.0 || min_retention > 1.0) {
    Rcpp::stop("min_retention must lie in [0, 1].");
  }
  if (!std::isfinite(tol) || tol <= 0.0) Rcpp::stop("tol must be positive and finite.");
  if (max_iter < 1) Rcpp::stop("max_iter must be >= 1.");

  const arma::uword p = A.n_rows;
  const arma::uword k = A.n_cols;
  const arma::uword n = B.n_cols;

  for (arma::uword idx = 0; idx < W.n_elem; ++idx) {
    const double wv = W[idx];
    if (std::isinf(wv) || (std::isfinite(wv) && wv < 0.0)) {
      Rcpp::stop("Observation weights W must be finite and non-negative.");
    }
    if (std::isfinite(B[idx]) && std::isnan(wv)) {
      Rcpp::stop("Observation weights W must not be NA on finite beta observations.");
    }
  }

  arma::mat estimates(k, n, arma::fill::value(NA_REAL));
  Rcpp::NumericVector residual_rmse(n, NA_REAL);
  Rcpp::IntegerVector iterations(n, 0);
  Rcpp::LogicalVector converged(n, false);
  Rcpp::NumericVector projected_gradient(n, NA_REAL);
  Rcpp::IntegerVector observed_probes(n, 0);
  Rcpp::NumericVector effective_probes(n, 0.0);
  Rcpp::NumericVector sample_retention(n, 0.0);
  Rcpp::CharacterVector status(n, "VALID");

  int n_elig = 0;
  std::vector<arma::uword> obs_vec;
  obs_vec.reserve(p);
  arma::vec xj, bj_w, w_sub, s_sub, eigval;

  for (arma::uword j = 0; j < n; ++j) {
    if ((j & 63u) == 0u) Rcpp::checkUserInterrupt();
    obs_vec.clear();
    const double* b_ptr = B.colptr(j);
    const double* w_ptr = W.colptr(j);
    for (arma::uword i = 0; i < p; ++i) {
      if (std::isfinite(b_ptr[i]) && std::isfinite(w_ptr[i]) && w_ptr[i] > 0.0) {
        obs_vec.push_back(i);
      }
    }
    const int p_obs = static_cast<int>(obs_vec.size());
    const double ret = static_cast<double>(p_obs) / static_cast<double>(total_ref_probes);
    observed_probes[j] = p_obs;
    sample_retention[j] = ret;

    if (p_obs > 0) {
      double sw = 0.0, sw2 = 0.0;
      for (arma::uword ii = 0; ii < obs_vec.size(); ++ii) {
        const double wi = w_ptr[obs_vec[ii]];
        sw += wi;
        sw2 += wi * wi;
      }
      effective_probes[j] = (sw2 > 0.0) ? ((sw * sw) / sw2) : 0.0;
    }

    if (p_obs < min_probes || ret < min_retention) {
      status[j] = (p_obs < min_probes) ? "INSUFFICIENT_OBSERVED_PROBES" : "LOW_SAMPLE_PROBE_RETENTION";
      continue;
    }

    ++n_elig;
    const arma::uvec fidx = arma::conv_to<arma::uvec>::from(obs_vec);
    w_sub.set_size(fidx.n_elem);
    bj_w.set_size(fidx.n_elem);
    for (arma::uword ii = 0; ii < fidx.n_elem; ++ii) {
      w_sub(ii) = w_ptr[fidx(ii)];
      bj_w(ii) = b_ptr[fidx(ii)];
    }
    const double w_mean = arma::mean(w_sub);
    s_sub = arma::sqrt(w_sub / w_mean);

    arma::mat A_sub_w = A.rows(fidx);
    A_sub_w.each_col() %= s_sub;
    bj_w %= s_sub;

    const arma::mat gram = A_sub_w.t() * A_sub_w;
    arma::eig_sym(eigval, gram);
    const double lipschitz = std::max(eigval.max(), 1e-12);
    int it_j = max_iter;
    bool cv_j = false;
    double pg_j = arma::datum::inf, rm_j = NA_REAL;
    solve_fista_single(A_sub_w, bj_w, gram, lipschitz, sum_to_one, tol, max_iter,
                       xj, it_j, cv_j, pg_j, rm_j);
    estimates.col(j) = xj;
    iterations[j] = it_j;
    converged[j] = cv_j;
    projected_gradient[j] = pg_j;
    residual_rmse[j] = rm_j;
    status[j] = cv_j ? "VALID" : "MAX_ITER_UNCONVERGED";
  }

  return Rcpp::List::create(
    Rcpp::Named("estimates") = estimates,
    Rcpp::Named("residual_rmse") = residual_rmse,
    Rcpp::Named("iterations") = iterations,
    Rcpp::Named("converged") = converged,
    Rcpp::Named("projected_gradient") = projected_gradient,
    Rcpp::Named("observed_probes") = observed_probes,
    Rcpp::Named("effective_probes") = effective_probes,
    Rcpp::Named("sample_retention") = sample_retention,
    Rcpp::Named("unique_mask_groups") = n_elig,
    Rcpp::Named("dispatch_mode") = "weighted_direct",
    Rcpp::Named("status") = status
  );
}

//' Compute precision-weighted Fisher Information Retention, Weighted CII, Shape CII, and Kish P_eff
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::List cpp_weighted_subspace_identifiability(const arma::mat& A,
                                                 const arma::mat& B,
                                                 const arma::mat& W,
                                                 const double ref_weight = 1.0,
                                                 const double ridge = 1e-10) {
  if (A.n_rows != B.n_rows || W.n_rows != B.n_rows || W.n_cols != B.n_cols) {
    Rcpp::stop("A, B, and W must have compatible dimensions.");
  }
  const arma::uword p = A.n_rows;
  const arma::uword k = A.n_cols;
  const arma::uword n = B.n_cols;
  if (!A.is_finite()) Rcpp::stop("A must be complete and finite.");
  if (!std::isfinite(ref_weight) || ref_weight <= 0.0) Rcpp::stop("ref_weight must be positive and finite.");
  if (!std::isfinite(ridge) || ridge <= 0.0) Rcpp::stop("ridge must be positive and finite.");
  if (p < 2u || k < 2u) Rcpp::stop("A must have at least 2 rows and 2 columns.");

  for (arma::uword idx = 0; idx < W.n_elem; ++idx) {
    const double wv = W[idx];
    if (std::isinf(wv) || (std::isfinite(wv) && wv < 0.0)) {
      Rcpp::stop("Observation weights W must be finite and non-negative.");
    }
    if (std::isfinite(B[idx]) && std::isnan(wv)) {
      Rcpp::stop("Observation weights W must not be NA on finite beta observations.");
    }
  }

  arma::rowvec mu_full = arma::mean(A, 0);
  arma::mat A_centered = A.each_row() - mu_full;
  arma::mat sigma_full = A_centered.t() * A_centered + ridge * arma::eye<arma::mat>(k, k);

  double logdet_full = 0.0, sign_full = 0.0;
  arma::log_det(logdet_full, sign_full, sigma_full);
  const double trace_full = std::max(arma::trace(sigma_full), 1e-15);
  arma::mat inv_full = arma::inv_sympd(sigma_full);
  arma::vec diag_inv_full = arma::clamp(inv_full.diag(), 1e-15, arma::datum::inf);

  Rcpp::NumericVector fir_w(n, NA_REAL);
  Rcpp::NumericVector tir_w(n, NA_REAL);
  Rcpp::NumericVector cond_w(n, NA_REAL);
  Rcpp::NumericVector max_cii_w(n, NA_REAL);
  Rcpp::NumericVector max_cii_shape(n, NA_REAL);
  Rcpp::NumericVector p_eff(n, 0.0);
  arma::mat cii_w_mat(k, n, arma::fill::value(NA_REAL));
  arma::mat cii_shape_mat(k, n, arma::fill::value(NA_REAL));

  std::vector<arma::uword> obs_vec;
  obs_vec.reserve(p);

  for (arma::uword j = 0; j < n; ++j) {
    if ((j & 63u) == 0u) Rcpp::checkUserInterrupt();
    obs_vec.clear();
    const double* b_ptr = B.colptr(j);
    const double* w_ptr = W.colptr(j);
    double sw = 0.0, sw2 = 0.0;
    for (arma::uword i = 0; i < p; ++i) {
      if (std::isfinite(b_ptr[i]) && std::isfinite(w_ptr[i]) && w_ptr[i] > 0.0) {
        obs_vec.push_back(i);
        const double wi = w_ptr[i];
        sw += wi;
        sw2 += wi * wi;
      }
    }
    if (sw2 > 0.0) p_eff[j] = (sw * sw) / sw2;
    if (obs_vec.size() < k || sw <= 0.0) continue;

    const arma::uvec fidx = arma::conv_to<arma::uvec>::from(obs_vec);
    const arma::uword m_obs = fidx.n_elem;
    arma::vec w_sub(m_obs);
    for (arma::uword ii = 0; ii < m_obs; ++ii) w_sub(ii) = w_ptr[fidx(ii)];

    arma::mat As = A.rows(fidx);
    // Weighted column centering: bar_a_jc^(w) = sum(w_i A_ic) / sum(w_i)
    arma::rowvec mu_w = (w_sub.t() * As) / sw;
    arma::mat Asc_w = As.each_row() - mu_w;

    // 1. Nominal-scaled weighted Fisher matrix: tilde_w_i = w_i / ref_weight
    arma::vec sqrt_w_nom = arma::sqrt(w_sub / ref_weight);
    arma::mat Asc_nom = Asc_w;
    Asc_nom.each_col() %= sqrt_w_nom;
    arma::mat sig_w = Asc_nom.t() * Asc_nom + ridge * arma::eye<arma::mat>(k, k);

    double logdet_s = 0.0, sign_s = 0.0;
    arma::log_det(logdet_s, sign_s, sig_w);
    fir_w[j] = (sign_s > 0.0 && sign_full > 0.0)
      ? std::max(0.0, std::exp((logdet_s - logdet_full) / static_cast<double>(k)))
      : NA_REAL;
    tir_w[j] = std::max(0.0, arma::trace(sig_w) / trace_full);

    arma::vec sv = arma::svd(Asc_nom);
    cond_w[j] = (sv.n_elem > 0u && sv.min() > 1e-15)
      ? (sv.max() / sv.min()) : arma::datum::inf;

    arma::mat inv_w = arma::inv_sympd(sig_w);
    arma::vec diag_inv_w = arma::clamp(inv_w.diag(), 0.0, arma::datum::inf);
    arma::vec cii_wv = arma::clamp(diag_inv_w / diag_inv_full, 1e-6, 1e12);
    for (arma::uword c = 0; c < k; ++c) {
      if (std::abs(cii_wv(c) - 1.0) < 1e-12) cii_wv(c) = 1.0;
    }
    cii_w_mat.col(j) = cii_wv;
    max_cii_w[j] = cii_wv.max();

    // 2. Shape-only Fisher matrix (normalized to total weight |M_j|): w_shape_i = (|M_j| / sw) * w_i = u_i
    arma::vec sqrt_u = arma::sqrt(w_sub * (static_cast<double>(m_obs) / sw));
    arma::mat Asc_shape = Asc_w;
    Asc_shape.each_col() %= sqrt_u;
    arma::mat sig_sh = Asc_shape.t() * Asc_shape + ridge * arma::eye<arma::mat>(k, k);
    arma::mat inv_sh = arma::inv_sympd(sig_sh);
    arma::vec diag_inv_sh = arma::clamp(inv_sh.diag(), 0.0, arma::datum::inf);
    arma::vec cii_shv = arma::clamp(diag_inv_sh / diag_inv_full, 1.0, 1e12);
    cii_shape_mat.col(j) = cii_shv;
    max_cii_shape[j] = cii_shv.max();
  }

  return Rcpp::List::create(
    Rcpp::Named("fir") = fir_w,
    Rcpp::Named("tir") = tir_w,
    Rcpp::Named("subspace_condition_number") = cond_w,
    Rcpp::Named("max_cii") = max_cii_w,
    Rcpp::Named("cii_matrix") = cii_w_mat,
    Rcpp::Named("max_cii_shape") = max_cii_shape,
    Rcpp::Named("cii_shape_matrix") = cii_shape_mat,
    Rcpp::Named("p_eff") = p_eff,
    Rcpp::Named("unique_mask_groups") = static_cast<int>(n)
  );
}
