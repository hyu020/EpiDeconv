#include <RcppArmadillo.h>
#include <unordered_map>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]

namespace {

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
  arma::mat gram = A_sub.t() * A_sub;
  arma::mat rhs(A_sub.n_cols, B_sub.n_cols);
  for (arma::uword j = 0; j < B_sub.n_cols; ++j) rhs.col(j) = A_sub.t() * B_sub.col(j);
  arma::vec eigval;
  arma::eig_sym(eigval, gram);
  const double lipschitz = std::max(eigval.max(), 1e-12);

  arma::mat X(k, m, arma::fill::zeros);
  if (sum_to_one) {
    X.fill(1.0 / static_cast<double>(k));
  }
  arma::mat Y = X;
  double t_old = 1.0;

  iter_out.set_size(m);
  iter_out.fill(max_iter);
  conv_out.set_size(m);
  conv_out.zeros();
  pg_out.set_size(m);
  pg_out.fill(arma::datum::inf);

  for (int iter = 1; iter <= max_iter; ++iter) {
    arma::mat grad(Y.n_rows, Y.n_cols);
    for (arma::uword j = 0; j < Y.n_cols; ++j) grad.col(j) = gram * Y.col(j) - rhs.col(j);
    arma::mat candidate = Y - grad / lipschitz;
    arma::mat Xnew(k, m);

    for (arma::uword j = 0; j < m; ++j) {
      if (conv_out(j) == 1u) {
        Xnew.col(j) = X.col(j);
        continue;
      }
      Xnew.col(j) = sum_to_one
        ? project_unit_simplex_cpp(candidate.col(j))
        : arma::clamp(candidate.col(j), 0.0, arma::datum::inf);

      const arma::vec grad_new = gram * Xnew.col(j) - rhs.col(j);
      const arma::vec stationary = sum_to_one
        ? project_unit_simplex_cpp(Xnew.col(j) - grad_new / lipschitz)
        : arma::clamp(Xnew.col(j) - grad_new / lipschitz, 0.0, arma::datum::inf);

      pg_out(j) = arma::abs(stationary - Xnew.col(j)).max();
      const double scale = 1.0 + arma::abs(Xnew.col(j)).max();
      if (pg_out(j) <= tol * scale) {
        conv_out(j) = 1u;
        iter_out(j) = iter;
      }
    }

    const double t_new = (1.0 + std::sqrt(1.0 + 4.0 * t_old * t_old)) / 2.0;
    Y = Xnew + ((t_old - 1.0) / t_new) * (Xnew - X);
    X = Xnew;
    t_old = t_new;

    if (arma::all(conv_out == 1u)) {
      break;
    }
  }

  X_out = X;
  arma::mat resid = B_sub - A_sub * X;
  rmse_out.set_size(m);
  for (arma::uword j = 0; j < m; ++j) {
    rmse_out(j) = std::sqrt(arma::mean(arma::square(resid.col(j))));
  }
}

std::string build_bitmask_key(const arma::vec& col_vec, arma::uvec& finite_idx) {
  const arma::uword p = col_vec.n_elem;
  const arma::uword n_bytes = (p + 7u) / 8u;
  std::string key(n_bytes, '\0');
  std::vector<arma::uword> idx;
  idx.reserve(p);
  for (arma::uword i = 0; i < p; ++i) {
    if (std::isfinite(col_vec(i))) {
      key[i >> 3u] |= static_cast<char>(1u << (i & 7u));
      idx.push_back(i);
    }
  }
  finite_idx = arma::uvec(idx);
  return key;
}

} // namespace

//' Bitmask-grouped NA-aware subspace pGNNLS batch solver
//'
//' Partitions samples by exact finite-probe bitmask and solves each unique
//' observed-probe subspace in compiled C++17 batch operations without
//' imputation or cohort-wide probe deletion. Guarantees machine-precision
//' sample invariance regardless of cohort composition.
//'
//' @param A Complete reference matrix (probes x cell_types).
//' @param B Sample beta matrix (probes x samples), permitting NA/NaN entries.
//' @param total_ref_probes Total probe count in the unaligned reference (for retention).
//' @param min_probes Minimum observed probes required per sample.
//' @param min_retention Minimum fraction of total_ref_probes required per sample.
//' @param sum_to_one Project iterates onto the unit probability simplex.
//' @param tol Stationarity residual tolerance.
//' @param max_iter Maximum FISTA iterations.
//' @return List containing estimates, residual_rmse, iterations, converged,
//'   projected_gradient, observed_probes, sample_retention, group_count, and status.
// [[Rcpp::export]]
Rcpp::List cpp_pgnnls_subspace_batch(const arma::mat& A,
                                     const arma::mat& B,
                                     const int total_ref_probes,
                                     const int min_probes = 50,
                                     const double min_retention = 0.5,
                                     const bool sum_to_one = true,
                                     const double tol = 1e-8,
                                     const int max_iter = 5000) {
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

  struct MaskGroup {
    arma::uvec probe_idx;
    std::vector<arma::uword> sample_cols;
  };
  std::unordered_map<std::string, std::size_t> key_to_group;
  std::vector<MaskGroup> groups;
  groups.reserve(std::min<arma::uword>(n, 64u));

  for (arma::uword j = 0; j < n; ++j) {
    arma::uvec fidx;
    std::string key = build_bitmask_key(B.col(j), fidx);
    const int p_obs = static_cast<int>(fidx.n_elem);
    const double ret = static_cast<double>(p_obs) / static_cast<double>(total_ref_probes);
    observed_probes[j] = p_obs;
    sample_retention[j] = ret;

    if (p_obs < min_probes || ret < min_retention) {
      status[j] = (p_obs < min_probes) ? "INSUFFICIENT_OBSERVED_PROBES"
                                       : "LOW_SAMPLE_PROBE_RETENTION";
      continue;
    }
    auto it = key_to_group.find(key);
    if (it == key_to_group.end()) {
      key_to_group[key] = groups.size();
      MaskGroup mg;
      mg.probe_idx = std::move(fidx);
      mg.sample_cols.push_back(j);
      groups.push_back(std::move(mg));
    } else {
      groups[it->second].sample_cols.push_back(j);
    }
  }

  for (const auto& grp : groups) {
    arma::uvec scol(grp.sample_cols);
    arma::mat A_sub = A.rows(grp.probe_idx);
    arma::mat B_sub = B.submat(grp.probe_idx, scol);

    arma::mat X_grp;
    arma::ivec iter_grp;
    arma::uvec conv_grp;
    arma::vec pg_grp;
    arma::vec rmse_grp;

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

  return Rcpp::List::create(
    Rcpp::Named("estimates") = estimates,
    Rcpp::Named("residual_rmse") = residual_rmse,
    Rcpp::Named("iterations") = iterations,
    Rcpp::Named("converged") = converged,
    Rcpp::Named("projected_gradient") = projected_gradient,
    Rcpp::Named("observed_probes") = observed_probes,
    Rcpp::Named("sample_retention") = sample_retention,
    Rcpp::Named("unique_mask_groups") = static_cast<int>(groups.size()),
    Rcpp::Named("status") = status
  );
}

//' Compute per-sample Fisher Information Retention (FIR) and Cell-Specific Identifiability Inflation (CII)
//'
//' Quantifies exact subspace information loss caused by sample-specific missing
//' CpGs without using outcome truth.
//'
//' @param A Complete aligned reference matrix (probes x cell_types).
//' @param B Aligned beta matrix (probes x samples), permitting NA/NaN entries.
//' @param ridge Small diagonal stabilization for Gram inversion (default 1e-10).
//' @return List with sample metrics (`fir`, `tir`, `subspace_condition_number`,
//'   `max_cii`) and cell-by-sample matrix `cii_matrix`.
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

  Rcpp::NumericVector fir(n, NA_REAL);
  Rcpp::NumericVector tir(n, NA_REAL);
  Rcpp::NumericVector cond_num(n, NA_REAL);
  Rcpp::NumericVector max_cii(n, NA_REAL);
  arma::mat cii_mat(k, n, arma::fill::value(NA_REAL));

  struct DiagCache {
    double fir_val;
    double tir_val;
    double cond_val;
    double max_cii_val;
    arma::vec cii_vec;
  };
  std::unordered_map<std::string, DiagCache> cache;

  for (arma::uword j = 0; j < n; ++j) {
    arma::uvec fidx;
    std::string key = build_bitmask_key(B.col(j), fidx);
    if (fidx.n_elem < k) {
      continue;
    }
    auto it = cache.find(key);
    if (it == cache.end()) {
      arma::mat As = A.rows(fidx);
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

      DiagCache dc{fir_v, tir_v, cond_v, cii_v.max(), cii_v};
      it = cache.emplace(std::move(key), std::move(dc)).first;
    }
    fir[j] = it->second.fir_val;
    tir[j] = it->second.tir_val;
    cond_num[j] = it->second.cond_val;
    max_cii[j] = it->second.max_cii_val;
    cii_mat.col(j) = it->second.cii_vec;
  }

  return Rcpp::List::create(
    Rcpp::Named("fir") = fir,
    Rcpp::Named("tir") = tir,
    Rcpp::Named("subspace_condition_number") = cond_num,
    Rcpp::Named("max_cii") = max_cii,
    Rcpp::Named("cii_matrix") = cii_mat,
    Rcpp::Named("unique_mask_groups") = static_cast<int>(cache.size())
  );
}
