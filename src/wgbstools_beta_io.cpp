#include <RcppArmadillo.h>
#include <fstream>
#include <vector>
#include <string>
#include <cstdint>
#include <algorithm>
#include <numeric>

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]

//' Random-access reader for wgbstools binary .beta files (uint8 m, uint8 cov pairs)
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::List cpp_read_wgbstools_beta_subset(const Rcpp::CharacterVector& paths,
                                          const Rcpp::IntegerVector& cpg_indices_1based) {
  const int n_files = paths.size();
  const int n_loci = cpg_indices_1based.size();
  if (n_files < 1) Rcpp::stop("paths must contain at least one file path.");
  if (n_loci < 1) Rcpp::stop("cpg_indices_1based must contain at least one 1-based CpG index.");

  int max_idx = 0;
  for (int i = 0; i < n_loci; ++i) {
    const int idx = cpg_indices_1based[i];
    if (Rcpp::IntegerVector::is_na(idx) || idx < 1) {
      Rcpp::stop("All cpg_indices_1based values must be finite positive integers >= 1.");
    }
    if (idx > max_idx) max_idx = idx;
  }

  std::vector<int> ord(n_loci);
  std::iota(ord.begin(), ord.end(), 0);
  std::sort(ord.begin(), ord.end(), [&](int a, int b) {
    return cpg_indices_1based[a] < cpg_indices_1based[b];
  });

  Rcpp::IntegerMatrix M_out(n_loci, n_files);
  Rcpp::IntegerMatrix Cov_out(n_loci, n_files);

  for (int f = 0; f < n_files; ++f) {
    if ((f & 15) == 0) Rcpp::checkUserInterrupt();
    if (Rcpp::CharacterVector::is_na(paths[f])) {
      Rcpp::stop("paths must not contain NA entries.");
    }
    const std::string fp = Rcpp::as<std::string>(paths[f]);
    std::ifstream ifs(fp, std::ios::binary | std::ios::ate);
    if (!ifs.is_open()) {
      Rcpp::stop("Cannot open wgbstools .beta file: " + fp);
    }
    const std::streamoff fsize = ifs.tellg();
    if (fsize < 2 || (fsize % 2) != 0) {
      Rcpp::stop("Invalid .beta file byte size (must be positive and even): " + fp);
    }
    const std::streamoff max_needed = static_cast<std::streamoff>(max_idx) * 2;
    if (max_needed > fsize) {
      Rcpp::stop("Requested 1-based CpG index exceeds total CpG records in file: " + fp);
    }

    int prev_idx = -1;
    uint8_t prev_buf[2] = {0u, 0u};
    for (int k = 0; k < n_loci; ++k) {
      const int row_pos = ord[k];
      const int cpg_idx = cpg_indices_1based[row_pos];
      if (cpg_idx != prev_idx) {
        const std::streamoff byte_off = static_cast<std::streamoff>(cpg_idx - 1) * 2;
        ifs.seekg(byte_off, std::ios::beg);
        ifs.read(reinterpret_cast<char*>(prev_buf), 2);
        if (!ifs) {
          Rcpp::stop("Unexpected I/O failure reading .beta file: " + fp);
        }
        prev_idx = cpg_idx;
      }
      M_out(row_pos, f) = static_cast<int>(prev_buf[0]);
      Cov_out(row_pos, f) = static_cast<int>(prev_buf[1]);
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("methylated") = M_out,
    Rcpp::Named("coverage") = Cov_out
  );
}
