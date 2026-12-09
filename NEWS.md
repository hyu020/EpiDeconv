# EpiDeconv 2.0.0

* Generalizes the compiled C++17 projected-gradient (`pgnnls`) and reference-PCA (`pca_pgnnls`) observed-subspace solvers to accept non-negative observation precision weights (`weights`, `as_meth_seq_input()`, and `compute_precision_weights()`), unifying binary microarray probe masks with Beta-Binomial empirical-Bayes (`eb_var`) and capped read-coverage (`capped_cov`) weights for sparse bisulfite and enzymatic sequencing methylomes while preserving bitwise backward parity on microarray inputs.
* Adds `read_wgbstools_beta()` backed by a streaming unsigned `uint8` C++17 random-access `.beta` binary reader (`cpp_read_wgbstools_beta_subset()`) for memory-safe locus extraction without whole-genome allocation.
* Extends `diagnose_missingness()` and `simplex_oor_score()` to compute generalized nominal-scaled weighted collinearity inflation ($\mathrm{CII}_{jc}^{(w)}$), depth-normalized shape collinearity ($\mathrm{CII}_{jc}^{\mathrm{shape}}$), weighted Fisher information retention ($\mathrm{FIR}_j^{(w)}$), Kish effective feature counts ($P_{\mathrm{eff}, j}$), and weighted out-of-reference mismatch scores.
* Adds reference column-space orthogonal projection (`orthogonal = TRUE`) in `fit_probe_offset()` so frozen cross-platform probe-residual calibration achieves exact full-reference orthogonality ($A^\top \hat{r}^{\perp} = 0$) and zero full-probe compositional mean shift while canceling mask-dependent platform bias.
* Adds `ploidy_sensitivity_bounds()` for analytical WES-free tumour microenvironment cell-count bounds across plausible malignant ploidy intervals.

# EpiDeconv 1.4.0

* Adds frozen reference-cohort probe-residual subspace calibration (`fit_probe_offset()` and `probe_offset` in `deconvolve()`), passing unclipped residual-adjusted profiles $B_{M_j, j} - \hat{r}_{M_j}$ on each specimen's observed subspace $M_j$ to cancel cross-platform probe offsets without clipping $[0, 1]$ boundary values or coupling test arrays.
* Harmonizes finite-entry subspace mask detection (`std::isfinite`) in `cpp_pca_pgnnls_subspace_batch()` with `cpp_pgnnls_subspace_batch()` so unclipped probe-offset profiles retain identical observation masks and bitwise parity across adaptive, grouped, and ungrouped C++17 kernels.
* Enforces identical downstream EWAS covariate sets across all comparators in asymmetric-missingness benchmarks and pairs matched dropout-drift and FACS-error metrics in two-patient conditioning showcases.

# EpiDeconv 1.3.0

* Adds adaptive C++17 subspace dispatch (`mask_dispatch = "adaptive"`): automatically executes 64-bit equivalence-class grouped factorizations when mask recurrence is high ($|\mathcal{G}| \le 0.5 N$, such as cross-platform 450K/EPICv1/EPICv2 merged cohorts) and switches to zero-churn direct sample-wise C++17 subspace solves under high-entropy missingness ($|\mathcal{G}| > 0.5 N$) with bitwise-identical estimates.
* Eliminates redundant R-layer missingness grouping overhead when compiled C++17 subspace engines execute.
* Refines centroid-normalized out-of-reference (`s_OOR`) documentation and expands EWAS oracle-recovery and asymmetric-missingness validation benchmarks.

# EpiDeconv 1.2.0

* Standardized `EpiDeconv` package namespace, vignettes, citation metadata, and cross-platform CI workflows (`https://github.com/hyu020/EpiDeconv`).

# EpiDeconv 1.0.0 (initial framework release)

* Adds a C++17 reference-only PCA solver with observed-bitmask SVD reuse and independent per-sample stopping rules.
* Adds strict local OOB/bead-count masking and a deterministic batch KNN comparator.
* Adds participant-clustered dual CII/OOR calibration, frozen deployment intervals and explicit unit-count/diagnostic abstention.
* Adds full-composition bidirectional tumour/immune ploidy conversion and a QR EWAS engine.
* Adds offline native IDAT arrival evaluations, cross-cohort interval transport analyses and publication source tables.
* Preserves the existing object classes and six analytical modules.
