subspace_fixture <- function(p = 96L, n = 7L) {
  set.seed(44)
  A <- matrix(runif(p * 3, .05, .95), p, 3,
    dimnames = list(paste0("cg", seq_len(p)), c("A", "B", "C")))
  truth <- matrix(rexp(3 * n), 3, n,
    dimnames = list(colnames(A), paste0("S", seq_len(n))))
  truth <- sweep(truth, 2, colSums(truth), "/")
  B <- A %*% truth
  B[9:16, 2:3] <- NA_real_
  B[33:40, 4] <- NA_real_
  list(A = A, B = B, truth = truth,
    ref = create_reference(A, "toy", "synthetic"))
}

test_that("PCA bitmask caching preserves individual solutions and boundaries", {
  x <- subspace_fixture()
  # Existing fixture has multiple observed masks. Test the public kernel directly.
  A <- x$ref$matrix; B <- x$B[rownames(A), , drop = FALSE]
  g <- cpp_pca_pgnnls_subspace_batch(A, B, min_probes = 20L)
  u <- cpp_pca_pgnnls_subspace_batch(A, B, min_probes = 20L, group_masks = FALSE)
  expect_lte(max(abs(g$estimates - u$estimates), na.rm = TRUE), 1e-12)
  expect_true(g$n_unique_groups <= u$n_unique_groups)
  expect_equal(rowSums(g$estimates), rep(1, ncol(B)), tolerance = 1e-12)
  expect_error(cpp_pca_pgnnls_subspace_batch(A[-1, ], B), "matching")
  f <- deconvolve(B, x$ref, method = "pca_pgnnls", min_probes = 20L)
  rr <- deconvolve(B, x$ref, method = "pca_pgnnls", min_probes = 20L, engine = "R")
  expect_equal(f$estimates, rr$estimates, tolerance = 1e-7)
})

test_that("strict OOB mask uses independent empirical backgrounds and bead counts", {
  ig <- data.frame(Name = 'cg1', AddressA = '1', AddressB = '2')
  ir <- data.frame(Name = 'cg2', AddressA = '3', AddressB = '4')
  ii <- data.frame(Name = 'cg3', AddressA = '5')
  g <- matrix(c(100,100,1,2,100), 5, 1, dimnames = list(as.character(1:5),'s'))
  r <- matrix(c(1,2,100,100,100), 5, 1, dimnames = dimnames(g))
  b <- matrix(5, 5, 1, dimnames = dimnames(g)); b[1,1] <- 2
  local_mocked_bindings(.rg_oob_components = function(x) list(grn=g,red=r,ig=ig,ir=ir,ii=ii,beads=b))
  z <- compute_oob_strict_mask(structure(list(), class='RGChannelSet'))
  expect_identical(as.vector(z), c(TRUE,FALSE,FALSE))
  expect_equal(as.vector(attr(z,'detection_p')), c(0,0,0))
  expect_error(compute_oob_strict_mask(g), 'RGChannelSet')
})

test_that("batch KNN preserves shape and demonstrates cohort dependence", {
  B <- rbind(c(NA,.1,.9), c(.2,.2,.8), c(.8,.8,.2), c(.4,.4,.6))
  dimnames(B) <- list(paste0('cg',1:4),c('anchor','near','far'))
  a <- impute_batch_knn_matrix(B[,1:2,drop=FALSE], k=1L)
  b <- impute_batch_knn_matrix(B[,c(1,3),drop=FALSE], k=1L)
  expect_gt(abs(a[1,1]-b[1,1]), .1)
  expect_identical(dimnames(a), dimnames(B[,1:2]))
  expect_identical(a[-1,], B[-1,1:2])
  expect_true(all(is.finite(impute_batch_knn_matrix(B))))
  B[1,] <- NA; expect_true(all(is.finite(impute_batch_knn_matrix(B))))
})

test_that("simplex OOR variational bound includes the centroid and non-simplex fits", {
  x <- subspace_fixture(); A <- x$ref$matrix
  B <- cbind(x$B, centroid = rowMeans(A), offset = rep(1,nrow(A)),
             arbitrary_finite = seq(-3,4,length.out=nrow(A)))
  s <- simplex_oor_score(A,B)
  expect_true(all(s[is.finite(s)] >= 0 & s[is.finite(s)] <= 1))
  expect_identical(unname(s['centroid']),0)
  f <- deconvolve(x$B,x$ref,method='ols')
  d <- diagnose_oor(x$B,f,x$ref)
  expect_true(all(d$oor_score >= 0 & d$oor_score <= 1))
})

test_that("clustered dual calibration respects unit counts and diagnostic abstention", {
  P <- matrix(.3,40,2,dimnames=list(paste0('s',1:40),c('a','b')))
  Y <- P + .04
  cal <- fit_dual_conformal_calibrator(P,Y,rep(1:20,each=2),null_oor_median=.4)
  expect_equal(cal$n_units,20L)
  new <- P[1:4,,drop=FALSE]; cii <- matrix(1,4,2,dimnames=dimnames(new)); cii[2,1]<-6.1; cii[4,2]<-NA
  z <- predict_dual_conformal_intervals(cal,new,cii_new=cii,p_oor_new=c(1,1,.001,1))
  expect_true(all(z$lower[z$abstained]==0 & z$upper[z$abstained]==1))
  expect_lt(z$width[1,1],1)
  expect_true(z$abstained[2,1] && all(z$abstained[3,]) && z$abstained[4,2])
  small <- fit_dual_conformal_calibrator(P[1:18,],Y[1:18,],1:18,null_oor_median=.4)
  zz <- predict_dual_conformal_intervals(small,new)
  expect_true(all(zz$abstained));expect_true(all(zz$width==1))
  external <- calibrate_point_intervals_conformal(NULL,NULL,pred_test=t(new),calibrator=cal)
  expect_identical(dimnames(external$calibrated_test$lower),dimnames(t(new)))
  expect_error(fit_dual_conformal_calibrator(P,Y,1:40), 'pre-frozen')
  single <- fit_dual_conformal_calibrator(P[,1,drop=FALSE],Y[,1,drop=FALSE],1:40,null_oor_median=.4)
  expect_identical(dim(single$unit_scores),c(40L,1L))
  expect_true(is.finite(single$q_hat))
})

test_that("full TME stoichiometry preserves closure, ratios and inverse mapping", {
  M <- rbind(c(.6,.3,.1), c(.2,.4,.4), c(1,0,0), c(0,.5,.5))
  colnames(M)<-c('Tumor','Tcell','Stroma')
  z<-adjust_tme_for_ploidy(M,tumor_ploidy=c(4,3,2,5))
  expect_equal(rowSums(z),rep(1,4),tolerance=1e-15)
  expect_equal(adjust_tme_for_ploidy(z,tumor_ploidy=c(4,3,2,5),direction='cell_to_dna'),M,tolerance=1e-15)
  expect_gt(z[1,'Tcell'],M[1,'Tcell'])
  expect_equal(unname(z[1,'Tcell']/z[1,'Stroma']),3,tolerance=1e-15)
  expect_true(all(is.na(adjust_tme_for_ploidy(M,tumor_ploidy=c(0,NA,2,5))[1:2,])))
})

test_that("QR EWAS matches ordinary least squares with collinear covariates", {
  x<-seq(-2,2,length.out=30); cov<-cbind(linear=x,constant=1,curve=x^2)
  Y<-rbind(sin(x),cos(x));colnames(Y)<-paste0('s',1:30)
  z<-fast_qr_ewas(Y,x,cov)
  ref<-summary(stats::lm(Y[1,]~x+I(x^2)))$coefficients['x',]
  expect_equal(unname(z$beta[1]),unname(ref[1]),tolerance=1e-12)
  expect_equal(unname(z$se[1]),unname(ref[2]),tolerance=1e-12)
  expect_equal(unname(z$p_value[1]),unname(ref[4]),tolerance=1e-12)
  expect_setequal(z$dropped_covariates,c('linear','constant'))
})
