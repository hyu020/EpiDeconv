test_that("single leading configuration stays inside the requested scope", {
  x <- v05_fixture(); f <- deconvolve(x$B, x$ref)
  other <- f; other$estimates <- f$estimates * .9
  r <- data.frame(config_id=c("a","b"), reference_id=c("r1","r2"),
    eligible=TRUE, near_tie=c(TRUE,FALSE), probe_retention=1,
    median_fir=1, median_max_cii=1, residual_rmse=.1)
  s <- structure(list(ranking=r,selected_result=f,
    all_results=list(a=f,b=other),abstained=FALSE),class="MethConfigSelection")
  e <- ensemble_admissible_configurations(s,weighting="equal")
  expect_identical(e$constituent_configs,"a")
  s$ranking$near_tie <- FALSE
  expect_identical(ensemble_admissible_configurations(s)$constituent_configs,"a")
  s$ranking$near_tie <- c(TRUE,FALSE)
  expect_equal(e$estimates,f$estimates,tolerance=1e-10)
  expect_true(all(is.na(e$residual_rmse)))
  expect_null(e$diagnostics)
  expect_length(e$constituent_diagnostics,1)
  expect_error(diagnose_oor(x$B,e,x$ref),"constituent")
  expect_error(diagnose_oor_comparators(x$B,e,x$ref),"constituent")
  s$ranking$near_tie <- TRUE
  rownames(other$estimates)[rownames(other$estimates)=="CD4T"] <- "CD4Tnv"
  s$all_results$b <- other
  e <- ensemble_admissible_configurations(s,weighting="equal")
  expect_identical(e$constituent_configs,"a")
})

test_that("EWAS named inputs align by identity rather than incidental order", {
  set.seed(52); n<-40; ids<-paste0("person",1:n)
  Y<-matrix(rnorm(n*10),10,n,dimnames=list(paste0("cg",1:10),ids))
  ex<-setNames(rnorm(n),ids)
  cells<-matrix(runif(n),n,1,dimnames=list(ids,"cell"))
  base<-matrix(numeric(),n,0,dimnames=list(ids,NULL))
  z<-evaluate_ewas_missingness_stability(Y,ex,base,cells,
    list(reordered=cells[n:1,,drop=FALSE]))
  expect_equal(z$max_covariate_drift,0)
  expect_equal(z$fdr_flip_count,0)
  bad<-cells;rownames(bad)[1]<-"unmatched"
  expect_error(evaluate_ewas_missingness_stability(Y,ex,base,cells,list(bad=bad)),"identifiers")
})

test_that("a failed array does not discard a configuration's usable samples", {
  x<-v05_fixture(); B<-cbind(x$B,failed=NA_real_)
  rec<-recommend_configuration(B,x$ref,methods="pgnnls",tissue="adult blood")
  s<-select_best_configuration(B,x$ref,rec)
  expect_false(s$abstained)
  expect_false(tail(s$selected_result$selection_sample_eligible,1))
  e<-ensemble_admissible_configurations(s)
  expect_true(all(is.na(e$estimates[,"failed"])))
  expect_true(all(is.finite(e$estimates[,colnames(x$B)])))
})
