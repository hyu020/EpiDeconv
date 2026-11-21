idat_dir <- Sys.getenv("EPIDECONVHUB_IDAT_TEST_DIR")
reference_file <- Sys.getenv("EPIDECONVHUB_IDAT_TEST_REFERENCE")
if (!nzchar(idat_dir) || !nzchar(reference_file)) {
  stop("Set EPIDECONVHUB_IDAT_TEST_DIR and EPIDECONVHUB_IDAT_TEST_REFERENCE.")
}

reference_matrix <- as.matrix(utils::read.delim(
  reference_file, row.names = 1L, check.names = FALSE
))
reference <- EpiDeconvHub::create_reference(
  reference_matrix, id = "local-idat-integration",
  tissue = "adult blood", platform = "EPICv1"
)
result <- EpiDeconvHub::deconvolve_idat(
  idat_dir, reference, methods = c("pgnnls", "bvls"),
  preprocessing = "noob", min_probes = 50L
)
stopifnot(
  inherits(result, "MethIDATDeconvolution"),
  all(vapply(result$results, inherits, logical(1), "MethDeconvResult")),
  all(abs(vapply(result$results, function(x) sum(x$estimates[, 1L]),
                 numeric(1)) - 1) < 1e-8)
)
message("IDAT_INTEGRATION_OK")
