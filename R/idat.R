.gunzip_idat <- function(source, destination, chunk_size = 8L * 1024L * 1024L) {
  input <- gzfile(source, open = "rb")
  on.exit(close(input), add = TRUE)
  output <- file(destination, open = "wb")
  on.exit(close(output), add = TRUE)
  repeat {
    block <- readBin(input, what = "raw", n = chunk_size)
    if (!length(block)) break
    writeBin(block, output)
  }
  destination
}

.idat_pairs <- function(path, recursive = TRUE) {
  files <- list.files(path, pattern = "_(Grn|Red)\\.idat(\\.gz)?$",
                      recursive = recursive, full.names = TRUE, ignore.case = TRUE)
  if (!length(files)) stop("No red/green IDAT files were found.", call. = FALSE)
  base <- sub("_(Grn|Red)\\.idat(\\.gz)?$", "", basename(files), ignore.case = TRUE)
  channel <- sub("^.*_(Grn|Red)\\.idat(\\.gz)?$", "\\1", basename(files), ignore.case = TRUE)
  compressed <- grepl("\\.gz$", files, ignore.case = TRUE)
  manifest <- data.frame(file = files, basename = base, channel = channel,
                         compressed = compressed, stringsAsFactors = FALSE)
  key <- paste(tolower(manifest$basename), tolower(manifest$channel), sep = "|")
  groups <- split(seq_len(nrow(manifest)), key)
  keep <- vapply(groups, function(idx) {
    if (length(idx) == 1L) return(idx)
    stems <- sub("\\.gz$", "", normalizePath(manifest$file[idx], winslash = "/"),
                 ignore.case = TRUE)
    if (length(unique(tolower(stems))) != 1L) {
      stop("Duplicate IDAT basenames were found in different directories: ",
           manifest$basename[idx[[1L]]], call. = FALSE)
    }
    idx[which.min(manifest$compressed[idx])]
  }, integer(1))
  manifest <- manifest[sort(keep), , drop = FALSE]
  tab <- table(manifest$basename, tolower(manifest$channel))
  good <- ncol(tab) == 2L && all(tab[, c("grn", "red"), drop = FALSE] == 1L)
  if (!good) stop("IDAT red/green channels are not uniquely paired for every array.", call. = FALSE)
  manifest
}

#' Read an Illumina methylation IDAT directory
#' @param path Directory containing paired red and green IDAT files.
#' @param recursive Search subdirectories.
#' @param decompress Automatically decompress `.idat.gz` files into `cache_dir`.
#' @param cache_dir Directory for decompressed IDAT files.
#' @param extended Return an extended minfi RGChannelSet.
#' @return A minfi RGChannelSet with an `idat_manifest` attribute.
#' @export
read_idat <- function(path, recursive = TRUE, decompress = TRUE,
                      cache_dir = tempfile("epideconv_idat_"), extended = TRUE) {
  if (!requireNamespace("minfi", quietly = TRUE)) {
    stop("read_idat() requires the Bioconductor package minfi.", call. = FALSE)
  }
  if (!dir.exists(path)) stop("IDAT directory does not exist: ", path, call. = FALSE)
  manifest <- .idat_pairs(path, recursive)
  read_path <- path
  read_recursive <- recursive
  if (any(manifest$compressed)) {
    if (!decompress) {
      stop("Compressed .idat.gz files require decompress = TRUE.", call. = FALSE)
    }
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    for (src in manifest$file) {
      dest <- file.path(cache_dir, sub("\\.gz$", "", basename(src), ignore.case = TRUE))
      if (grepl("\\.gz$", src, ignore.case = TRUE)) {
        if (!file.exists(dest) || file.info(dest)$size == 0) .gunzip_idat(src, dest)
      } else {
        if (!file.exists(dest) && !isTRUE(file.copy(src, dest))) {
          stop("Failed to stage IDAT file: ", src, call. = FALSE)
        }
      }
    }
    read_path <- cache_dir
    read_recursive <- FALSE
  }
  rg <- minfi::read.metharray.exp(base = read_path, recursive = read_recursive,
                                  extended = extended, force = TRUE)
  attr(rg, "idat_manifest") <- manifest
  rg
}

#' Preprocess Illumina methylation IDAT intensities
#' @param rg A minfi RGChannelSet.
#' @param method `noob`, `funnorm`, or `raw`.
#' @param detection_cutoff Detection P-value cutoff used for QC.
#' @param mask_method Detection masking method; strict OOB also applies bead counts.
#' @param oob_cutoff Strict OOB detection threshold.
#' @param min_beads Minimum strict-mask bead count.
#' @param filter_failed Set failed beta values to missing.
#' @return A list containing standardized input, detection P values, QC, and the processed minfi object.
#' @export
preprocess_idat <- function(rg, method = c("noob", "funnorm", "raw"),
                            detection_cutoff = 0.01, filter_failed = TRUE,
                            mask_method = c("minfi_detP", "oob_strict"),
                            oob_cutoff = 0.05, min_beads = 3L) {
  if (!requireNamespace("minfi", quietly = TRUE)) {
    stop("preprocess_idat() requires the Bioconductor package minfi.", call. = FALSE)
  }
  method <- match.arg(method)
  mask_method <- match.arg(mask_method)
  strict_mask <- if (mask_method == "oob_strict") compute_oob_strict_mask(rg, oob_cutoff, min_beads) else NULL
  detp <- if (is.null(strict_mask)) minfi::detectionP(rg) else attr(strict_mask, "detection_p")
  processed <- switch(method,
    noob = minfi::preprocessNoob(rg),
    funnorm = minfi::preprocessFunnorm(rg),
    raw = minfi::preprocessRaw(rg)
  )
  beta <- minfi::getBeta(processed)
  if (length(detection_cutoff) != 1L || !is.finite(detection_cutoff) ||
      detection_cutoff <= 0 || detection_cutoff >= 1) {
    stop("detection_cutoff must lie in (0, 1).", call. = FALSE)
  }
  if (!all(rownames(beta) %in% rownames(detp)) ||
      !all(colnames(beta) %in% colnames(detp))) {
    stop("Detection P values cannot be aligned to the processed beta matrix.", call. = FALSE)
  }
  detp_aligned <- detp[rownames(beta), colnames(beta), drop = FALSE]
  cutoff <- if (mask_method == "oob_strict") oob_cutoff else detection_cutoff
  mask <- if (is.null(strict_mask)) !is.finite(detp_aligned) | detp_aligned > cutoff else
    strict_mask[rownames(beta), colnames(beta), drop = FALSE]
  if (filter_failed) beta[mask] <- NA_real_
  ann <- minfi::annotation(rg)
  platform <- switch(unname(ann[["array"]]),
    IlluminaHumanMethylation450k = "450K",
    IlluminaHumanMethylationEPIC = "EPICv1",
    IlluminaHumanMethylationEPICv2 = "EPICv2",
    "unknown"
  )
  qc <- data.frame(
    sample_id = colnames(detp),
    failed_detection = colSums(mask),
    failed_fraction = colMeans(mask),
    stringsAsFactors = FALSE
  )
  collapsed_beta <- harmonize_probes(beta, strategy = "best_detection", detection_p = detp_aligned)
  input <- read_methylation(collapsed_beta, platform = platform, harmonize = FALSE)
  detection_p <- harmonize_probes(detp_aligned, strategy = "min", normalize_ids = TRUE)
  attr(detection_p, "probe_harmonization") <- NULL
  if (!identical(rownames(detection_p), rownames(input$beta)) ||
      !identical(colnames(detection_p), colnames(input$beta))) {
    stop("Harmonized detection P values do not match harmonized beta values.", call. = FALSE)
  }
  structure(list(
    input = input,
    detection_p = detection_p, detection_p_raw = detp, qc = qc, processed = processed,
    preprocessing = method, detection_cutoff = cutoff, mask_method = mask_method,
    mask_raw = mask,
    annotation = ann
  ), class = "MethArrayPreprocess")
}

#' One-step IDAT preprocessing and deconvolution
#' @param path IDAT directory.
#' @param reference MethReference object.
#' @param methods Methods passed to `deconvolve_many()`.
#' @param preprocessing minfi preprocessing method.
#' @param ... Additional arguments passed to `deconvolve_many()`.
#' @return A list with preprocessing results and standardized deconvolution results.
#' @export
deconvolve_idat <- function(path, reference,
                            methods = c("pgnnls", "epidish_rpc", "epidish_cp"),
                            preprocessing = c("noob", "funnorm", "raw"), ...) {
  preprocessing <- match.arg(preprocessing)
  rg <- read_idat(path)
  prep <- preprocess_idat(rg, method = preprocessing)
  fits <- deconvolve_many(prep$input, reference, methods = methods, ...)
  structure(list(preprocessing = prep, results = fits),
            class = "MethIDATDeconvolution")
}

#' Native FlowSorted/Houseman IDAT workflow
#'
#' Runs the IDOL-enabled `estimateCellCounts2()` workflow on an IDAT directory.
#' Its reference RGChannelSet is not redistributed by EpiDeconv. To keep
#' execution reproducible, pass a locally cached `referenceset`; runtime
#' ExperimentHub retrieval occurs only when `allow_download = TRUE`.
#'
#' @param path Directory containing paired IDAT files.
#' @param referenceset Optional local FlowSorted reference RGChannelSet.
#' @param allow_download Permit the upstream function to retrieve its reference
#'   from ExperimentHub when `referenceset` is NULL.
#' @param composite_cell_type Composite tissue passed upstream.
#' @param process_method Upstream preprocessing method.
#' @param probe_select Upstream probe-selection mode.
#' @param cell_types Cell types returned by the upstream method.
#' @param reference_platform Platform of the upstream reference.
#' @param cache_dir Directory used to stage compressed IDAT files.
#' @param ... Additional arguments passed to `estimateCellCounts2()`.
#' @return A MethNativeDeconvResult containing cell-by-sample estimates and the
#'   original upstream result.
#' @export
deconvolve_houseman_idat <- function(
    path, referenceset = NULL, allow_download = FALSE,
    composite_cell_type = "Blood", process_method = "preprocessNoob",
    probe_select = "IDOL",
    cell_types = c("CD8T", "CD4T", "NK", "Bcell", "Mono", "Neu"),
    reference_platform = "IlluminaHumanMethylationEPIC",
    cache_dir = tempfile("epideconv_houseman_idat_"), ...) {
  if (!requireNamespace("FlowSorted.Blood.EPIC", quietly = TRUE)) {
    stop("deconvolve_houseman_idat() requires FlowSorted.Blood.EPIC.",
         call. = FALSE)
  }
  if (is.null(referenceset) && !isTRUE(allow_download)) {
    stop(
      "A local referenceset is required unless allow_download = TRUE. ",
      "This prevents an implicit ExperimentHub network request.",
      call. = FALSE
    )
  }
  rg <- read_idat(path, cache_dir = cache_dir)
  upstream_fun <- FlowSorted.Blood.EPIC::estimateCellCounts2
  # Some upstream releases omit the replacement generic from their imports.
  compatibility_env <- new.env(parent = environment(upstream_fun))
  compatibility_env[["colData<-"]] <- getExportedValue("SummarizedExperiment", "colData<-")
  environment(upstream_fun) <- compatibility_env
  reference_arg <- referenceset
  if (inherits(referenceset, c("RGChannelSet", "RGChannelSetExtended", "MethylSet"))) {
    compatibility_env$epideconv_local_reference <- referenceset
    reference_arg <- "epideconv_local_reference"
  }
  start <- proc.time()[[3L]]
  upstream <- upstream_fun(
    rgSet = rg, compositeCellType = composite_cell_type,
    processMethod = process_method, probeSelect = probe_select,
    cellTypes = cell_types, referencePlatform = reference_platform,
    referenceset = reference_arg, returnAll = FALSE, ...
  )
  runtime <- proc.time()[[3L]] - start
  proportions <- if (is.list(upstream) && !is.null(upstream$prop)) upstream$prop else upstream
  estimates <- t(as.matrix(proportions))
  if (!length(estimates) || is.null(rownames(estimates)) ||
      is.null(colnames(estimates))) {
    stop("The upstream Houseman workflow returned an invalid estimate matrix.",
         call. = FALSE)
  }
  structure(list(
    estimates = estimates, method = "houseman_idol",
    backend = "FlowSorted.Blood.EPIC::estimateCellCounts2",
    backend_version = as.character(utils::packageVersion("FlowSorted.Blood.EPIC")),
    runtime_seconds = runtime, platform = reference_platform,
    process_method = process_method, probe_select = probe_select,
    upstream_result = upstream, call = match.call()
  ), class = "MethNativeDeconvResult")
}
