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
                      cache_dir = tempfile("epideconvhub_idat_"), extended = TRUE) {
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
#' @param filter_failed Set failed beta values to missing.
#' @return A list containing standardized input, detection P values, QC, and the processed minfi object.
#' @export
preprocess_idat <- function(rg, method = c("noob", "funnorm", "raw"),
                            detection_cutoff = 0.01, filter_failed = TRUE) {
  if (!requireNamespace("minfi", quietly = TRUE)) {
    stop("preprocess_idat() requires the Bioconductor package minfi.", call. = FALSE)
  }
  method <- match.arg(method)
  detp <- minfi::detectionP(rg)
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
  if (filter_failed) beta[is.finite(detp_aligned) & detp_aligned > detection_cutoff] <- NA_real_
  ann <- minfi::annotation(rg)
  platform <- switch(unname(ann[["array"]]),
    IlluminaHumanMethylation450k = "450K",
    IlluminaHumanMethylationEPIC = "EPICv1",
    IlluminaHumanMethylationEPICv2 = "EPICv2",
    "unknown"
  )
  qc <- data.frame(
    sample_id = colnames(detp),
    failed_detection = colSums(detp > detection_cutoff, na.rm = TRUE),
    failed_fraction = colMeans(detp > detection_cutoff, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
  input <- read_methylation(beta, platform = platform)
  detection_p <- harmonize_probes(detp_aligned, strategy = "min", normalize_ids = TRUE)
  attr(detection_p, "probe_harmonization") <- NULL
  if (!identical(rownames(detection_p), rownames(input$beta)) ||
      !identical(colnames(detection_p), colnames(input$beta))) {
    stop("Harmonized detection P values do not match harmonized beta values.", call. = FALSE)
  }
  structure(list(
    input = input,
    detection_p = detection_p, detection_p_raw = detp, qc = qc, processed = processed,
    preprocessing = method, detection_cutoff = detection_cutoff,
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
