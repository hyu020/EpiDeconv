.html_escape <- function(x) {
  x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  gsub('"', "&quot;", x, fixed = TRUE)
}

.html_table <- function(x, digits = 4L, max_rows = 200L) {
  x <- as.data.frame(x, check.names = FALSE)
  if (nrow(x) > max_rows) x <- x[seq_len(max_rows), , drop = FALSE]
  x[] <- lapply(x, function(z) if (is.numeric(z)) format(signif(z, digits), trim = TRUE) else .html_escape(z))
  header <- paste0("<th>", .html_escape(names(x)), "</th>", collapse = "")
  rows <- apply(x, 1L, function(row) paste0("<tr><td>", paste(row, collapse = "</td><td>"), "</td></tr>"))
  paste0("<table><thead><tr>", header, "</tr></thead><tbody>", paste(rows, collapse = "\n"), "</tbody></table>")
}

#' Write a self-contained deconvolution quality-control report
#'
#' @param result A `MethDeconvResult`.
#' @param reference The fitted `MethReference`.
#' @param file Destination HTML path.
#' @param input Optional input matrix for scale-free OOR diagnostics.
#' @param recommendations Optional recommendation table.
#' @param title Report title.
#' @param oor_calibration Optional compatible reference-internal OOR scores.
#' @return Normalized report path, invisibly.
#' @export
write_qc_report <- function(result, reference, file, input = NULL,
                            recommendations = NULL,
                            title = "EpiDeconvHub quality-control report",
                            oor_calibration = NULL) {
  if (!inherits(result, "MethDeconvResult")) stop("result must be a MethDeconvResult.", call. = FALSE)
  if (!inherits(reference, "MethReference")) stop("reference must be a MethReference.", call. = FALSE)
  diag <- diagnose_deconvolution(result, reference)
  finite_vif <- diag$reference_vif[is.finite(diag$reference_vif)]
  max_vif <- if (length(finite_vif)) max(finite_vif) else NA_real_
  fractions <- data.frame(cell_type = rownames(result$estimates), result$estimates,
                          check.names = FALSE)
  summary <- data.frame(
    field = c("Method", "Reference", "Samples", "Common probes", "Probe retention",
              "Runtime seconds", "Condition number", "Maximum VIF", "Warnings"),
    value = c(result$method, reference$id, ncol(result$estimates), length(result$common_probes),
              result$probe_retention, result$runtime_seconds, diag$reference_condition_number,
              max_vif, paste(diag$warnings, collapse = "; ")),
    stringsAsFactors = FALSE
  )
  residual <- data.frame(sample_id = names(result$residual_rmse),
                         residual_rmse = unname(result$residual_rmse),
                         sum_to_one_error = unname(diag$sum_to_one_error),
                         cohort_relative_oor_z = unname(diag$oor_residual_z))
  if (!is.null(input)) {
    residual <- merge(residual, diagnose_oor(input, result, reference,
      calibration = oor_calibration), by = "sample_id", all = TRUE)
  }
  missingness <- result$missingness_diagnostics
  if (is.null(missingness) && !is.null(input)) {
    missingness <- diagnose_missingness(input, reference)
  }
  missingness_html <- if (is.null(missingness)) "<p>Not supplied.</p>" else
    .html_table(missingness$sample_summary)
  recommendation_html <- if (is.null(recommendations)) "<p>Not supplied.</p>" else .html_table(recommendations)
  hmd_html <- if (!identical(result$method, "hmd")) character() else c(
    "<h2>HMD hierarchy and reporting</h2>",
    "<p>Raw allocations are model profile contributions. Reporting thresholds, physical quantification and numerical feasibility are separate.</p>",
    paste0("<p>Reporting: ", .html_escape(result$reporting_status),
           "; denominator: ", .html_escape(result$denominator), "</p>"),
    "<details open><summary>Fixed parent masses</summary>",
    .html_table(data.frame(parent = rownames(result$parent_estimates), result$parent_estimates)), "</details>",
    "<details open><summary>Unresolved model mass after reporting gates</summary>",
    .html_table(data.frame(parent = rownames(result$unresolved_mass), result$unresolved_mass)), "</details>",
    "<details><summary>Numerical diagnostics</summary>", .html_table(result$numerical_diagnostics), "</details>",
    "<details><summary>Node values, units, states and flags</summary>", .html_table(result$node_results), "</details>"
  )
  html <- c(
    "<!doctype html><html><head><meta charset='utf-8'>",
    paste0("<title>", .html_escape(title), "</title>"),
    "<style>body{font-family:Arial,sans-serif;margin:2rem;color:#222}h1{color:#0072B2}h2{border-bottom:2px solid #ddd;padding-bottom:.3rem}table{border-collapse:collapse;width:100%;font-size:.85rem}th,td{border:1px solid #ddd;padding:.35rem;text-align:left}th{background:#eaf3f8;position:sticky;top:0}details{margin:1rem 0;padding:.6rem;border:1px solid #ccc;border-radius:5px}summary{font-weight:bold;cursor:pointer}.warn{background:#fff3d6;padding:.7rem;border-left:4px solid #e69f00}</style>",
    "</head><body>", paste0("<h1>", .html_escape(title), "</h1>"),
    paste0("<p>Generated: ", .html_escape(Sys.time()), "</p>"),
    if (length(diag$warnings)) paste0("<div class='warn'><b>Warnings:</b> ", .html_escape(paste(diag$warnings, collapse = "; ")), "</div>") else "<p>No diagnostic warnings.</p>",
    "<h2>Run summary</h2>", .html_table(summary),
    if (identical(result$method, "hmd")) "<details open><summary>Ungated model profile contributions</summary>" else
      "<details open><summary>Estimated cell fractions</summary>", .html_table(fractions), "</details>",
    hmd_html,
    "<details><summary>Residual and OOR diagnostics</summary>", .html_table(residual), "</details>",
    "<details><summary>Observed-subspace FIR and CII</summary>", missingness_html, "</details>",
    "<details><summary>Reference VIF</summary>", .html_table(data.frame(cell_type = names(diag$reference_vif), VIF = diag$reference_vif)), "</details>",
    "<details><summary>Recommendation ranking</summary>", recommendation_html, "</details>",
    "<p><small>Fractions should be interpreted only when tissue, platform and reference compatibility are defensible. Latent reference-free components are not labelled cell fractions.</small></p>",
    "</body></html>"
  )
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  writeLines(html, file, useBytes = TRUE)
  invisible(normalizePath(file, winslash = "/", mustWork = TRUE))
}
