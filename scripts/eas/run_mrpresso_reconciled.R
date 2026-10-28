suppressPackageStartupMessages({
  library(data.table)
  library(MRPRESSO)
})
setDTthreads(1)
a = commandArgs(TRUE)
stopifnot(length(a) == 5)
pair = a[1]
out = a[2]
nb = as.integer(a[3])
seed = as.integer(a[4])
role = a[5]
d = fread(file.path(pair, "mr_kept.tsv"))
d = d[mr_keep == TRUE]
stopifnot(all(is.finite(d$beta.exposure)), all(is.finite(d$beta.outcome)), all(d$se.exposure > 0), all(d$se.outcome > 0))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
resolution_ok = nb > nrow(d) / .05
summary = data.table(label = basename(pair), n_snp = nrow(d), NbDistribution = nb, seed = seed, analysis_role = role, status = "NOT_ESTIMABLE", resolution_ok = resolution_ok, global_p = NA_character_, n_outliers = NA_integer_, corrected_beta = NA_real_, corrected_se = NA_real_, corrected_p = NA_character_, distortion_p = NA_character_)
if (nrow(d) >= 4) {
  warnings = character()
  set.seed(seed)
  fit = withCallingHandlers(mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure", SdOutcome = "se.outcome", SdExposure = "se.exposure", OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = as.data.frame(d), NbDistribution = nb, SignifThreshold = .05), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  saveRDS(fit, file.path(out, "FULL_MRPRESSO_FIT.rds"))
  writeLines(warnings, file.path(out, "WARNINGS.txt"))
  p = fit[["MR-PRESSO results"]]
  main = as.data.frame(fit[["Main MR results"]])
  value = function(x, key) {
    if (is.null(x) || is.null(x[[key]]) || !length(x[[key]])) return(NA_character_)
    as.character(x[[key]][1])
  }
  idx = if (is.null(p[["Distortion Test"]])) NULL else p[["Distortion Test"]][["Outliers Indices"]]
  if (is.null(idx)) nout = 0L else if (is.character(idx) && any(grepl("No significant outliers", idx, ignore.case = TRUE))) nout = 0L else {
    ids = suppressWarnings(as.integer(idx))
    stopifnot(!anyNA(ids), all(ids >= 1 & ids <= nrow(d)))
    nout = length(unique(ids))
  }
  corrected = main[main[["MR Analysis"]] == "Outlier-corrected", , drop = FALSE]
  summary$status = if (resolution_ok) "COMPLETE_VALID_RESOLUTION" else "LEGACY_REPLAY_INADEQUATE_OUTLIER_RESOLUTION"
  summary$global_p = value(p[["Global Test"]], "Pvalue")
  summary$n_outliers = nout
  if (nrow(corrected)) {
    summary$corrected_beta = as.numeric(corrected[["Causal Estimate"]][1])
    summary$corrected_se = as.numeric(corrected[["Sd"]][1])
    summary$corrected_p = as.character(corrected[["P-value"]][1])
  }
  summary$distortion_p = value(p[["Distortion Test"]], "Pvalue")
  fwrite(as.data.table(main), file.path(out, "MAIN_MR_RESULTS.tsv"), sep = "\t", na = "NA")
  if (!is.null(p[["Outlier Test"]])) fwrite(as.data.table(p[["Outlier Test"]], keep.rownames = "input_row"), file.path(out, "OUTLIER_TEST.tsv"), sep = "\t", na = "NA")
}
fwrite(summary, file.path(out, "SUMMARY.tsv"), sep = "\t", na = "NA")
print(summary)
