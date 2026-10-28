suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
})
setDTthreads(4)
r = "work/eas/current"
old = "inputs/eas"
base = "inputs"
t = file.path(r, "mr")
raws = list(Ala = fread(file.path(t, "results/confounder_query/Ala/RAW_FASTTRAIT.tsv")), T2D = fread(file.path(t, "results/confounder_query_NATIVE_P_CORRECTED/T2D/RAW_FASTTRAIT.tsv")))
pattern = paste("East Asian", "\\bEAS\\b", "Japanese", "Chinese", "\\bHan\\b", "Korean", "Taiwanese", "Mongolian", "Hong Kong", "\\bChina\\b", "\\bJapan\\b", "\\bKorea\\b", "\\bTaiwan\\b", sep = "|")
whitelist = list(Ala = tolower(c("Alanine levels", "Alanine levels (UKB data field 23460)", "Metabolite levels (alanine)")), T2D = tolower(c("Type 2 diabetes", "Type 2 diabetes (adjusted for BMI)", "Type 2 diabetes (PheCode 250.2)", "Type ii diabetes", "Non-insulin-dependent diabetes mellitus (Union E11)")))
aud = list()
manifest = list()
for (exposure in names(raws)) {
  d = raws[[exposure]]
  d$Exposure = exposure
  d$source_row = seq_len(nrow(d))
  keep = !is.na(d$Sample) & grepl(pattern, d$Sample, ignore.case = TRUE, perl = TRUE)
  ancestry = d[keep]
  self = tolower(trimws(ancestry$trait)) %chin% whitelist[[exposure]]
  confirmed = ancestry[self]
  remaining = ancestry[!self]
  out = file.path(t, "results/confounder_review", exposure)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  fwrite(ancestry, file.path(out, "ANCESTRY_FILTERED_EVIDENCE.tsv"), sep = "\t", quote = TRUE, na = "NA")
  fwrite(confirmed, file.path(out, "SELF_TRAIT_ROWS_UNDER_FROZEN_PRIOR_POLICY.tsv"), sep = "\t", quote = TRUE, na = "NA")
  fwrite(remaining, file.path(out, "FINAL_REMOVAL_EVIDENCE.tsv"), sep = "\t", quote = TRUE, na = "NA")
  for (r2 in c(.001, .1)) {
    tag = paste0(exposure, "_r2_", r2)
    x = fread(file.path(t, "results/instruments", paste0(tag, "_F_PASS.tsv")))
    remove = x$SNP %chin% unique(remaining$rsid)
    x$removed_by_final_confounder_evidence = remove
    fwrite(x, file.path(out, paste0(tag, "_REMOVAL_AUDIT.tsv")), sep = "\t", quote = FALSE, na = "NA")
    filtered = x[!remove]
    filtered$removed_by_final_confounder_evidence = NULL
    path = file.path(t, "results/instruments", paste0(tag, "_CONFOUNDER_REMOVED.tsv"))
    fwrite(filtered, path, sep = "\t", quote = FALSE, na = "NA")
    aud[[tag]] = data.table(exposure, r2, raw_rows = nrow(d), ancestry_rows = nrow(ancestry), self_trait_rows = nrow(confirmed), remaining_evidence_rows = nrow(remaining), input_instruments = nrow(x), removed = sum(remove), retained = nrow(filtered))
  }
}
fwrite(rbindlist(aud), file.path(t, "results/CONFOUNDER_STAGE_COUNTS.tsv"), sep = "\t")

ala_ids = fread(file.path(t, "results/instruments/Ala_QUERY_UNION.tsv"))$SNP
t2d_ids = fread(file.path(t, "results/instruments/T2D_QUERY_UNION.tsv"))$SNP
a = fread("inputs/eas/alanine_effect.tsv")
a = a[snpid %chin% t2d_ids]
z = fread("inputs/eas/t2d.tsv")
z = z[snpid %chin% ala_ids]
fwrite(a, file.path(t, "results/OUTCOME_Ala_NATIVE_STDERR_HITS.tsv"), sep = "\t", quote = FALSE, na = "NA")
fwrite(z, file.path(t, "results/OUTCOME_T2D_ORIGINAL_HITS.tsv"), sep = "\t", quote = FALSE, na = "NA")
for (r2 in c(.001, .1)) for (conf in c(FALSE, TRUE)) for (exposure in c("Ala", "T2D")) {
  tag = paste0(exposure, "_r2_", r2)
  suffix = if (conf) "_CONFOUNDER_REMOVED.tsv" else "_F_PASS.tsv"
  label = paste0(if (conf) "Confounder_removed" else "No_confounder", "_r2_", r2, "_", exposure, "_to_", if (exposure == "Ala") "T2D" else "Ala")
  outcome = if (exposure == "Ala") "T2D" else "Ala"
  row = data.table(label, exposure_file = file.path(t, "results/instruments", paste0(tag, suffix)), outcome_file = file.path(t, "results", if (exposure == "Ala") "OUTCOME_T2D_ORIGINAL_HITS.tsv" else "OUTCOME_Ala_NATIVE_STDERR_HITS.tsv"), exposure_name = exposure, outcome_name = outcome, outcome_type = if (outcome == "T2D") "binary" else "continuous", r2 = r2, confounder_removed = conf)
  manifest[[label]] = row
  fwrite(row, file.path(t, "provenance", paste0("MR_MANIFEST_", label, ".tsv")), sep = "\t", quote = FALSE)
}
fwrite(rbindlist(manifest), file.path(t, "provenance/ALL_EAS_MR_MANIFEST.tsv"), sep = "\t", quote = FALSE)
writeLines("PASS", file.path(t, "logs/CONFOUNDER_AND_OUTCOME_PREPARATION_PASS"))
