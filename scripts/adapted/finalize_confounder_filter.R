suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6L) {
  stop("Usage: Rscript finalize_confounder_filter.R <ancestry_filtered.tsv> <confirmed_self_trait_rows.tsv> <instruments.tsv> <snp_col> <retained.tsv> <audit_prefix>")
}

evidence <- fread(args[[1]])
confirmed <- fread(args[[2]])
instruments <- fread(args[[3]])
snp_column <- args[[4]]

required_review <- c("Exposure", "source_row")
if (length(setdiff(required_review, names(evidence))) || length(setdiff(required_review, names(confirmed)))) {
  stop("Evidence and confirmed tables require Exposure and source_row")
}
if (!snp_column %in% names(instruments)) stop("Instrument SNP column not found: ", snp_column)

evidence[, review_key := paste(Exposure, source_row, sep = "::")]
confirmed[, review_key := paste(Exposure, source_row, sep = "::")]
if (uniqueN(confirmed$review_key) != nrow(confirmed)) stop("Confirmed review keys are not unique")
if (any(!confirmed$review_key %chin% evidence$review_key)) stop("Confirmed rows are absent from ancestry-filtered evidence")

remaining_evidence <- evidence[!review_key %chin% confirmed$review_key]
evidence_snp_columns <- intersect(c("rsid", "SNP", "snpid"), names(remaining_evidence))
if (!length(evidence_snp_columns)) stop("Evidence requires rsid, SNP, or snpid")
evidence_snp_column <- evidence_snp_columns[[1]]
removal_snps <- unique(remaining_evidence[[evidence_snp_column]])

instruments[, confounder_flag := get(snp_column) %chin% removal_snps]
retained <- instruments[confounder_flag == FALSE]
retained[, confounder_flag := NULL]

remaining_evidence[, review_key := NULL]
fwrite(remaining_evidence, paste0(args[[6]], ".remaining_evidence.tsv"), sep = "\t", na = "NA")
fwrite(data.table(SNP = removal_snps), paste0(args[[6]], ".removal_snps.tsv"), sep = "\t")
fwrite(instruments, paste0(args[[6]], ".instrument_audit.tsv"), sep = "\t", na = "NA")
fwrite(retained, args[[5]], sep = "\t", na = "NA")

audit <- data.table(
  ancestry_filtered_rows = nrow(evidence),
  confirmed_self_trait_rows = nrow(confirmed),
  remaining_evidence_rows = nrow(remaining_evidence),
  removal_snp_count = length(removal_snps),
  instrument_input = nrow(instruments),
  removed_instruments = instruments[confounder_flag == TRUE, .N],
  retained_instruments = nrow(retained),
  unmatched_removal_snps = sum(!removal_snps %chin% instruments[[snp_column]])
)
fwrite(audit, paste0(args[[6]], ".summary.tsv"), sep = "\t")
