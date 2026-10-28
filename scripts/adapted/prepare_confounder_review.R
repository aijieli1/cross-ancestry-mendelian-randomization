suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6L) {
  stop("Usage: Rscript prepare_confounder_review.R <raw_evidence.tsv> <exposure_label> <ancestry_regex> <self_trait_whitelist.txt> <ancestry_filtered.tsv> <self_trait_review.tsv>")
}

evidence <- fread(args[[1]])
required <- c("trait", "Sample")
missing <- setdiff(required, names(evidence))
if (length(missing)) stop("Evidence file missing columns: ", paste(missing, collapse = ", "))

id_columns <- intersect(c("rsid", "SNP", "snpid"), names(evidence))
if (!length(id_columns)) stop("Evidence file requires rsid, SNP, or snpid")
id_column <- id_columns[[1]]

whitelist <- trimws(tolower(readLines(args[[4]], warn = FALSE)))
whitelist <- unique(whitelist[nzchar(whitelist)])
if (!length(whitelist)) stop("Self-trait whitelist is empty")

evidence[, `:=`(
  Exposure = args[[2]],
  source_row = .I,
  ancestry_eligible = grepl(args[[3]], Sample, ignore.case = TRUE),
  self_trait = trimws(tolower(trait)) %chin% whitelist
)]

ancestry_filtered <- evidence[ancestry_eligible == TRUE]
review <- ancestry_filtered[self_trait == TRUE]
setcolorder(review, c("Exposure", "source_row", id_column, setdiff(names(review), c("Exposure", "source_row", id_column))))
ancestry_filtered[, c("ancestry_eligible", "self_trait") := NULL]
review[, c("ancestry_eligible", "self_trait") := NULL]
fwrite(ancestry_filtered, args[[5]], sep = "\t", na = "NA")
fwrite(review, args[[6]], sep = "\t", na = "NA")
