library(data.table)

instrumentFile <- "work/instruments/EAS/Ala_r2_0.001_F_pass.tsv"
evidenceFile <- "inputs/EAS/Ala_trait_evidence.tsv"
confirmedSelfTraitFile <- "inputs/EAS/Ala_confirmed_self_trait_rows.tsv"
ancestryPattern <- "East Asian|\\bEAS\\b|Japanese|Chinese|\\bHan\\b|Korean|Taiwanese|Mongolian|Hong Kong|\\bChina\\b|\\bJapan\\b|\\bKorea\\b|\\bTaiwan\\b"
outputDir <- "work/confounders/EAS/Ala"

instruments <- fread(instrumentFile)
evidence <- fread(evidenceFile)
confirmed <- fread(confirmedSelfTraitFile)
stopifnot(
  all(c("SNP") %in% names(instruments)),
  all(c("rsid", "Sample", "trait") %in% names(evidence))
)
evidence$source_row <- seq_len(nrow(evidence))
eligible <- !is.na(evidence$Sample) & grepl(ancestryPattern, evidence$Sample, ignore.case = TRUE, perl = TRUE)
ancestryEvidence <- evidence[eligible]
stopifnot(
  "source_row" %in% names(confirmed), !anyDuplicated(confirmed$source_row),
  all(confirmed$source_row %in% ancestryEvidence$source_row)
)
confirmedEvidence <- ancestryEvidence[match(confirmed$source_row, ancestryEvidence$source_row)]
stopifnot(
  identical(as.character(confirmed$rsid), as.character(confirmedEvidence$rsid)),
  identical(as.character(confirmed$trait), as.character(confirmedEvidence$trait))
)
remainingEvidence <- ancestryEvidence[!source_row %in% confirmed$source_row]
remove <- instruments$SNP %in% unique(remainingEvidence$rsid)
instruments$confounder_flag <- remove
retained <- instruments[!remove]
retained$confounder_flag <- NULL
dir.create(outputDir, recursive = TRUE, showWarnings = FALSE)
fwrite(ancestryEvidence, file.path(outputDir, "ancestry_evidence.tsv"), sep = "\t")
fwrite(confirmedEvidence, file.path(outputDir, "confirmed_self_trait_rows.tsv"), sep = "\t")
fwrite(remainingEvidence, file.path(outputDir, "removal_evidence.tsv"), sep = "\t")
fwrite(instruments, file.path(outputDir, "instrument_audit.tsv"), sep = "\t")
fwrite(retained, file.path(outputDir, "exposure_removed.tsv"), sep = "\t")
