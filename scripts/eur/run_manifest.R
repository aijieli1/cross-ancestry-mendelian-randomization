suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 2:3) stop("Usage: run_manifest.R <manifest.tsv> <output_dir> [seed]")
manifest <- fread(args[[1]])
required <- c("label", "exposure_file", "outcome_file", "exposure_name", "outcome_name")
if (length(setdiff(required, names(manifest)))) stop("Manifest is missing required columns")
output_root <- args[[2]]
seed <- if (length(args) == 3L) as.integer(args[[3]]) else 1L
if (is.na(seed)) stop("seed must be an integer")
set.seed(seed)
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

status <- vector("list", nrow(manifest))
for (i in seq_len(nrow(manifest))) {
  x <- manifest[i]
  pair_dir <- file.path(output_root, x$label)
  dir.create(pair_dir, recursive = TRUE, showWarnings = FALSE)

  status[[i]] <- tryCatch(
    {
      exposure <- read_exposure_data(
        x$exposure_file,
        sep = "\t", snp_col = "SNP",
        beta_col = "beta.exposure", se_col = "se.exposure",
        effect_allele_col = "effect_allele.exposure",
        other_allele_col = "other_allele.exposure", eaf_col = "eaf.exposure",
        pval_col = "pval.exposure", samplesize_col = "samplesize.exposure",
        chr_col = "chr.exposure", pos_col = "pos.exposure", clump = FALSE
      )
      exposure$exposure <- x$exposure_name
      outcome <- read_outcome_data(
        snps = exposure$SNP, filename = x$outcome_file, sep = "\t", snp_col = "snpid",
        beta_col = "beta", se_col = "se", effect_allele_col = "a1",
        other_allele_col = "a2", eaf_col = "eaf", pval_col = "pval",
        samplesize_col = "N", chr_col = "chr", pos_col = "bp"
      )
      outcome$outcome <- x$outcome_name
      harmonised <- harmonise_data(exposure, outcome, action = 2)
      kept <- harmonised[harmonised$mr_keep %in% TRUE, , drop = FALSE]
      if (!nrow(kept)) stop("No harmonized instruments retained")

      fwrite(exposure, file.path(pair_dir, "exposure_used.tsv"), sep = "\t")
      fwrite(outcome, file.path(pair_dir, "outcome_matched.tsv"), sep = "\t")
      fwrite(harmonised, file.path(pair_dir, "harmonised.tsv"), sep = "\t")
      fwrite(kept, file.path(pair_dir, "mr_kept.tsv"), sep = "\t")
      fwrite(as.data.table(mr(kept)), file.path(pair_dir, "mr.tsv"), sep = "\t")

      counts <- table(kept$id.exposure)
      heterogeneity_input <- kept[kept$id.exposure %in% names(counts[counts >= 2L]), , drop = FALSE]
      pleiotropy_input <- kept[kept$id.exposure %in% names(counts[counts >= 3L]), , drop = FALSE]
      if (nrow(heterogeneity_input)) {
        fwrite(as.data.table(mr_heterogeneity(heterogeneity_input)), file.path(pair_dir, "heterogeneity.tsv"), sep = "\t")
      }
      if (nrow(pleiotropy_input)) {
        fwrite(as.data.table(mr_pleiotropy_test(pleiotropy_input)), file.path(pair_dir, "egger_intercept.tsv"), sep = "\t")
      }

      data.table(
        label = x$label, exposure_input = nrow(exposure), outcome_matched = nrow(outcome),
        harmonised = nrow(harmonised), mr_kept = nrow(kept),
        extra_ld_clumping = "None", status = "OK", error = NA_character_
      )
    },
    error = function(e) data.table(
      label = x$label, exposure_input = NA_integer_, outcome_matched = NA_integer_,
      harmonised = NA_integer_, mr_kept = NA_integer_, extra_ld_clumping = "None",
      status = "FAILED", error = conditionMessage(e)
    )
  )
}

audit <- rbindlist(status, fill = TRUE)
fwrite(audit, file.path(output_root, "input_harmonisation_audit.tsv"), sep = "\t", na = "NA")
if (any(audit$status == "FAILED")) stop("One or more MR directions failed")
