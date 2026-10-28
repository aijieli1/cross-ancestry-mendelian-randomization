library(TwoSampleMR)
library(data.table)

ancestry <- "EAS"
trait1 <- "Ala"
trait2 <- "T2D"
exposureFile <- "inputs/exposure.tsv"
outcomeFile <- "inputs/outcome.tsv"
outputDir <- "work/MR"
seed <- if (ancestry == "EAS") 1L else NA_integer_

if (!is.na(seed)) set.seed(seed)
stopifnot(file.exists(exposureFile), file.exists(outcomeFile), trait1 != trait2)
dir.create(outputDir, recursive = TRUE, showWarnings = FALSE)

exposure_dat <- read_exposure_data(
  filename = exposureFile,
  sep = "\t",
  snp_col = "SNP",
  beta_col = "beta.exposure",
  se_col = "se.exposure",
  effect_allele_col = "effect_allele.exposure",
  other_allele_col = "other_allele.exposure",
  eaf_col = "eaf.exposure",
  pval_col = "pval.exposure",
  samplesize_col = "samplesize.exposure",
  chr_col = "chr.exposure",
  pos_col = "pos.exposure",
  clump = FALSE
)

outcome_dat <- read_outcome_data(
  snps = exposure_dat$SNP,
  filename = outcomeFile,
  sep = "\t",
  snp_col = "snpid",
  beta_col = "beta",
  se_col = "se",
  effect_allele_col = "a1",
  other_allele_col = "a2",
  eaf_col = "eaf",
  pval_col = "pval",
  samplesize_col = "N",
  chr_col = "chr",
  pos_col = "bp"
)

exposure_dat$exposure <- trait1
outcome_dat$outcome <- trait2
fwrite(exposure_dat, file.path(outputDir, "exposure_used.tsv"), sep = "\t")
fwrite(outcome_dat, file.path(outputDir, "outcome_matched.tsv"), sep = "\t")

dat <- harmonise_data(exposure_dat = exposure_dat, outcome_dat = outcome_dat)
outTab <- dat[dat$mr_keep %in% TRUE, , drop = FALSE]
stopifnot(nrow(outTab) > 0)
fwrite(dat, file.path(outputDir, "harmonised.tsv"), sep = "\t")
fwrite(outTab, file.path(outputDir, "table.SNP.tsv"), sep = "\t")

mrResult <- mr(dat)
fwrite(mrResult, file.path(outputDir, "table.MRresult.tsv"), sep = "\t")
if (trait2 == "T2D") {
  mrTab <- generate_odds_ratios(mrResult)
  fwrite(mrTab, file.path(outputDir, "table.MRresult.OR.tsv"), sep = "\t")
}

heterTab <- mr_heterogeneity(dat)
fwrite(heterTab, file.path(outputDir, "table.heterogeneity.tsv"), sep = "\t")
pleioTab <- mr_pleiotropy_test(dat)
fwrite(pleioTab, file.path(outputDir, "table.pleiotropy.tsv"), sep = "\t")
