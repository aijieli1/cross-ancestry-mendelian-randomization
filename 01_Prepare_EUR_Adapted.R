library(TwoSampleMR)
library(data.table)

trait <- "Ala"
inputFile <- "inputs/EUR/alanine.tsv"
bfile <- "inputs/ld/EUR/reference"
plink_bin <- "bin/plink"
outputDir <- "work/instruments/EUR"
required_data <- c("snpid", "chr", "bp", "a1", "a2", "beta", "se", "eaf", "pval", "N")
stopifnot(
  file.exists(inputFile), file.exists(plink_bin),
  all(file.exists(paste0(bfile, c(".bed", ".bim", ".fam"))))
)
dat <- fread(inputFile)
if (length(setdiff(required_data, names(dat)))) stop("Raw GWAS is missing required columns")
input_n <- nrow(dat)
dat[, `:=`(
  snpid = trimws(as.character(snpid)), a1 = toupper(trimws(as.character(a1))),
  a2 = toupper(trimws(as.character(a2))), beta = as.numeric(beta), se = as.numeric(se),
  eaf = as.numeric(eaf), pval = as.numeric(pval), N = as.numeric(N),
  chr = as.integer(chr), bp = as.integer(bp)
)]
dat[is.finite(pval) & pval == 0, pval := 1e-300]
dat <- dat[
  !is.na(snpid) & nzchar(snpid) & a1 %chin% c("A", "C", "G", "T") &
    a2 %chin% c("A", "C", "G", "T") & a1 != a2 &
    is.finite(beta) & is.finite(se) & se > 0 &
    is.finite(eaf) & eaf > 0 & eaf < 1 &
    is.finite(pval) & pval > 0 & pval <= 1 &
    is.finite(N) & N > 2 & chr %between% c(1L, 22L) & bp > 0
]
setorder(dat, snpid, pval, -N)
dat <- dat[!duplicated(snpid)]
dat[, Phenotype := trait]

exposure <- format_data(
  as.data.frame(dat),
  type = "exposure", phenotype_col = "Phenotype",
  snp_col = "snpid", beta_col = "beta", se_col = "se",
  effect_allele_col = "a1", other_allele_col = "a2", eaf_col = "eaf",
  pval_col = "pval", samplesize_col = "N", chr_col = "chr", pos_col = "bp",
  min_pval = 1e-300
)
significant <- exposure[exposure$pval.exposure < 5e-8, , drop = FALSE]
dir.create(outputDir, recursive = TRUE, showWarnings = FALSE)
fwrite(significant, file.path(outputDir, paste0(trait, ".exposure.sig.txt")), sep = "\t")

clumped <- if (nrow(significant)) clump_data(
  significant,
  clump_kb = 1000, clump_r2 = 0.001, clump_p1 = 1,
  bfile = bfile, plink_bin = plink_bin
) else significant
fwrite(clumped, file.path(outputDir, paste0(trait, ".exposure.sig.LD.txt")), sep = "\t")

clumped$R2 <- numeric(nrow(clumped))
clumped$F <- numeric(nrow(clumped))
clumped$F_wald <- numeric(nrow(clumped))
if (nrow(clumped)) {
  numerator <- with(clumped, 2 * beta.exposure^2 * eaf.exposure * (1 - eaf.exposure))
  denominator <- numerator + with(clumped, 2 * se.exposure^2 * samplesize.exposure * eaf.exposure * (1 - eaf.exposure))
  clumped$R2 <- numerator / denominator
  clumped$F <- with(clumped, R2 * (samplesize.exposure - 2) / (1 - R2))
  clumped$F_wald <- with(clumped, (beta.exposure / se.exposure)^2)
}
final <- clumped[is.finite(clumped$F) & clumped$F > 10, , drop = FALSE]
fwrite(final, file.path(outputDir, paste0(trait, ".exposure.sig.LD.F.txt")), sep = "\t")
