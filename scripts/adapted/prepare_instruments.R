suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) {
  stop("Usage: prepare_instruments.R <manifest.tsv> <p_threshold> <clump_kb> <clump_r2> <f_threshold>")
}

manifest <- fread(args[[1]])
required_manifest <- c("label", "ancestry", "reference_ancestry", "input_file", "output_dir", "bfile", "plink_bin")
if (length(setdiff(required_manifest, names(manifest)))) stop("Instrument manifest is missing required columns")

p_threshold <- as.numeric(args[[2]])
clump_kb <- as.numeric(args[[3]])
clump_r2 <- as.numeric(args[[4]])
f_threshold <- as.numeric(args[[5]])
if (!is.finite(p_threshold) || p_threshold <= 0 || p_threshold > 1) stop("Invalid p_threshold")
if (!is.finite(clump_kb) || clump_kb <= 0) stop("Invalid clump_kb")
if (!is.finite(clump_r2) || clump_r2 <= 0 || clump_r2 > 1) stop("Invalid clump_r2")
if (!is.finite(f_threshold) || f_threshold <= 0) stop("Invalid f_threshold")

required_data <- c("snpid", "chr", "bp", "a1", "a2", "beta", "se", "eaf", "pval", "N")
status <- vector("list", nrow(manifest))

for (i in seq_len(nrow(manifest))) {
  x <- manifest[i]
  status[[i]] <- tryCatch(
    {
      if (toupper(x$ancestry) != toupper(x$reference_ancestry)) {
        stop("Exposure ancestry and LD-reference ancestry do not match")
      }
      ref_files <- paste0(x$bfile, c(".bed", ".bim", ".fam"))
      if (any(!file.exists(ref_files))) stop("Missing PLINK reference files")
      if (!file.exists(x$plink_bin)) stop("Missing PLINK executable")

      dat <- fread(x$input_file)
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
      dat[, Phenotype := x$label]

      exposure <- format_data(
        as.data.frame(dat),
        type = "exposure", phenotype_col = "Phenotype",
        snp_col = "snpid", beta_col = "beta", se_col = "se",
        effect_allele_col = "a1", other_allele_col = "a2", eaf_col = "eaf",
        pval_col = "pval", samplesize_col = "N", chr_col = "chr", pos_col = "bp",
        min_pval = 1e-300
      )
      significant <- exposure[exposure$pval.exposure < p_threshold, , drop = FALSE]
      dir.create(x$output_dir, recursive = TRUE, showWarnings = FALSE)
      fwrite(significant, file.path(x$output_dir, paste0(x$label, ".exposure.sig.txt")), sep = "\t")

      clumped <- if (nrow(significant)) clump_data(
        significant,
        clump_kb = clump_kb, clump_r2 = clump_r2, clump_p1 = 1,
        bfile = x$bfile, plink_bin = x$plink_bin
      ) else significant
      fwrite(clumped, file.path(x$output_dir, paste0(x$label, ".exposure.sig.LD.txt")), sep = "\t")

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
      final <- clumped[is.finite(clumped$F) & clumped$F > f_threshold, , drop = FALSE]
      fwrite(final, file.path(x$output_dir, paste0(x$label, ".exposure.sig.LD.F.txt")), sep = "\t")

      data.table(
        label = x$label, ancestry = x$ancestry, reference_ancestry = x$reference_ancestry,
        input_n = input_n, valid_unique_n = nrow(dat), significant_n = nrow(significant),
        clumped_n = nrow(clumped), F_pass_n = nrow(final), status = "OK", error = NA_character_
      )
    },
    error = function(e) data.table(
      label = x$label, ancestry = x$ancestry, reference_ancestry = x$reference_ancestry,
      input_n = NA_integer_, valid_unique_n = NA_integer_, significant_n = NA_integer_,
      clumped_n = NA_integer_, F_pass_n = NA_integer_, status = "FAILED", error = conditionMessage(e)
    )
  )
}

audit <- rbindlist(status, fill = TRUE)
fwrite(audit, file.path(dirname(args[[1]]), "instrument_preparation_audit.tsv"), sep = "\t", na = "NA")
if (any(audit$status == "FAILED")) stop("One or more instrument preparations failed")
