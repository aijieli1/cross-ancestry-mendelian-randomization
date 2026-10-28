suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
})
setDTthreads(4)
r = "work/eas/current"
old = "inputs/eas"
base = "inputs"
t = file.path(r, "mr")
dir.create(file.path(t, "results/instruments"), recursive = TRUE, showWarnings = FALSE)
disc = fread(file.path(old, "alanine_discovery.tsv"))
target = disc[is.finite(pval) & pval >= 0 & pval < 5e-8 & grepl("^rs[0-9]+$", snpid) & chr %between% c(1L, 22L) & bp > 0 & a1 %chin% c("A", "C", "G", "T") & a2 %chin% c("A", "C", "G", "T") & a1 != a2]
effect = fread("inputs/eas/alanine_effect.tsv")
a = effect[snpid %chin% target$snpid]
j = match(a$snpid, target$snpid)
stopifnot(!anyDuplicated(a$snpid))
p_native = a$pval
p_discovery = target$pval[j]
a$pval = p_discovery
set(a, j = "pval_effect_native", value = p_native)
set(a, j = "pval_discovery", value = p_discovery)
a = a[is.finite(beta) & is.finite(se) & se > 0 & is.finite(eaf) & eaf > 0 & eaf < 1 & is.finite(N) & N > 2]
fwrite(a, file.path(t, "results/instruments/Ala_EXPLICIT_DISCOVERY_EFFECT_CANDIDATES.tsv"), sep = "\t", quote = FALSE, na = "NA")
rm(disc, effect, target)
gc()
source_T2D = "inputs/eas/t2d.tsv"
z = fread(source_T2D)
z = z[grepl("^rs[0-9]+$", snpid) & chr %between% c(1L, 22L) & bp > 0 & a1 %chin% c("A", "C", "G", "T") & a2 %chin% c("A", "C", "G", "T") & a1 != a2 & is.finite(beta) & is.finite(se) & se > 0 & is.finite(eaf) & eaf > 0 & eaf < 1 & is.finite(pval) & pval >= 0 & pval < 5e-8 & is.finite(N) & N > 2]
stopifnot(!anyDuplicated(z$snpid))
inputs = list(Ala = a, T2D = z)
aud = list()
for (name in names(inputs)) {
  d = inputs[[name]]
  exp = format_data(as.data.frame(d), type = "exposure", snp_col = "snpid", beta_col = "beta", se_col = "se", effect_allele_col = "a1", other_allele_col = "a2", eaf_col = "eaf", pval_col = "pval", samplesize_col = "N", chr_col = "chr", pos_col = "bp")
  exp$pval.exposure = d$pval[match(exp$SNP, d$snpid)]
  stopifnot(identical(exp$pval.exposure, d$pval[match(exp$SNP, d$snpid)]))
  exp$id.exposure = paste0("EAS_", name)
  exp$exposure = name
  if (name == "Ala") {
    j = match(exp$SNP, d$snpid)
    exp$pval_discovery.exposure = d$pval_discovery[j]
    exp$pval_effect_native.exposure = d$pval_effect_native[j]
    exp$beta_SE_source.exposure = "SD_HARMONIZED_STDERR"
    exp$selection_P_source.exposure = "SAMPLESIZE"
  } else {
    exp$beta_SE_source.exposure = "ORIGINAL_T2D_EAS_GWAS"
    exp$selection_P_source.exposure = "ORIGINAL_T2D_EAS_GWAS"
  }
  for (r2 in c(.001, .1)) {
    tag = paste0(name, "_r2_", r2)
    cl = clump_data(exp, clump_kb = 1000, clump_r2 = r2, clump_p1 = 1, bfile = "inputs/ld/EAS/reference", plink_bin = "scripts/eas/plink_bounded.sh")
    num = with(cl, 2 * beta.exposure^2 * eaf.exposure * (1 - eaf.exposure))
    den = num + with(cl, 2 * se.exposure^2 * samplesize.exposure * eaf.exposure * (1 - eaf.exposure))
    cl$R2 = num / den
    cl$F = with(cl, R2 * (samplesize.exposure - 2) / (1 - R2))
    cl$F_wald = with(cl, (beta.exposure / se.exposure)^2)
    retained = cl[is.finite(cl$F) & cl$F > 10, , drop = FALSE]
    fwrite(cl, file.path(t, "results/instruments", paste0(tag, "_CLUMPED_PRE_F.tsv")), sep = "\t", quote = FALSE, na = "NA")
    fwrite(retained, file.path(t, "results/instruments", paste0(tag, "_F_PASS.tsv")), sep = "\t", quote = FALSE, na = "NA")
    aud[[tag]] = data.table(exposure = name, r2 = r2, significant_input = nrow(exp), clumped = nrow(cl), F_pass = nrow(retained), reference = "1KG_Phase3_EAS504", min_F = if (nrow(retained)) min(retained$F) else NA_real_, median_F = if (nrow(retained)) median(retained$F) else NA_real_, F_definition = "R2*(N-2)/(1-R2)")
  }
  all_r2 = unique(rbindlist(lapply(c(.001, .1), function(v) fread(file.path(t, "results/instruments", paste0(name, "_r2_", v, "_F_PASS.tsv")))), fill = TRUE), by = "SNP")
  fwrite(all_r2, file.path(t, "results/instruments", paste0(name, "_QUERY_UNION.tsv")), sep = "\t", quote = FALSE, na = "NA")
}
fwrite(rbindlist(aud), file.path(t, "results/INSTRUMENT_STAGE_COUNTS.tsv"), sep = "\t")
writeLines("PASS", file.path(t, "logs/INSTRUMENT_PREPARATION_PASS"))
