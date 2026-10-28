rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(data.table)
})

project_root <- normalizePath(file.path(getwd()), winslash = "/", mustWork = TRUE)
mr_root <- file.path(project_root, "inputs", "eur")
result_root <- file.path(project_root, "work", "eur", "primary")
dir.create(result_root, recursive = TRUE, showWarnings = FALSE)

trait_map <- list(
  Ala = list(
    EUR_exp = "Ala_EUR_metal.exposure.remove.confounder.txt",
    EUR_out = "Ala_EUR_metal.txt"
  ),
  T2D = list(
    EUR_exp = "T2D_EUR_ancestry.MAF01.filtered.exposure.remove.confounder.txt",
    EUR_out = "T2D_EUR_ancestry.MAF01.filtered.tsv"
  )
)

analysis_groups <- list(
  EUR = list(
    exposure_dir = file.path(mr_root, "exposure_file", "EUR"),
    outcome_dir = file.path(mr_root, "outcome_file", "EUR"),
    exp_key = "EUR_exp",
    out_key = "EUR_out"
  )
)

read_exp <- function(path) {
  read_exposure_data(
    filename = path,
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
}

read_out <- function(path, snps) {
  read_outcome_data(
    snps = snps,
    filename = path,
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
}

empty_row <- function(group, exposure_trait, outcome_trait, status, message_text = "") {
  data.table(
    analysis_group = group,
    exposure_trait = exposure_trait,
    outcome_trait = outcome_trait,
    direction = paste0(exposure_trait, "_to_", outcome_trait),
    status = status,
    message = message_text,
    nsnp_harmonised = NA_integer_,
    nsnp_mr_keep = NA_integer_
  )
}

run_pair <- function(group_name, group_cfg, exposure_trait, outcome_trait) {
  direction <- paste0(exposure_trait, "_to_", outcome_trait)
  pair_dir <- file.path(result_root, group_name, direction)
  dir.create(pair_dir, recursive = TRUE, showWarnings = FALSE)

  exp_file <- file.path(group_cfg$exposure_dir, trait_map[[exposure_trait]][[group_cfg$exp_key]])
  out_file <- file.path(group_cfg$outcome_dir, trait_map[[outcome_trait]][[group_cfg$out_key]])

  status <- data.table(
    analysis_group = group_name,
    exposure_trait = exposure_trait,
    outcome_trait = outcome_trait,
    direction = direction,
    exposure_file = exp_file,
    outcome_file = out_file,
    status = "started",
    message = "",
    nsnp_exposure = NA_integer_,
    nsnp_outcome = NA_integer_,
    nsnp_harmonised = NA_integer_,
    nsnp_mr_keep = NA_integer_
  )

  tryCatch(
    {
      exposure_dat <- read_exp(exp_file)
      exposure_dat$exposure <- exposure_trait
      exposure_dat$id.exposure <- paste(group_name, exposure_trait, sep = "_")
      status$nsnp_exposure <- nrow(exposure_dat)

      outcome_dat <- read_out(out_file, exposure_dat$SNP)
      outcome_dat$outcome <- outcome_trait
      outcome_dat$id.outcome <- paste(group_name, outcome_trait, sep = "_")
      status$nsnp_outcome <- nrow(outcome_dat)

      fwrite(exposure_dat, file.path(pair_dir, "exposure_used.csv"))
      fwrite(outcome_dat, file.path(pair_dir, "outcome_used.csv"))

      dat <- harmonise_data(exposure_dat = exposure_dat, outcome_dat = outcome_dat)
      fwrite(dat, file.path(pair_dir, "harmonised.csv"))

      keep <- dat[dat$mr_keep %in% TRUE, ]
      fwrite(keep, file.path(pair_dir, "table.SNP.csv"))
      status$nsnp_harmonised <- nrow(dat)
      status$nsnp_mr_keep <- nrow(keep)

      if (nrow(keep) == 0) {
        status$status <- "no_instruments_after_harmonise"
        return(list(status = status, mr = NULL, heterogeneity = NULL, pleiotropy = NULL))
      }

      mr_result <- mr(dat)
      mr_tab <- as.data.table(generate_odds_ratios(mr_result))
      fwrite(mr_tab, file.path(pair_dir, "table.MRresult.csv"))

      heter_tab <- as.data.table(tryCatch(mr_heterogeneity(dat), error = function(e) data.frame(error = conditionMessage(e))))
      fwrite(heter_tab, file.path(pair_dir, "table.heterogeneity.csv"))

      pleio_tab <- as.data.table(tryCatch(mr_pleiotropy_test(dat), error = function(e) data.frame(error = conditionMessage(e))))
      fwrite(pleio_tab, file.path(pair_dir, "table.pleiotropy.csv"))

      add_meta <- function(x) {
        if (is.null(x) || nrow(x) == 0) return(NULL)
        x[, `:=`(
          analysis_group = group_name,
          exposure_trait = exposure_trait,
          outcome_trait = outcome_trait,
          direction = direction,
          nsnp_harmonised = status$nsnp_harmonised,
          nsnp_mr_keep = status$nsnp_mr_keep
        )]
        x
      }

      status$status <- "ok"
      list(
        status = status,
        mr = add_meta(mr_tab),
        heterogeneity = add_meta(heter_tab),
        pleiotropy = add_meta(pleio_tab)
      )
    },
    error = function(e) {
      status$status <- "error"
      status$message <- conditionMessage(e)
      writeLines(status$message, file.path(pair_dir, "ERROR.txt"), useBytes = TRUE)
      list(status = status, mr = NULL, heterogeneity = NULL, pleiotropy = NULL)
    }
  )
}

traits <- names(trait_map)
pairs <- CJ(exposure_trait = traits, outcome_trait = traits)[exposure_trait != outcome_trait]
all_results <- list()

for (group_name in names(analysis_groups)) {
  message("Running group: ", group_name)
  for (i in seq_len(nrow(pairs))) {
    message("  ", pairs$exposure_trait[i], " -> ", pairs$outcome_trait[i])
    all_results[[length(all_results) + 1]] <- run_pair(
      group_name,
      analysis_groups[[group_name]],
      pairs$exposure_trait[i],
      pairs$outcome_trait[i]
    )
  }
}

bind_part <- function(part) {
  rbindlist(lapply(all_results, `[[`, part), fill = TRUE)
}

status_all <- bind_part("status")
mr_all <- bind_part("mr")
heter_all <- bind_part("heterogeneity")
pleio_all <- bind_part("pleiotropy")

summary_dir <- file.path(result_root, "summary")
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
fwrite(status_all, file.path(summary_dir, "all_status.csv"))
fwrite(mr_all, file.path(summary_dir, "all_MRresult.csv"))
fwrite(heter_all, file.path(summary_dir, "all_heterogeneity.csv"))
fwrite(pleio_all, file.path(summary_dir, "all_pleiotropy.csv"))

main_method <- mr_all[method %in% c("Inverse variance weighted", "Wald ratio")]
setorder(main_method, analysis_group, exposure_trait, outcome_trait, -nsnp)
main_method <- main_method[, .SD[1], by = .(analysis_group, exposure_trait, outcome_trait, direction)]

heter_pick <- heter_all[, .SD[1], by = .(analysis_group, exposure_trait, outcome_trait, direction)]
pleio_pick <- pleio_all[, .SD[1], by = .(analysis_group, exposure_trait, outcome_trait, direction)]

overview <- merge(
  status_all,
  main_method,
  by = c("analysis_group", "exposure_trait", "outcome_trait", "direction", "nsnp_harmonised", "nsnp_mr_keep"),
  all.x = TRUE,
  suffixes = c("", "_mr")
)
overview <- merge(
  overview,
  heter_pick[, .(analysis_group, exposure_trait, outcome_trait, direction, heterogeneity_method = method, Q, Q_df, Q_pval)],
  by = c("analysis_group", "exposure_trait", "outcome_trait", "direction"),
  all.x = TRUE
)
overview <- merge(
  overview,
  pleio_pick[, .(analysis_group, exposure_trait, outcome_trait, direction, egger_intercept, se, pval)],
  by = c("analysis_group", "exposure_trait", "outcome_trait", "direction"),
  all.x = TRUE,
  suffixes = c("", "_pleiotropy")
)

fwrite(overview, file.path(summary_dir, "overview_aligned_MR_heterogeneity_pleiotropy.csv"))

if (requireNamespace("openxlsx", quietly = TRUE)) {
  wb <- openxlsx::createWorkbook()
  summary_files <- c(
    overview = "overview_aligned_MR_heterogeneity_pleiotropy.csv",
    MRresult = "all_MRresult.csv",
    heterogeneity = "all_heterogeneity.csv",
    pleiotropy = "all_pleiotropy.csv",
    status = "all_status.csv"
  )
  for (sheet in names(summary_files)) {
    openxlsx::addWorksheet(wb, sheet)
    sheet_data <- fread(file.path(summary_dir, summary_files[[sheet]]))
    openxlsx::writeDataTable(wb, sheet, sheet_data)
    openxlsx::setColWidths(wb, sheet, cols = seq_len(ncol(sheet_data)), widths = "auto")
  }
  openxlsx::saveWorkbook(wb, file.path(summary_dir, "MR_summary_all_tables.xlsx"), overwrite = TRUE)
}

message("Done. Result root: ", result_root)
