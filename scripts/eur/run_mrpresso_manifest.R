suppressPackageStartupMessages({
  library(data.table)
  library(MRPRESSO)
})
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 2:3) stop("Usage: Rscript run_mrpresso_manifest.R <manifest.tsv> <output.tsv> [NbDistribution]")
m <- fread(args[1])
if (length(setdiff(c("label", "harmonised_file"), names(m)))) stop("Manifest requires label and harmonised_file")
nb_distribution <- if (length(args) == 3L) as.integer(args[3]) else 10000L
if (is.na(nb_distribution) || nb_distribution < 1L) stop("NbDistribution must be a positive integer")
field <- function(x, accepted) {
  if (is.null(x)) return(NA_character_)
  y <- as.data.frame(x)
  n <- gsub("[^a-z0-9]", "", tolower(names(y)))
  j <- match(accepted, n, 0L)
  j <- j[j > 0L]
  if (!length(j)) NA_character_ else as.character(y[[j[1]]][1])
}
set.seed(1L)
ans <- vector("list", nrow(m))
for (i in seq_len(nrow(m))) {
  d <- fread(m$harmonised_file[i])
  if (!"mr_keep" %in% names(d)) stop("Missing mr_keep in ", m$harmonised_file[i])
  d <- d[mr_keep == TRUE]
  out <- data.table(label = m$label[i], n_snp = nrow(d), status = "Completed", global_rss = NA_real_, global_p = NA_character_, n_outliers = NA_integer_, raw_beta = NA_real_, raw_se = NA_real_, raw_p = NA_character_, corrected_beta = NA_real_, corrected_se = NA_real_, corrected_p = NA_character_, distortion_p = NA_character_, notes = NA_character_)
  if (nrow(d) < 4L) {
    out[, `:=`(status = "Insufficient_SNPs", notes = "MR-PRESSO requires at least four variants")]
    ans[[i]] <- out
    next
  }
  if (nb_distribution <= nrow(d) / .05) {
    out[, `:=`(status = "Error", notes = "NbDistribution must exceed n_snp / SignifThreshold")]
    ans[[i]] <- out
    next
  }
  z <- tryCatch(mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure", SdOutcome = "se.outcome", SdExposure = "se.exposure", OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = as.data.frame(d), NbDistribution = nb_distribution, SignifThreshold = .05), error = function(e) e)
  if (inherits(z, "error")) {
    out[, `:=`(status = "Error", notes = conditionMessage(z))]
    ans[[i]] <- out
    next
  }
  saveRDS(z, paste0(args[2], ".", gsub("[^A-Za-z0-9_.-]", "_", m$label[i]), ".rds"))
  main <- as.data.frame(z[["Main MR results"]])
  p <- z[["MR-PRESSO results"]]
  analysis_col <- grep("^MR[ ._-]*Analysis$", names(main), ignore.case = TRUE, value = TRUE)
  ri <- if (length(analysis_col)) which(grepl("^Raw$", main[[analysis_col[1]]], ignore.case = TRUE)) else grep("Raw", rownames(main), ignore.case = TRUE)
  ci <- if (length(analysis_col)) which(grepl("Outlier-corrected", main[[analysis_col[1]]], ignore.case = TRUE)) else grep("Outlier-corrected", rownames(main), ignore.case = TRUE)
  raw <- if (length(ri)) main[ri[1], , drop = FALSE] else NULL
  cor <- if (length(ci)) main[ci[1], , drop = FALSE] else NULL
  outlier_indices <- if (is.null(p[["Distortion Test"]])) integer() else p[["Distortion Test"]][["Outliers Indices"]]
  out[, `:=`(global_rss = as.numeric(field(p[["Global Test"]], c("rssobs"))), global_p = field(p[["Global Test"]], c("pvalue", "pval")), n_outliers = length(outlier_indices), raw_beta = as.numeric(field(raw, c("causalestimate"))), raw_se = as.numeric(field(raw, c("sd", "se"))), raw_p = field(raw, c("pvalue", "pval")), corrected_beta = as.numeric(field(cor, c("causalestimate"))), corrected_se = as.numeric(field(cor, c("sd", "se"))), corrected_p = field(cor, c("pvalue", "pval")), distortion_p = field(p[["Distortion Test"]], c("pvalue", "pval")))]
  ans[[i]] <- out
}
fwrite(rbindlist(ans, fill = TRUE), args[2], sep = "\t", na = "NA")
