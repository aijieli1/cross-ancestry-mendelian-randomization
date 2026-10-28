suppressPackageStartupMessages(library(MRPRESSO))

root <- "work/eur/primary"
out_file <- "work/eur/legacy_filtered_mrpresso.tsv"
dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)

analyses <- data.frame(
  Ancestry = c("EUR", "EUR"),
  Direction = c("Ala_to_T2D", "T2D_to_Ala"),
  seed = c(20260822L, 20260823L),
  stringsAsFactors = FALSE
)

parse_p <- function(x) {
  if (is.null(x) || !length(x)) return(NA_real_)
  suppressWarnings(as.numeric(sub("^<", "", as.character(x)[1])))
}

one_value <- function(x) {
  if (is.null(x) || !length(x)) return(NA_real_)
  suppressWarnings(as.numeric(x[[1]]))
}

results <- vector("list", nrow(analyses))
for (i in seq_len(nrow(analyses))) {
  ancestry <- analyses$Ancestry[i]
  direction <- analyses$Direction[i]
  dat <- read.csv(file.path(root, ancestry, direction, "harmonised.csv"), stringsAsFactors = FALSE)
  dat <- dat[dat$mr_keep %in% TRUE & complete.cases(dat$beta.exposure, dat$beta.outcome, dat$se.exposure, dat$se.outcome), ]
  n <- nrow(dat)
  row <- data.frame(
    Ancestry = ancestry, Direction = direction, N_instruments = n,
    PRESSO_status = "Not estimable", Global_P = NA_real_, N_outliers = NA_integer_,
    Corrected_beta = NA_real_, Corrected_SE = NA_real_, Corrected_P = NA_real_,
    Distortion_P = NA_real_, stringsAsFactors = FALSE
  )
  if (n > 3L) {
    message(sprintf("Running MR-PRESSO: %s %s (%d instruments)", ancestry, direction, n))
    set.seed(analyses$seed[i])
    input <- data.frame(
      betaX = dat$beta.exposure, betaY = dat$beta.outcome,
      seX = dat$se.exposure, seY = dat$se.outcome
    )
    fit <- mr_presso(
      BetaOutcome = "betaY", BetaExposure = "betaX",
      SdOutcome = "seY", SdExposure = "seX",
      OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
      data = input, NbDistribution = 1000, SignifThreshold = 0.05
    )
    main <- fit[["Main MR results"]]
    corrected <- main[main[["MR Analysis"]] == "Outlier-corrected", , drop = FALSE]
    test <- fit[["MR-PRESSO results"]]
    global <- test[["Global Test"]]
    distortion <- test[["Distortion Test"]]
    outliers <- distortion[["Outliers Indices"]]
    no_outliers <- is.character(outliers) && any(grepl("No significant outliers", outliers))
    row$PRESSO_status <- "Estimated"
    row$Global_P <- parse_p(global[["Pvalue"]])
    row$N_outliers <- if (is.null(outliers) || no_outliers) 0L else length(outliers)
    row$Corrected_beta <- one_value(corrected[["Causal Estimate"]])
    row$Corrected_SE <- one_value(corrected[["Sd"]])
    row$Corrected_P <- parse_p(corrected[["P-value"]])
    row$Distortion_P <- parse_p(distortion[["Pvalue"]])
  }
  results[[i]] <- row
  write.table(do.call(rbind, results[seq_len(i)]), out_file,
    sep = "\t", row.names = FALSE, quote = FALSE, na = "NA"
  )
}

write.table(do.call(rbind, results), out_file, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
