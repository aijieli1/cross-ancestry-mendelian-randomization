library(MRPRESSO)
library(data.table)

inputFile <- "work/MR/harmonised.tsv"
outputDir <- "work/MRPRESSO"
NbDistribution <- 20000L
seed <- 1L
legacyReplay <- FALSE

dat <- as.data.frame(fread(inputFile))
dat <- dat[dat$mr_keep %in% TRUE, , drop = FALSE]
stopifnot(
  nrow(dat) >= 4, all(is.finite(dat$beta.exposure)),
  all(is.finite(dat$beta.outcome)), all(is.finite(dat$se.exposure)),
  all(is.finite(dat$se.outcome)), all(dat$se.exposure > 0), all(dat$se.outcome > 0)
)
if (NbDistribution <= nrow(dat) / 0.05 && !legacyReplay) {
  stop("Insufficient simulation resolution; increase NbDistribution or explicitly select legacyReplay")
}
dir.create(outputDir, recursive = TRUE, showWarnings = FALSE)
set.seed(seed)

pressoResult <- mr_presso(
  BetaOutcome = "beta.outcome",
  BetaExposure = "beta.exposure",
  SdOutcome = "se.outcome",
  SdExposure = "se.exposure",
  OUTLIERtest = TRUE,
  DISTORTIONtest = TRUE,
  data = dat,
  NbDistribution = NbDistribution,
  SignifThreshold = 0.05
)

saveRDS(pressoResult, file.path(outputDir, "MRPRESSO.rds"))
capture.output(pressoResult, file = file.path(outputDir, "MRPRESSO.txt"))
fwrite(as.data.table(pressoResult[["Main MR results"]]),
  file.path(outputDir, "MRPRESSO_estimates.tsv"),
  sep = "\t", na = "NA"
)
print(pressoResult)
