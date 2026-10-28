library(FastTraitR)
library(readxl)
library(data.table)

instrumentFile <- "work/instruments/EAS/Ala_r2_0.001_F_pass.tsv"
outputFile <- "work/trait_query/EAS/Ala.tsv"
instrumentFile <- normalizePath(instrumentFile, mustWork = TRUE)
dir.create(dirname(outputFile), recursive = TRUE, showWarnings = FALSE)
outputFile <- file.path(normalizePath(dirname(outputFile)), basename(outputFile))
setwd(dirname(outputFile))
stopifnot(!file.exists("SNP_trait.xlsx"))
look_trait(file_name = instrumentFile, pval = 1e-5)
stopifnot(file.exists("SNP_trait.xlsx"))
evidence <- as.data.table(read_excel("SNP_trait.xlsx"))
fwrite(evidence, outputFile, sep = "\t")
