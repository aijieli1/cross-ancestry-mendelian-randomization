suppressPackageStartupMessages({
  library(FastTraitR)
  library(data.table)
  library(readxl)
})
look_trait(file_name = "work/eas/current/mr/results/instruments/Ala_QUERY_UNION.tsv", pval = 1e-5, out_file = "work/eas/current/mr/results/confounder_query/Ala/RAW_FASTTRAIT.xlsx")
fwrite(as.data.table(read_excel("work/eas/current/mr/results/confounder_query/Ala/RAW_FASTTRAIT.xlsx")), "work/eas/current/mr/results/confounder_query/Ala/RAW_FASTTRAIT.tsv", sep = "\t", quote = TRUE, na = "NA")
