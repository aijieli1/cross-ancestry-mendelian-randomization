suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(data.table)
  library(ggplot2)
})
setDTthreads(2)
args = commandArgs(TRUE)
stopifnot(length(args) == 2)
pair = args[1]
label = args[2]
out = file.path(pair, "diagnostics")
dir.create(out, showWarnings = FALSE)
dat = as.data.frame(fread(file.path(pair, "mr_kept.tsv")))
mr_result = as.data.frame(fread(file.path(pair, "mr.tsv")))
fwrite(as.data.table(mr_singlesnp(dat)), file.path(out, "single_snp.tsv"), sep = "\t", na = "NA")
fwrite(as.data.table(mr_leaveoneout(dat)), file.path(out, "leave_one_out.tsv"), sep = "\t", na = "NA")
single = as.data.frame(fread(file.path(out, "single_snp.tsv")))
loo = as.data.frame(fread(file.path(out, "leave_one_out.tsv")))
plots = list(scatter = mr_scatter_plot(mr_result, dat), forest = mr_forest_plot(single), funnel = mr_funnel_plot(single), leave_one_out = mr_leaveoneout_plot(loo))
for (name in names(plots)) for (i in seq_along(plots[[name]])) {
  p = plots[[name]][[i]] + ggtitle(paste(label, name, sep = " | ")) + theme(plot.title = element_text(size = 10))
  height = if (name %in% c("forest", "leave_one_out")) max(5, (nrow(dat) + 5) * .14) else 5
  if (name %in% c("forest", "leave_one_out")) p = p + theme(axis.text.y = element_text(size = 8))
  ggsave(file.path(out, paste0(name, "_", i, ".pdf")), p, width = 7, height = height, limitsize = FALSE)
  ggsave(file.path(out, paste0(name, "_", i, ".png")), p, width = 7, height = height, dpi = 300, limitsize = FALSE)
}
writeLines("PASS", file.path(out, "DIAGNOSTICS_PASS"))
