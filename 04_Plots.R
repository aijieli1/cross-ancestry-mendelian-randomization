library(TwoSampleMR)
library(data.table)

inputDir <- "work/MR"
dat <- as.data.frame(fread(file.path(inputDir, "harmonised.tsv")))
mrResult <- as.data.frame(fread(file.path(inputDir, "table.MRresult.tsv")))
stopifnot(any(dat$mr_keep %in% TRUE))

pdf(file.path(inputDir, "pic.scatter_plot.pdf"), width = 7.5, height = 7)
print(mr_scatter_plot(mrResult, dat)[[1]])
dev.off()

res_single <- mr_singlesnp(dat)
fwrite(res_single, file.path(inputDir, "table.single_snp.tsv"), sep = "\t")
pdf(file.path(inputDir, "pic.forest.pdf"), width = 7, height = 5.5)
print(mr_forest_plot(res_single)[[1]])
dev.off()

pdf(file.path(inputDir, "pic.funnel_plot.pdf"), width = 7, height = 6.5)
print(mr_funnel_plot(res_single)[[1]])
dev.off()

res_loo <- mr_leaveoneout(dat)
fwrite(res_loo, file.path(inputDir, "table.leave_one_out.tsv"), sep = "\t")
pdf(file.path(inputDir, "pic.leaveoneout.pdf"), width = 7, height = 5.5)
print(mr_leaveoneout_plot(res_loo)[[1]])
dev.off()
