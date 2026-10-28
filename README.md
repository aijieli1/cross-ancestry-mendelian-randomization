# Cross-ancestry Mendelian randomization

Sequential R scripts for T2D–alanine MR. Edit the filenames and settings at the top; run line by line in RStudio or with Rscript. Each run handles one ancestry, direction and setting. Reverse the traits and input files for the reverse direction; keep separate output directories.

`01_Prepare_EAS.R` → `02_Trait_Query.R` → `02_Confounders.R` → `03_MR.R` → `04_Plots.R` → `05_MRPRESSO.R`.

MR directly calls TwoSampleMR's `harmonise_data()`, `mr(dat)`, `mr_heterogeneity()` and `mr_pleiotropy_test()` with their defaults. Output beta/SE/P is always retained; OR output is added only for T2D outcomes. No extra clumping occurs in MR. Plotting uses the original four TwoSampleMR plot functions.

Use ancestry-matched LD, P<5e-8, 1000 kb and F>10; primary r²=0.001, EAS sensitivity r²=0.1. EAS alanine selection uses discovery P and harmonized effect beta/SE. Reuse reviewed trait evidence and confirmed self-trait rows; do not pool ancestries. Skip filtering for the unfiltered branch. Frozen EUR primary instruments remain the reproduction inputs (final retained counts 178/399); `01_Prepare_EUR_Adapted.R` is an adaptation, not a recovered historical preparation command.

MR-PRESSO: EAS and EUR unfiltered use 20000 draws. EAS uses seed 1 per direction. The historical EUR unfiltered batch set seed 1 once for both directions; exact stochastic replay of its second direction requires that run's RNG state. EUR filtered legacy replay uses 1000 draws, seed 20260822 (Ala→T2D) or 20260823 (reverse), and `legacyReplay=TRUE`; its outlier resolution is inadequate. Full fits are saved as RDS. Original EUR main MR had no recorded seed: bootstrap-derived values need not repeat exactly. EAS MR uses seed 1; the seed can be edited at the top.

GWAS outcome columns: snpid,chr,bp,a1,a2,beta,se,eaf,pval,N. Exposure columns use TwoSampleMR's SNP and *.exposure names. Packages: TwoSampleMR, data.table, MRPRESSO; optional FastTraitR/readxl. Input data and PLINK/LD files are supplied separately. No analysis data or process reports are included.

Version evidence: the retained EAS revision runtime record and the 2026-10-28 code-verification log identify TwoSampleMR 0.6.30. The original EUR analysis version has not been independently recovered from retained runtime records. The Supplementary Note reports 0.6.7; that manuscript statement is not verified historical runtime evidence. These records do not establish a single version for all analyses.
