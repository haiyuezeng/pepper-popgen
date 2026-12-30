#!/usr/bin/env Rscript
# QQ and Manhattan plot for one fastGWA result table (columns: SNP CHR POS P).
# Generalised from the per-trait script run_1_gwas.R (identical plotting parameters).
# usage: Rscript gwas_cmplot.R <GWAS_table.csv> <out.pdf> [n_snps=156348860]
library(CMplot)
args   <- commandArgs(trailingOnly = TRUE)
infile <- args[1]
outpdf <- args[2]
n_snps <- if (length(args) >= 3) as.numeric(args[3]) else 156348860

gwas <- read.csv(infile, sep = "")
pdf(outpdf, width = 14, height = 6)
CMplot(gwas, plot.type = "q", threshold = 0.05)
CMplot(gwas, plot.type = "m",
       threshold = c(0.01, 0.05) / n_snps,
       threshold.col = c('grey', 'black'),
       threshold.lty = c(1, 2),
       threshold.lwd = c(1, 1),
       amplify = TRUE,
       signal.cex = c(1, 1),
       signal.pch = c(20, 20),
       signal.col = c("red", "orange"))
dev.off()
