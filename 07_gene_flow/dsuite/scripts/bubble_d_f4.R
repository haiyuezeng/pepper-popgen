#!/usr/bin/env Rscript
# D-statistic / Z-score / f4-ratio bubble (lollipop) chart from BBAA.txt
# usage: Rscript bubble_d_f4.R <label> <bbaa_file> <outdir> <topN>
suppressMessages({library(ggplot2); library(dplyr)})

args   <- commandArgs(trailingOnly=TRUE)
label  <- args[1]
bbaa   <- args[2]
outdir <- args[3]
topN   <- as.integer(args[4])
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)

d <- read.table(bbaa, header=TRUE, sep="\t", stringsAsFactors=FALSE, check.names=FALSE)
colnames(d) <- c("P1","P2","P3","D","Z","p","f4ratio","BBAA","ABBA","BABA")
d$trio <- paste(d$P1, d$P2, d$P3, sep=" , ")
d$sig  <- cut(d$Z, breaks=c(-Inf,2,3,5,Inf),
              labels=c("ns (Z<2)","Z>2","Z>3","Z>5"))
d <- d[order(-d$D),]
write.table(d[,c("P1","P2","P3","D","Z","p","f4ratio")],
            file.path(outdir, paste0(label,"_BBAA_sorted.tsv")),
            sep="\t", quote=FALSE, row.names=FALSE)

dd <- head(d, min(topN, nrow(d)))
dd$trio <- factor(dd$trio, levels=rev(dd$trio))

p <- ggplot(dd, aes(x=D, y=trio)) +
  geom_segment(aes(x=0, xend=D, yend=trio), color="grey80", linewidth=0.4) +
  geom_point(aes(size=f4ratio, fill=Z), shape=21, color="grey20", stroke=0.3) +
  scale_fill_viridis_c(option="plasma", name="Z-score") +
  scale_size_continuous(name="f4-ratio\n(admixture\nproportion)", range=c(1.5,9)) +
  labs(x="D-statistic (ABBA-BABA)", y=NULL,
       title=paste0(label, " dataset: introgression signal per trio (P1 , P2 , P3)"),
       subtitle=paste0("top ", nrow(dd), " trios by D; bubble = f4-ratio, colour = Z-score")) +
  theme_bw(base_size=10) +
  theme(panel.grid.major.y=element_blank(),
        axis.text.y=element_text(size=7.5))

h <- 0.26*nrow(dd) + 2
ggsave(file.path(outdir, paste0(label,"_bubble_D_f4.png")), p, width=9, height=h, dpi=300, limitsize=FALSE)
ggsave(file.path(outdir, paste0(label,"_bubble_D_f4.pdf")), p, width=9, height=h, limitsize=FALSE)
cat("DONE bubble for", label, "| trios plotted:", nrow(dd),
    "| max D:", round(max(dd$D),3), "\n")
