#!/usr/bin/env Rscript
# Genome-wide f_dM Manhattan plots with regulatory-gene annotations.
# usage:
#   Rscript fdM_manhattan_regulatory.R <label> <localfstats_dir> <fai> <outdir> <topN> [hot_quantile] [regulatory_tsv] [genes_bed]
suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(grid)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
  stop("usage: Rscript fdM_manhattan_regulatory.R <label> <localfstats_dir> <fai> <outdir> <topN> [hot_quantile] [regulatory_tsv] [genes_bed]")
}

label <- args[1]
lfdir <- args[2]
fai <- args[3]
outdir <- args[4]
topN <- as.integer(args[5])
hot_quantile <- if (length(args) >= 6) as.numeric(args[6]) else 0.99
regulatory_tsv <- if (length(args) >= 7) args[7] else file.path(getwd(), "regulatory_genes.tsv")
genes_bed <- if (length(args) >= 8) args[8] else file.path(outdir, "genes.bed")

if (!file.exists(fai)) stop("missing fai: ", fai)
if (!file.exists(regulatory_tsv)) stop("missing regulatory gene table: ", regulatory_tsv)
if (!file.exists(genes_bed)) stop("missing genes bed: ", genes_bed)

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

pct_num <- as.integer(round((1 - hot_quantile) * 100))
pct_tag <- paste0("top", pct_num, "pct")
pct_label <- paste0("top ", pct_num, "%")
empty_overlap <- data.frame(
  gene_id = character(),
  gene_name = character(),
  trait = character(),
  qtl = character(),
  trio = character(),
  chr = character(),
  gene_start = numeric(),
  gene_end = numeric(),
  windowStart = numeric(),
  windowEnd = numeric(),
  pos = numeric(),
  f_dM = numeric(),
  stringsAsFactors = FALSE
)

fa <- read.table(fai, sep = "\t", stringsAsFactors = FALSE)
chrlen <- data.frame(chr = fa[, 1], len = as.numeric(fa[, 2]), stringsAsFactors = FALSE)
keep <- sprintf("DH%02d", 1:12)
chrlen <- chrlen[chrlen$chr %in% keep, ]
chrlen <- chrlen[order(chrlen$chr), ]
chrlen$offset <- cumsum(c(0, head(chrlen$len, -1)))
axis_df <- data.frame(chr = chrlen$chr, center = chrlen$offset + chrlen$len / 2)
axis_vline_df <- data.frame(xint = chrlen$offset[-1], stringsAsFactors = FALSE)

read_lf <- function(path) {
  d <- read.table(path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  d[is.finite(d$f_dM) & d$chr %in% chrlen$chr, , drop = FALSE]
}

files <- list.files(lfdir, pattern = "_localFstats__50_5.txt$", full.names = TRUE)
if (!length(files)) stop("no localFstats files found in: ", lfdir)

summ <- do.call(rbind, lapply(files, function(path) {
  d <- read_lf(path)
  if (!nrow(d)) return(NULL)
  trio <- sub("_localFstats__50_5.txt$", "", basename(path))
  parts <- strsplit(trio, "_", fixed = TRUE)[[1]]
  data.frame(
    trio = trio,
    P1 = parts[1],
    P2 = parts[2],
    P3 = parts[3],
    nwin = nrow(d),
    mean_fdM = mean(d$f_dM),
    median_fdM = median(d$f_dM),
    max_fdM = max(d$f_dM),
    q_fdM = as.numeric(quantile(d$f_dM, hot_quantile)),
    stringsAsFactors = FALSE
  )
}))
summ <- summ[order(-summ$mean_fdM), ]
write.table(
  summ,
  file.path(outdir, paste0(label, "_trio_summary.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

sel <- head(summ$trio, topN)
cat("[", label, "] selected trios:\n", paste(sel, collapse = "\n "), "\n", sep = "")

load_trio <- function(trio) {
  d <- read_lf(file.path(lfdir, paste0(trio, "_localFstats__50_5.txt")))
  d <- merge(d, chrlen[, c("chr", "offset")], by = "chr")
  d$pos <- (d$windowStart + d$windowEnd) / 2 + d$offset
  d$trio <- trio
  d
}

alldat <- do.call(rbind, lapply(sel, load_trio))
alldat$chr <- factor(alldat$chr, levels = chrlen$chr)
alldat$trio <- factor(alldat$trio, levels = sel)
alldat$chrcol <- ifelse(as.integer(alldat$chr) %% 2 == 0, "even", "odd")
thr <- alldat %>%
  group_by(trio) %>%
  summarise(t = as.numeric(quantile(f_dM, hot_quantile)), .groups = "drop")
alldat <- merge(alldat, thr, by = "trio")
alldat$trio <- factor(alldat$trio, levels = sel)
alldat$hot <- alldat$f_dM >= alldat$t

write_bed <- function(df, path) {
  b <- df[, c("chr", "windowStart", "windowEnd", "f_dM", "trio")]
  b <- b[order(b$chr, b$windowStart), ]
  write.table(b, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}

hot_windows <- subset(alldat, hot)
write_bed(hot_windows, file.path(outdir, paste0(label, "_hot_", pct_tag, "_union.bed")))
best <- sel[1]
write_bed(subset(hot_windows, trio == best), file.path(outdir, paste0(label, "_hot_", pct_tag, "_", best, ".bed")))

save_scatter_raster_pdf <- function(raster_plot, overlay_plot, path, width, height, dpi = 300) {
  if (!requireNamespace("png", quietly = TRUE)) {
    stop("package 'png' is required for raster PDF output")
  }

  png_path <- tempfile(fileext = ".png")
  on.exit(unlink(png_path), add = TRUE)

  grDevices::png(
    filename = png_path,
    width = width,
    height = height,
    units = "in",
    res = dpi,
    bg = "white"
  )
  print(raster_plot)
  grDevices::dev.off()

  raster_img <- png::readPNG(png_path)
  overlay_grob <- ggplot2::ggplotGrob(overlay_plot)

  if (capabilities("cairo")) {
    grDevices::cairo_pdf(path, width = width, height = height)
  } else {
    grDevices::pdf(path, width = width, height = height, useDingbats = FALSE)
  }
  grid::grid.newpage()
  grid::grid.raster(
    raster_img,
    x = 0.5,
    y = 0.5,
    width = grid::unit(1, "npc"),
    height = grid::unit(1, "npc"),
    just = "center",
    interpolate = FALSE
  )
  grid::grid.draw(overlay_grob)
  grDevices::dev.off()
}

genes <- read.table(genes_bed, sep = "\t", header = FALSE, stringsAsFactors = FALSE)
colnames(genes)[1:4] <- c("chr", "gene_start", "gene_end", "gene_id")
genes <- genes[, c("chr", "gene_start", "gene_end", "gene_id")]

reg <- read.table(
  regulatory_tsv,
  sep = "\t",
  header = TRUE,
  quote = "",
  comment.char = "",
  fill = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
reg <- data.frame(
  trait = reg[["Trait"]],
  qtl = reg[["QTL"]],
  gene_id = reg[["Gene ID"]],
  gene_name = reg[["Gene Name"]],
  stringsAsFactors = FALSE
)
reg <- reg[!is.na(reg$gene_id) & reg$gene_id != "", , drop = FALSE]

reg_pos <- merge(reg, genes, by = "gene_id")
label_df <- data.frame()

if (nrow(reg_pos) && nrow(hot_windows)) {
  overlaps <- merge(
    hot_windows[, c("trio", "chr", "windowStart", "windowEnd", "pos", "f_dM")],
    reg_pos,
    by = "chr"
  )
  overlaps <- overlaps[overlaps$gene_start <= overlaps$windowEnd & overlaps$gene_end >= overlaps$windowStart, , drop = FALSE]

  if (nrow(overlaps)) {
    label_df <- overlaps %>%
      mutate(
        label = ifelse(
          !is.na(gene_name) & trimws(gene_name) != "",
          gene_name,
          qtl
        )
      ) %>%
      filter(!is.na(label) & trimws(label) != "") %>%
      group_by(trio, gene_id) %>%
      slice_max(order_by = f_dM, n = 1, with_ties = FALSE) %>%
      ungroup() %>%
      group_by(trio) %>%
      arrange(desc(f_dM), .by_group = TRUE) %>%
      mutate(label_rank = row_number()) %>%
      ungroup()

    trio_max <- alldat %>%
      group_by(trio) %>%
      summarise(max_fdM = max(f_dM), .groups = "drop")
    label_df <- merge(label_df, trio_max, by = "trio")

    overlap_out <- label_df[, c(
      "gene_id", "gene_name", "trait", "qtl", "trio", "chr",
      "gene_start", "gene_end", "windowStart", "windowEnd", "pos", "f_dM"
    )]
    overlap_out <- overlap_out[order(overlap_out$trio, -overlap_out$f_dM), ]
    write.table(
      overlap_out,
      file.path(outdir, paste0(label, "_", pct_tag, "_regulatory_overlap.tsv")),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )

    label_df$label_y <- pmin(label_df$f_dM + 0.08 + ((label_df$label_rank - 1) %% 4) * 0.05, 0.95)
  } else {
    write.table(
      empty_overlap,
      file.path(outdir, paste0(label, "_", pct_tag, "_regulatory_overlap.tsv")),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
  }
} else {
  write.table(
    empty_overlap,
    file.path(outdir, paste0(label, "_", pct_tag, "_regulatory_overlap.tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

trait_cols <- NULL
if (nrow(label_df)) {
  traits <- sort(unique(label_df$trait))
  trait_cols <- setNames(grDevices::hcl.colors(length(traits), "Dark 3"), traits)
}

plot_base <- ggplot(alldat, aes(pos, f_dM)) +
  scale_x_continuous(
    breaks = NULL,
    expand = expansion(mult = 0.01)
  ) +
  scale_y_continuous(
    breaks = seq(-1, 1, by = 0.5),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  facet_wrap(~trio, ncol = 1, strip.position = "right") +
  labs(
    x = "Chromosome",
    y = "f_dM",
    title = paste0(label, " dataset: genome-wide f_dM (50-SNP windows, step 5); red = ", pct_label)
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_text(margin = margin(t = 18)),
    strip.text.y.right = element_text(angle = 0, hjust = 0),
    plot.margin = margin(5.5, 120, 36, 5.5)
  ) +
  coord_cartesian(ylim = c(-1, 1), clip = "off")

point_layers <- list(
  geom_point(data = subset(alldat, chrcol == "odd"), color = "grey25", size = 0.28, alpha = 0.6),
  geom_point(data = subset(alldat, chrcol == "even"), color = "grey60", size = 0.28, alpha = 0.6),
  geom_point(data = hot_windows, color = "#D7263D", size = 0.42)
)

vector_layers <- list(
  geom_hline(yintercept = 0, color = "grey70", linewidth = 0.3),
  geom_vline(
    data = axis_vline_df,
    aes(xintercept = xint),
    color = "grey86",
    linewidth = 0.2,
    inherit.aes = FALSE
  )
)

base_text_hidden_theme <- theme(
  axis.text.x = element_text(colour = "transparent"),
  axis.text.y = element_text(colour = "transparent"),
  axis.title.x = element_text(colour = "transparent"),
  axis.title.y = element_text(colour = "transparent"),
  strip.text.y.right = element_text(angle = 0, hjust = 0, colour = "transparent"),
  plot.title = element_text(colour = "transparent"),
  legend.text = element_text(colour = "transparent"),
  legend.title = element_text(colour = "transparent")
)

scatter_only_theme <- theme(
  plot.background = element_rect(fill = "transparent", colour = NA),
  panel.background = element_rect(fill = "transparent", colour = NA),
  panel.border = element_rect(fill = NA, colour = "transparent"),
  panel.grid.major = element_line(colour = "transparent"),
  panel.grid.minor = element_line(colour = "transparent"),
  axis.text.x = element_text(colour = "transparent"),
  axis.text.y = element_text(colour = "transparent"),
  axis.title.x = element_text(colour = "transparent"),
  axis.title.y = element_text(colour = "transparent"),
  axis.ticks.x = element_line(colour = "transparent"),
  axis.ticks.y = element_line(colour = "transparent"),
  strip.background = element_rect(fill = "transparent", colour = NA),
  strip.text.y.right = element_text(angle = 0, hjust = 0, colour = "transparent"),
  plot.title = element_text(colour = "transparent"),
  legend.text = element_text(colour = "transparent"),
  legend.title = element_text(colour = "transparent"),
  legend.background = element_rect(fill = "transparent", colour = NA),
  legend.box.background = element_rect(fill = "transparent", colour = NA),
  legend.key = element_rect(fill = "transparent", colour = NA)
)

overlay_text_theme <- theme(
  plot.background = element_rect(fill = "transparent", colour = NA),
  panel.background = element_rect(fill = "transparent", colour = NA),
  panel.border = element_rect(fill = NA, colour = "transparent"),
  panel.grid.major = element_line(colour = "transparent"),
  panel.grid.minor = element_line(colour = "transparent"),
  axis.ticks.x = element_line(colour = "transparent"),
  axis.ticks.y = element_line(colour = "transparent"),
  axis.line = element_line(colour = "transparent"),
  strip.background = element_rect(fill = "transparent", colour = NA),
  legend.background = element_rect(fill = "transparent", colour = NA),
  legend.box.background = element_rect(fill = "transparent", colour = NA),
  legend.key = element_rect(fill = "transparent", colour = NA)
)

p_png <- plot_base + vector_layers + point_layers
p_overlay <- plot_base + overlay_text_theme

chr_axis_df <- data.frame(
  trio = factor(tail(sel, 1), levels = sel),
  pos = axis_df$center,
  label = sub("DH", "", axis_df$chr),
  tick_y = -1.035,
  label_y = -1.105,
  stringsAsFactors = FALSE
)

axis_label_layers <- list(
  geom_segment(
    data = chr_axis_df,
    aes(x = pos, xend = pos, y = -1, yend = tick_y),
    color = "grey55",
    linewidth = 0.22,
    inherit.aes = FALSE,
    show.legend = FALSE
  ),
  geom_text(
    data = chr_axis_df,
    aes(x = pos, y = label_y, label = label),
    color = "grey20",
    size = 2.3,
    vjust = 1,
    inherit.aes = FALSE,
    show.legend = FALSE
  )
)

p_png <- p_png + axis_label_layers
p_overlay <- p_overlay + axis_label_layers
p_raster <- plot_base + vector_layers + point_layers + base_text_hidden_theme

if (nrow(label_df)) {
  legend_df <- label_df[!duplicated(label_df$trait), c("trait"), drop = FALSE]
  legend_df$x <- axis_df$center[1]
  legend_df$y <- -1
  legend_layer <- geom_point(
    data = legend_df,
    aes(x = x, y = y, color = trait),
    size = 0.01,
    alpha = 0,
    inherit.aes = FALSE,
    show.legend = TRUE
  )

  label_layers <- list(
    geom_segment(
      data = label_df,
      aes(x = pos, xend = pos, y = f_dM, yend = label_y, color = trait),
      linewidth = 0.25,
      alpha = 0.75,
      inherit.aes = FALSE,
      show.legend = FALSE
    ),
    geom_text(
      data = label_df,
      aes(x = pos, y = label_y, label = label, color = trait),
      angle = 0,
      hjust = 0,
      size = 2.3,
      fontface = "bold",
      inherit.aes = FALSE,
      show.legend = FALSE
    )
  )

  p_png <- p_png +
    legend_layer +
    label_layers +
    scale_color_manual(values = trait_cols, name = "Trait") +
    guides(color = guide_legend(override.aes = list(alpha = 1, size = 3)))

  p_raster <- p_raster +
    legend_layer +
    scale_color_manual(values = trait_cols, name = "Trait") +
    guides(color = guide_legend(override.aes = list(alpha = 0, size = 3)))

  p_overlay <- p_overlay +
    legend_layer +
    label_layers +
    scale_color_manual(values = trait_cols, name = "Trait") +
    guides(color = guide_legend(override.aes = list(alpha = 1, size = 3)))
} else {
  no_overlap_layer <- annotate("text", x = Inf, y = Inf, label = "No regulatory-gene overlap", hjust = 1.05, vjust = 1.5, size = 3, color = "grey35")
  p_png <- p_png + no_overlap_layer
  p_overlay <- p_overlay + no_overlap_layer
}

h <- 1.5 * length(sel) + 1
ggsave(file.path(outdir, paste0(label, "_manhattan_fdM.png")), p_png, width = 11, height = h, dpi = 300, limitsize = FALSE)
save_scatter_raster_pdf(
  raster_plot = p_raster,
  overlay_plot = p_overlay,
  path = file.path(outdir, paste0(label, "_manhattan_fdM.pdf")),
  width = 11,
  height = h,
  dpi = 600
)

cat(
  "DONE regulatory manhattan for", label,
  "| best trio:", best,
  "| hot windows:", nrow(hot_windows),
  "| labeled genes:", nrow(label_df), "\n"
)
