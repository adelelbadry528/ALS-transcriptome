# 06_DE_plots_v2.R
# Re-draws the DESeq2 volcano and MA plots (STAR and kallisto) using ONE consistent log2FC
# (the unshrunken estimate) for the axis AND for the DEG colouring
# (padj < 0.05 & |log2FC| >= 0.585). Original plots are kept; new ones get a _v2 suffix.

setwd(here::here())  # project root (folder with the .Rproj / .here file)
suppressPackageStartupMessages(library(ggplot2))

make_de_plots <- function(res_file, out_dir, tag) {
  v_out <- file.path(out_dir, paste0(tag, "_volcano_v2.png"))
  m_out <- file.path(out_dir, paste0(tag, "_MA_plot_v2.png"))
  if (file.exists(v_out) || file.exists(m_out)) stop(tag, ": v2 plots already exist; stopping")

  d <- read.delim(res_file, stringsAsFactors = FALSE)
  d <- d[!is.na(d$padj) & !is.na(d$log2FoldChange), ]
  d$is_deg <- d$padj < 0.05 & abs(d$log2FoldChange) >= 0.585
  d$category <- ifelse(d$is_deg,
                       ifelse(d$log2FoldChange > 0, "Up in ALS", "Down in ALS"),
                       "Not DEG")

  # diagnostic: coloured dots that sat INSIDE the +-0.585 band in the old (shrunken-axis) plots
  old_bad <- sum(d$category != "Not DEG" & abs(d$log2FC_shrunk) < 0.585)
  cat(sprintf("%-8s tested=%d  up=%d  down=%d  coloured dots inside band in the OLD plot=%d\n",
              tag, nrow(d), sum(d$category == "Up in ALS"),
              sum(d$category == "Down in ALS"), old_bad))

  cols <- c("Up in ALS" = "firebrick", "Down in ALS" = "steelblue", "Not DEG" = "grey70")

  pv <- ggplot(d, aes(log2FoldChange, -log10(pmax(padj, 1e-300)), colour = category)) +
    geom_point(size = 0.5, alpha = 0.6) +
    geom_vline(xintercept = c(-0.585, 0.585), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    scale_colour_manual(values = cols) +
    labs(x = "log2 fold change (ALS vs Control, unshrunken)",
         y = "-log10 adjusted p-value",
         title = paste0(tag, ": volcano (design ~ sex + condition)"), colour = NULL) +
    theme_bw()
  ggsave(v_out, pv, width = 7, height = 5, dpi = 300)

  pm <- ggplot(d, aes(baseMean, log2FoldChange, colour = category)) +
    geom_point(size = 0.5, alpha = 0.6) +
    geom_hline(yintercept = 0) +
    geom_hline(yintercept = c(-0.585, 0.585), linetype = "dashed") +
    scale_x_log10() +
    scale_colour_manual(values = cols) +
    labs(x = "Mean of normalized counts (baseMean, log scale)",
         y = "log2 fold change (ALS vs Control, unshrunken)",
         title = paste0(tag, ": MA plot (design ~ sex + condition)"), colour = NULL) +
    theme_bw()
  ggsave(m_out, pm, width = 7, height = 5, dpi = 300)

  invisible(d)
}

make_de_plots("results/02_DESeq2/STAR/STAR_DESeq2_results_all.tsv",
              "results/02_DESeq2/STAR", "STAR")
make_de_plots("results/02_DESeq2/kallisto/kallisto_DESeq2_results_all.tsv",
              "results/02_DESeq2/kallisto", "kallisto")
cat("\nDone: *_volcano_v2.png and *_MA_plot_v2.png saved next to the original plots.\n")
