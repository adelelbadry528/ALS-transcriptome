
# 05_compare_STAR_kallisto.R
# Concordance between the STAR and kallisto DESeq2 analyses (same design, same thresholds).
# Output folder: results/03_comparison

setwd(here::here())  # project root (folder with the .Rproj / .here file)

out_dir <- "results/03_comparison"
if (dir.exists(out_dir) && length(list.files(out_dir)) > 0) {
  stop("Output folder already has files; stopping to avoid overwriting")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

s <- read.delim("results/02_DESeq2/STAR/STAR_DESeq2_results_all.tsv", stringsAsFactors = FALSE)
k <- read.delim("results/02_DESeq2/kallisto/kallisto_DESeq2_results_all.tsv", stringsAsFactors = FALSE)

# strip version suffix only if present in one set (defensive; both should be versioned)
s <- s[!is.na(s$padj), ]
k <- k[!is.na(k$padj), ]

m <- merge(s[, c("gene_id", "gene_name", "baseMean", "log2FoldChange", "stat", "padj")],
           k[, c("gene_id", "baseMean", "log2FoldChange", "stat", "padj")],
           by = "gene_id", suffixes = c("_STAR", "_kallisto"))
cat("genes tested in both pipelines:", nrow(m), "\n")

thr <- function(d, lfc = 0.585) d$padj < 0.05 & abs(d$log2FoldChange_STAR) >= lfc
dir_of <- function(x) ifelse(x > 0, "up", "down")

# ---- Concordance of effect sizes and test statistics ----
cat("\n=== Correlation of log2FC (all genes tested in both) ===\n")
cat("Pearson :", round(cor(m$log2FoldChange_STAR, m$log2FoldChange_kallisto), 4), "\n")
cat("Spearman:", round(cor(m$log2FoldChange_STAR, m$log2FoldChange_kallisto, method = "spearman"), 4), "\n")
cat("Pearson of Wald stat:", round(cor(m$stat_STAR, m$stat_kallisto), 4), "\n")

# ---- DEG sets (padj < 0.05 & |LFC| >= 0.585 in each pipeline) ----
sig_s <- m$padj_STAR < 0.05 & abs(m$log2FoldChange_STAR) >= 0.585
sig_k <- m$padj_kallisto < 0.05 & abs(m$log2FoldChange_kallisto) >= 0.585
both  <- sig_s & sig_k
cat("\n=== DEG overlap (padj < 0.05 & |LFC| >= 0.585) ===\n")
cat("STAR only    :", sum(sig_s & !sig_k), "\n")
cat("kallisto only:", sum(!sig_s & sig_k), "\n")
cat("both         :", sum(both), "\n")
cat("union        :", sum(sig_s | sig_k), "\n")
cat("Jaccard      :", round(sum(both) / sum(sig_s | sig_k), 4), "\n")

same_dir <- sign(m$log2FoldChange_STAR) == sign(m$log2FoldChange_kallisto)
cat("\nof the shared DEGs, same direction:", sum(both & same_dir),
    "  discordant:", sum(both & !same_dir), "\n")

# ---- Save tables ----
wt <- function(d, name) write.table(d, file.path(out_dir, name), sep = "\t",
                                    quote = FALSE, row.names = FALSE, eol = "\n")
wt(m[both & same_dir, ], "concordant_DEGs_both_same_direction.tsv")
wt(m[both & !same_dir, ], "discordant_DEGs_both_opposite_direction.tsv")
wt(m[sig_s & !sig_k, ], "STAR_only_DEGs.tsv")
wt(m[!sig_s & sig_k, ], "kallisto_only_DEGs.tsv")
wt(m, "all_genes_STAR_vs_kallisto.tsv")

# ---- Scatter plot of log2FC ----
suppressPackageStartupMessages(library(ggplot2))
m$category <- ifelse(both, "DEG in both",
               ifelse(sig_s | sig_k, "DEG in one pipeline", "not DEG"))
p <- ggplot(m, aes(log2FoldChange_STAR, log2FoldChange_kallisto, color = category)) +
  geom_point(size = 0.4, alpha = 0.5) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  scale_color_manual(values = c("DEG in both" = "firebrick",
                                "DEG in one pipeline" = "orange",
                                "not DEG" = "grey70")) +
  labs(x = "log2FC (STAR)", y = "log2FC (kallisto)",
       title = "STAR vs kallisto: ALS vs Control log2FC") +
  theme_bw()
ggsave(file.path(out_dir, "STAR_vs_kallisto_log2FC_scatter.png"), p, width = 7, height = 6, dpi = 300)

cat("\nSaved to", out_dir, ":\n")
print(list.files(out_dir))
