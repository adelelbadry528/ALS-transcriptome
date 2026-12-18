# 05b_comparison_summary.R
# Numeric summary of the STAR vs kallisto concordance. Read-only on the DESeq2 results;
# writes ONE text file: results/03_comparison/STAR_vs_kallisto_summary.txt (also printed on screen).

setwd(here::here())  # project root (folder with the .Rproj / .here file)

out_file <- "results/03_comparison/STAR_vs_kallisto_summary.txt"
if (file.exists(out_file)) stop("Summary file already exists; stopping to avoid overwriting")
dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)

sink(out_file, split = TRUE)
tryCatch({
  s <- read.delim("results/02_DESeq2/STAR/STAR_DESeq2_results_all.tsv", stringsAsFactors = FALSE)
  k <- read.delim("results/02_DESeq2/kallisto/kallisto_DESeq2_results_all.tsv", stringsAsFactors = FALSE)
  s <- s[!is.na(s$padj), ]
  k <- k[!is.na(k$padj), ]
  m <- merge(s[, c("gene_id", "gene_name", "baseMean", "log2FoldChange", "stat", "padj")],
             k[, c("gene_id", "baseMean", "log2FoldChange", "stat", "padj")],
             by = "gene_id", suffixes = c("_STAR", "_kallisto"))
  cat("genes tested in STAR:", nrow(s), "  in kallisto:", nrow(k), "  in both:", nrow(m), "\n")

  cat("\n=== concordance (genes tested in both) ===\n")
  cat(sprintf("Pearson  log2FC   : %.4f\n", cor(m$log2FoldChange_STAR, m$log2FoldChange_kallisto)))
  cat(sprintf("Spearman log2FC   : %.4f\n", cor(m$log2FoldChange_STAR, m$log2FoldChange_kallisto, method = "spearman")))
  cat(sprintf("Pearson  Wald stat: %.4f\n", cor(m$stat_STAR, m$stat_kallisto)))

  sS   <- m$padj_STAR < 0.05 & abs(m$log2FoldChange_STAR) >= 0.585
  sK   <- m$padj_kallisto < 0.05 & abs(m$log2FoldChange_kallisto) >= 0.585
  both <- sS & sK
  same <- sign(m$log2FoldChange_STAR) == sign(m$log2FoldChange_kallisto)

  cat("\n=== DEG overlap (padj < 0.05 & |log2FC| >= 0.585, restricted to genes tested in both) ===\n")
  cat("STAR total:", sum(sS), "   kallisto total:", sum(sK), "\n")
  cat("both:", sum(both), "   STAR only:", sum(sS & !sK), "   kallisto only:", sum(!sS & sK), "\n")
  cat(sprintf("Jaccard: %.4f\n", sum(both) / sum(sS | sK)))
  cat("shared DEGs, same direction:", sum(both & same), "   opposite direction:", sum(both & !same), "\n")
  cat("up in both:", sum(both & m$log2FoldChange_STAR > 0 & m$log2FoldChange_kallisto > 0),
      "   down in both:", sum(both & m$log2FoldChange_STAR < 0 & m$log2FoldChange_kallisto < 0), "\n")

  cat("\n=== shared DEGs with the largest log2FC disagreement (top 10) ===\n")
  x <- m[both, ]
  x$diff <- x$log2FoldChange_kallisto - x$log2FoldChange_STAR
  print(head(x[order(-abs(x$diff)),
               c("gene_name", "baseMean_STAR", "log2FoldChange_STAR", "log2FoldChange_kallisto",
                 "padj_STAR", "padj_kallisto")], 10), row.names = FALSE)

  cat("\n=== key genes ===\n")
  key <- c("HOXC8", "HOXC10", "NEFL", "STMN2", "CHAT", "S100A9", "CHI3L2", "CCL2", "XIST", "RPS4Y1", "KDM5D")
  print(m[m$gene_name %in% key,
          c("gene_name", "log2FoldChange_STAR", "log2FoldChange_kallisto", "padj_STAR", "padj_kallisto")],
        row.names = FALSE)
}, finally = sink())

cat("\nSaved:", out_file, "\n")
