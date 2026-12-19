# 18_leave_one_out.R
# Influence of single samples on the main STAR model (~ sex + condition).
# Each of the 12 samples is left out in turn (SRR32032820, the ALS sample closest
# to the controls on PC1, is the one of main interest). For each refit: number of
# DEGs (padj < 0.05, |log2FC| >= 0.585), overlap with the main DEGs, correlation of
# the Wald statistic with the main model, and the key genes.
# Leaving out the only male control (SRR32032824) makes sex and condition harder to
# separate, so that refit is reported but should be read with care.
# Output: results/12_leave_one_out/ (never overwritten)

setwd(here::here())
suppressPackageStartupMessages(library(DESeq2))

out_dir <- "results/12_leave_one_out"
if (dir.exists(out_dir) && length(list.files(out_dir))) stop("Output folder not empty: ", out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
sink(file.path(out_dir, "summary.txt"), split = TRUE)

LFC <- 0.585; ALPHA <- 0.05
key <- c("CHAT", "STMN2", "NEFL", "CCL2", "CHI3L2", "S100A9", "SPP1", "RIPK1", "RIPK3", "HOXC8", "HOXC10")
meta <- read.csv("metadata_extended.csv", stringsAsFactors = FALSE)
star <- read.delim("counts/STAR_gene_counts_matrix.tsv", check.names = FALSE)
counts <- as.matrix(star[, -1]); rownames(counts) <- star$gene_id
stopifnot(identical(colnames(counts), meta$sample)); storage.mode(counts) <- "integer"
main <- read.delim("results/02_DESeq2/STAR/STAR_DESeq2_results_all.tsv", stringsAsFactors = FALSE)
g2n  <- setNames(main$gene_name, main$gene_id)

fit <- function(keep) {
  cd <- data.frame(condition = factor(meta$condition[keep], levels = c("Control", "ALS")),
                   sex = factor(meta$sex[keep], levels = c("Female", "Male")), row.names = meta$sample[keep])
  x <- counts[, keep]
  x <- x[rowSums(x >= 10) >= 4, ]
  results(DESeq(DESeqDataSetFromMatrix(x, cd, ~ sex + condition), quiet = TRUE), name = "condition_ALS_vs_Control", alpha = ALPHA)
}
deg <- function(r) rownames(r)[!is.na(r$padj) & r$padj < ALPHA & abs(r$log2FoldChange) >= LFC]

r0 <- fit(rep(TRUE, 12)); d0 <- deg(r0)
cat("Main model DEGs:", length(d0), "\n\n")
rows <- list(); keytab <- data.frame(gene = key)
for (i in seq_len(12)) {
  s <- meta$sample[i]; r <- fit(seq_len(12) != i); d <- deg(r)
  g <- intersect(rownames(r), rownames(r0)); ok <- !is.na(r[g, "stat"]) & !is.na(r0[g, "stat"])
  rows[[i]] <- data.frame(left_out = s, condition = meta$condition[i], sex = meta$sex[i], DEGs = length(d),
                          shared_with_main = length(intersect(d, d0)), lost = length(setdiff(d0, d)),
                          new = length(setdiff(d, d0)),
                          wald_r_vs_main = round(cor(r[g, "stat"][ok], r0[g, "stat"][ok]), 3))
  j <- match(key, g2n[rownames(r)])
  keytab[[paste0(s, "_padj")]] <- signif(r$padj[j], 2)
}
tab <- do.call(rbind, rows)
cat("=== Leave-one-out refits ===\n"); print(tab, row.names = FALSE)
cat("\nKey genes still padj < 0.05 in all 12 refits:",
    paste(key[apply(keytab[, -1] < ALPHA, 1, function(v) all(v, na.rm = FALSE))], collapse = ", "), "\n")
cat("\n=== Key genes, padj without SRR32032820 ===\n")
print(data.frame(gene = key, main_padj = signif(r0$padj[match(key, g2n[rownames(r0)])], 2),
                 without_SRR32032820 = keytab$SRR32032820_padj), row.names = FALSE)
write.csv(tab, file.path(out_dir, "leave_one_out_summary.csv"), row.names = FALSE)
write.csv(keytab, file.path(out_dir, "key_genes_padj_leave_one_out.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
sink()
