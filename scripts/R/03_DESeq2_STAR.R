# 03_DESeq2_STAR.R
# DESeq2, ALS vs Control, STAR gene counts (ReadsPerGene column 4, reverse-stranded).
# Design: ~ sex + condition (reference levels: Control, Female).
# Output folder: results/02_DESeq2/STAR

setwd(here::here())  # project root (folder with the .Rproj / .here file)

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(ggplot2)
})

# ---- 0) Output folder (refuse to overwrite) ----
out_dir <- "results/02_DESeq2/STAR"
if (dir.exists(out_dir) && length(list.files(out_dir)) > 0) {
  stop("Output folder already has files; stopping to avoid overwriting")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 1) Inputs ----
meta <- read.csv("metadata_extended.csv", stringsAsFactors = FALSE)
star <- read.delim("counts/STAR_gene_counts_matrix.tsv", check.names = FALSE)
counts <- as.matrix(star[, -1]); rownames(counts) <- star$gene_id
stopifnot(identical(colnames(counts), meta$sample))
stopifnot(all(counts == round(counts)), all(counts >= 0), !anyNA(counts))
storage.mode(counts) <- "integer"

coldata <- data.frame(
  condition = factor(meta$condition, levels = c("Control", "ALS")),
  sex       = factor(meta$sex, levels = c("Female", "Male")),
  row.names = meta$sample
)

cat("=== Design check (rows = sex, columns = condition) ===\n")
print(table(coldata$sex, coldata$condition))
mm <- model.matrix(~ sex + condition, coldata)
cat("model matrix columns:", ncol(mm), " rank:", qr(mm)$rank, "(must be equal)\n")
stopifnot(qr(mm)$rank == ncol(mm))

tx2gene <- read.delim("kallisto/tx2gene/gencode.v50.tx2gene.tsv", stringsAsFactors = FALSE)
g2n <- unique(tx2gene[, c("gene_id", "gene_name")])
g2n <- g2n[!duplicated(g2n$gene_id), ]

# ---- 2) DESeq2 ----
dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata,
                              design = ~ sex + condition)
keep <- rowSums(counts(dds) >= 10) >= 4
cat("\ngenes before filtering:", nrow(dds), " kept:", sum(keep), "\n")
dds <- dds[keep, ]
dds <- DESeq(dds)
cat("\nresultsNames:", resultsNames(dds), "\n")

res <- results(dds, name = "condition_ALS_vs_Control", alpha = 0.05)
shr <- lfcShrink(dds, coef = "condition_ALS_vs_Control", type = "apeglm")

cat("\n=== results() summary (ALS vs Control, adjusted for sex) ===\n")
summary(res)

# ---- 3) Results tables ----
res_df <- as.data.frame(res)
stopifnot(identical(rownames(res_df), rownames(shr)))
res_df$log2FC_shrunk <- shr$log2FoldChange
res_df$lfcSE_shrunk  <- shr$lfcSE
res_df <- cbind(gene_id   = rownames(res_df),
                gene_name = g2n$gene_name[match(rownames(res_df), g2n$gene_id)],
                res_df)
res_df <- res_df[order(res_df$padj, na.last = TRUE), ]
rownames(res_df) <- NULL

write_tsv <- function(d, name) {
  write.table(d, file.path(out_dir, name), sep = "\t", quote = FALSE, row.names = FALSE)
}
write_tsv(res_df, "STAR_DESeq2_results_all.tsv")

sig   <- !is.na(res_df$padj) & res_df$padj < 0.05
deg_a <- res_df[sig, ]
deg_b <- res_df[sig & abs(res_df$log2FoldChange) >= 0.585, ]
deg_c <- res_df[sig & abs(res_df$log2FoldChange) >= 1, ]
write_tsv(deg_a, "STAR_DEGs_padj0.05.tsv")
write_tsv(deg_b, "STAR_DEGs_padj0.05_absLFC0.585.tsv")
write_tsv(deg_c, "STAR_DEGs_padj0.05_absLFC1.tsv")

cat("\n=== DEG counts (log2FC > 0 = higher in ALS) ===\n")
count_line <- function(d, label) {
  cat(sprintf("%-36s total=%5d  up=%5d  down=%5d\n", label, nrow(d),
              sum(d$log2FoldChange > 0), sum(d$log2FoldChange < 0)))
}
count_line(deg_a, "padj < 0.05")
count_line(deg_b, "padj < 0.05 & |log2FC| >= 0.585")
count_line(deg_c, "padj < 0.05 & |log2FC| >= 1")
cat("genes tested (padj not NA):", sum(!is.na(res_df$padj)), "of", nrow(res_df), "\n")

cat("\n=== Top 15 genes by adjusted p-value ===\n")
print(head(res_df[, c("gene_name", "baseMean", "log2FoldChange", "log2FC_shrunk", "padj")], 15),
      row.names = FALSE)

# Direction sanity check: general ALS-spinal-cord expectations (reactive glia/inflammation up,
# motor-neuron markers down). Sex genes should NOT be significant because sex is in the model.
markers <- c("SPP1", "CHI3L2", "CHI3L1", "CCL2", "GFAP", "NEFL", "CHAT",
             "RIPK1", "RIPK3", "MLKL", "XIST", "RPS4Y1", "KDM5D")
mk <- res_df[res_df$gene_name %in% markers,
             c("gene_name", "baseMean", "log2FoldChange", "log2FC_shrunk", "padj")]
cat("\n=== Direction sanity check (marker genes) ===\n")
print(mk[order(mk$gene_name), ], row.names = FALSE)

# ---- 4) Plots ----
pd <- res_df[!is.na(res_df$padj), ]
pd$category <- ifelse(pd$padj < 0.05 & abs(pd$log2FoldChange) >= 0.585,
                      ifelse(pd$log2FoldChange > 0, "Up in ALS", "Down in ALS"), "Not DEG")
cols <- c("Up in ALS" = "firebrick", "Down in ALS" = "steelblue", "Not DEG" = "grey70")

p_ma <- ggplot(pd, aes(baseMean, log2FC_shrunk, color = category)) +
  geom_point(size = 0.5, alpha = 0.6) +
  scale_x_log10() +
  scale_color_manual(values = cols) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = "Mean of normalized counts", y = "log2 fold change (ALS vs Control, apeglm)",
       title = "STAR: MA plot (design ~ sex + condition)", color = NULL) +
  theme_bw()
ggsave(file.path(out_dir, "STAR_MA_plot.png"), p_ma, width = 7, height = 5, dpi = 300)

p_vol <- ggplot(pd, aes(log2FC_shrunk, -log10(pmax(padj, 1e-300)), color = category)) +
  geom_point(size = 0.5, alpha = 0.6) +
  scale_color_manual(values = cols) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = c(-0.585, 0.585), linetype = "dashed") +
  labs(x = "log2 fold change (ALS vs Control, apeglm-shrunken)",
       y = "-log10 adjusted p-value",
       title = "STAR: volcano plot (design ~ sex + condition)", color = NULL) +
  theme_bw()
ggsave(file.path(out_dir, "STAR_volcano.png"), p_vol, width = 7, height = 5, dpi = 300)

p_h <- ggplot(res_df[!is.na(res_df$pvalue) & res_df$baseMean > 1, ], aes(pvalue)) +
  geom_histogram(bins = 50, boundary = 0, fill = "grey50", color = "white") +
  labs(x = "p-value (genes with baseMean > 1)", y = "Number of genes",
       title = "STAR: p-value distribution") +
  theme_bw()
ggsave(file.path(out_dir, "STAR_pvalue_hist.png"), p_h, width = 6, height = 4, dpi = 300)

png(file.path(out_dir, "STAR_dispersion.png"), width = 1800, height = 1500, res = 300)
plotDispEsts(dds, main = "STAR: dispersion estimates")
dev.off()

# ---- 5) Save objects, provenance, session ----
saveRDS(dds, file.path(out_dir, "STAR_dds.rds"))
nc <- data.frame(gene_id = rownames(dds), counts(dds, normalized = TRUE), check.names = FALSE)
write_tsv(nc, "STAR_normalized_counts.tsv")

writeLines(c(
  "DESeq2 STAR: ALS vs Control",
  "input: counts/STAR_gene_counts_matrix.tsv (STAR ReadsPerGene column 4, reverse-stranded); metadata_extended.csv",
  "design: ~ sex + condition (reference levels: Control, Female); test: Wald; alpha = 0.05",
  "filter: >= 10 counts in >= 4 samples",
  "log2FC_shrunk = apeglm shrinkage; log2FoldChange = unshrunken estimate",
  "DEG definition: padj < 0.05 and |log2FoldChange (unshrunken)| >= 0.585 (also reported: padj only, |log2FC| >= 1)",
  paste("DESeq2 version:", as.character(packageVersion("DESeq2"))),
  paste("date:", Sys.time())
), file.path(out_dir, "STAR_DESeq2_provenance.txt"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

cat("\nSaved to", out_dir, ":\n")
print(list.files(out_dir))
