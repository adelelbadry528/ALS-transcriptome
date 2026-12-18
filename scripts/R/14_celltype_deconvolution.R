# 14_celltype_deconvolution.R
# Relative cell-type abundance in each sample from marker genes (BRETIGEA,
# McKenzie et al. 2018: 50 markers per type, first principal component).
# These are surrogate proportion variables (relative scores, not absolute fractions).
#   1. Score neurons, astrocytes, microglia, oligodendrocytes, OPCs, endothelial cells.
#   2. Compare ALS vs Control (Wilcoxon test).
#   3. Sensitivity: STAR DESeq2 model with the neuron and microglia scores added
#      (~ neu + mic + sex + condition) to see which changes remain beyond composition.
# Caveat: marker genes are themselves differentially expressed, so step 3 is
# conservative (it can remove real disease effects together with composition).
# Output: results/08_celltype_deconvolution/ (never overwritten)

setwd(here::here())
suppressPackageStartupMessages({ library(DESeq2); library(BRETIGEA); library(ggplot2) })
set.seed(42)

out_dir <- "results/08_celltype_deconvolution"
if (dir.exists(out_dir) && length(list.files(out_dir))) stop("Output folder not empty: ", out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
sink(file.path(out_dir, "summary.txt"), split = TRUE)

LFC <- 0.585; ALPHA <- 0.05
key <- c("CHAT", "STMN2", "NEFL", "CCL2", "CHI3L2", "S100A9", "SPP1", "RIPK1", "RIPK3", "HOXC8", "HOXC10")
labels <- c(ast = "Astrocytes", end = "Endothelial", mic = "Microglia",
            neu = "Neurons", oli = "Oligodendrocytes", opc = "OPCs")

meta <- read.csv("metadata_extended.csv", stringsAsFactors = FALSE)
star <- read.delim("counts/STAR_gene_counts_matrix.tsv", check.names = FALSE)
counts <- as.matrix(star[, -1]); rownames(counts) <- star$gene_id
stopifnot(identical(colnames(counts), meta$sample))
storage.mode(counts) <- "integer"
coldata <- data.frame(condition = factor(meta$condition, levels = c("Control", "ALS")),
                      sex = factor(meta$sex, levels = c("Female", "Male")), row.names = meta$sample)
counts <- counts[rowSums(counts >= 10) >= 4, ]
main <- read.delim("results/02_DESeq2/STAR/STAR_DESeq2_results_all.tsv", stringsAsFactors = FALSE)
g2n  <- setNames(main$gene_name, main$gene_id)

# ---- 1. Cell-type scores from VST expression (gene symbols) -------------------
dds <- DESeqDataSetFromMatrix(counts, coldata, ~ sex + condition)
vs  <- assay(vst(dds, blind = TRUE))
sym <- g2n[rownames(vs)]
keep <- !is.na(sym) & !duplicated(sym)
expr <- vs[keep, ]; rownames(expr) <- sym[keep]
cat("Genes with a unique symbol:", nrow(expr), "\n")
mk <- markers_df_human_brain
cat("Markers found in the data (of 50 per type):\n")
print(sapply(split(mk$markers, mk$cell), function(g) sum(head(g, 50) %in% rownames(expr))))

props <- brainCells(expr, nMarker = 50, species = "human", method = "SVD", scale = TRUE)
props <- props[colnames(expr), , drop = FALSE]
colnames(props) <- labels[colnames(props)]
write.csv(data.frame(sample = rownames(props), condition = coldata$condition, round(props, 4)),
          file.path(out_dir, "celltype_scores.csv"), row.names = FALSE)

# ---- 2. ALS vs Control -----------------------------------------------------------
cat("\n=== Cell-type scores, ALS vs Control (Wilcoxon) ===\n")
tst <- do.call(rbind, lapply(colnames(props), function(ct) {
  x <- props[, ct]
  data.frame(cell_type = ct, median_ALS = round(median(x[coldata$condition == "ALS"]), 3),
             median_Control = round(median(x[coldata$condition == "Control"]), 3),
             p = signif(wilcox.test(x ~ coldata$condition, exact = TRUE)$p.value, 3))
}))
tst$FDR <- signif(p.adjust(tst$p, "BH"), 3)
print(tst, row.names = FALSE)
write.csv(tst, file.path(out_dir, "celltype_ALS_vs_Control.csv"), row.names = FALSE)

long <- data.frame(sample = rep(rownames(props), ncol(props)),
                   condition = rep(coldata$condition, ncol(props)),
                   cell_type = rep(colnames(props), each = nrow(props)), score = as.vector(props))
p <- ggplot(long, aes(condition, score, colour = condition)) +
  geom_boxplot(outlier.shape = NA, width = 0.5) + geom_jitter(width = 0.12, size = 2) +
  facet_wrap(~ cell_type, scales = "free_y", nrow = 2) +
  scale_colour_manual(values = c(Control = "#0072B2", ALS = "#D55E00")) +
  labs(x = NULL, y = "Relative cell-type score (BRETIGEA, SVD)",
       title = "Estimated cell-type composition, cervical spinal cord") +
  theme_bw(base_size = 12) + theme(legend.position = "none")
ggsave(file.path(out_dir, "celltype_scores_boxplot.png"), p, width = 9, height = 6, dpi = 200)

# ---- 3. DESeq2 adjusted for neuron and microglia scores -------------------------
cd2 <- cbind(coldata, neu = as.numeric(scale(props[, "Neurons"])), mic = as.numeric(scale(props[, "Microglia"])))
cat("\nCorrelation of scores with condition (ALS = 1): neurons",
    round(cor(cd2$neu, as.numeric(coldata$condition == "ALS")), 2), "| microglia",
    round(cor(cd2$mic, as.numeric(coldata$condition == "ALS")), 2), "\n")
r0 <- results(DESeq(DESeqDataSetFromMatrix(counts, coldata, ~ sex + condition), quiet = TRUE),
              name = "condition_ALS_vs_Control", alpha = ALPHA)
r1 <- results(DESeq(DESeqDataSetFromMatrix(counts, cd2, ~ neu + mic + sex + condition), quiet = TRUE),
              name = "condition_ALS_vs_Control", alpha = ALPHA)
deg <- function(r) !is.na(r$padj) & r$padj < ALPHA & abs(r$log2FoldChange) >= LFC
d0 <- deg(r0); d1 <- deg(r1)
cat("\nDEGs main model:", sum(d0), "| adjusted for neuron + microglia scores:", sum(d1),
    "(up", sum(d1 & r1$log2FoldChange > 0), "/ down", sum(d1 & r1$log2FoldChange < 0), ")",
    "| shared:", sum(d0 & d1), "\n")
i <- match(key, g2n[rownames(r0)])
kt <- data.frame(gene = key, main_log2FC = round(r0$log2FoldChange[i], 2), main_padj = signif(r0$padj[i], 2),
                 adj_log2FC = round(r1$log2FoldChange[i], 2), adj_padj = signif(r1$padj[i], 2))
cat("\n=== Key genes, main vs composition-adjusted model ===\n"); print(kt, row.names = FALSE)
write.csv(kt, file.path(out_dir, "key_genes_composition_adjusted.csv"), row.names = FALSE)
write.table(data.frame(gene_id = rownames(r1), gene_name = g2n[rownames(r1)], as.data.frame(r1)),
            file.path(out_dir, "STAR_composition_adjusted_results_all.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
sink()
