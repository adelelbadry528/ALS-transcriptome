# 02_exploratory_QC_kallisto.R
# Exploratory QC for the kallisto gene-level data (tximport object):
# library sizes, filtering, VST, PCA, heatmaps.
# Output folder: results/01_exploratory/kallisto

setwd(here::here())  # project root (folder with the .Rproj / .here file)

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(pheatmap)
})

# ---- 0) Output folder (refuse to overwrite) ----
out_dir <- "results/01_exploratory/kallisto"
if (dir.exists(out_dir) && length(list.files(out_dir)) > 0) {
  stop("Output folder already has files; stopping to avoid overwriting")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 1) Load tximport object + metadata ----
meta <- read.csv("metadata.csv", stringsAsFactors = FALSE)
txi  <- readRDS("results/kallisto_tximport/kallisto_txi_gene.rds")

stopifnot(identical(colnames(txi$counts), meta$sample))
stopifnot(!anyNA(txi$counts), all(txi$counts >= 0))

coldata <- data.frame(
  condition = factor(meta$condition, levels = c("Control", "ALS")),
  row.names = meta$sample
)

cat("=== tximport object ===\n")
cat("dim(counts):", dim(txi$counts), "\n")
cat("countsFromAbundance:", txi$countsFromAbundance, "(expect 'no')\n")
print(table(coldata$condition))

# ---- 2) Library sizes (sum of estimated counts) ----
lib <- data.frame(sample = colnames(txi$counts),
                  condition = coldata$condition,
                  library_size = round(colSums(txi$counts)),
                  genes_detected = colSums(txi$counts > 0))
cat("\n=== Library sizes (kallisto estimated counts) ===\n")
print(lib, row.names = FALSE)
write.table(lib, file.path(out_dir, "library_sizes.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

p_lib <- ggplot(lib, aes(x = sample, y = library_size / 1e6, fill = condition)) +
  geom_col() +
  labs(y = "Estimated counts (millions)", x = NULL,
       title = "kallisto: library size per sample (gene-level estimated counts)") +
  theme_bw() + theme(axis.text.x = element_text(angle = 60, hjust = 1))
ggsave(file.path(out_dir, "library_sizes.png"), p_lib, width = 8, height = 5, dpi = 300)

# ---- 3) DESeqDataSet from tximport (keeps length offsets) ----
dds <- DESeqDataSetFromTximport(txi, colData = coldata, design = ~ condition)

# ---- 4) Low-count filtering (same rule as STAR: >= 10 counts in >= 4 samples) ----
keep <- rowSums(counts(dds) >= 10) >= 4
cat("\n=== Filtering ===\n")
cat("genes before:", nrow(dds), " kept:", sum(keep), " removed:", sum(!keep), "\n")
dds <- dds[keep, ]

# ---- 5) VST (blind) ----
vsd  <- vst(dds, blind = TRUE)
vmat <- assay(vsd)

# ---- 6) PCA (top 500 most variable genes) ----
pca <- plotPCA(vsd, intgroup = "condition", ntop = 500, returnData = TRUE)
pv <- round(100 * attr(pca, "percentVar"))
cat("\n=== PCA: percent variance (PC1, PC2) ===\n")
print(pv)
write.table(pca, file.path(out_dir, "pca_coordinates.tsv"), sep = "\t",
            quote = FALSE, row.names = TRUE)

p_pca <- ggplot(pca, aes(PC1, PC2, color = condition, label = name)) +
  geom_point(size = 3) +
  geom_text(vjust = -0.8, size = 3, show.legend = FALSE) +
  labs(x = paste0("PC1: ", pv[1], "% variance"),
       y = paste0("PC2: ", pv[2], "% variance"),
       title = "kallisto: PCA (VST, top 500 variable genes)") +
  theme_bw()
ggsave(file.path(out_dir, "pca_PC1_PC2.png"), p_pca, width = 7, height = 5, dpi = 300)

# ---- 7) Sample distance heatmap + correlation heatmap ----
ann <- data.frame(condition = coldata$condition, row.names = rownames(coldata))

d <- as.matrix(dist(t(vmat)))
pheatmap(d, annotation_col = ann, annotation_row = ann,
         main = "kallisto: sample-to-sample Euclidean distance (VST)",
         filename = file.path(out_dir, "sample_distance_heatmap.png"),
         width = 8, height = 7)

cm <- cor(vmat)
pheatmap(cm, annotation_col = ann, annotation_row = ann,
         main = "kallisto: sample correlation (Pearson, VST)",
         filename = file.path(out_dir, "sample_correlation_heatmap.png"),
         width = 8, height = 7)

cat("\n=== Mean correlation of each sample vs the other 11 (VST) ===\n")
print(round(sapply(seq_len(ncol(cm)), function(i) mean(cm[i, -i])) |>
              setNames(colnames(cm)), 4))

# ---- 8) Save objects + session ----
saveRDS(vmat, file.path(out_dir, "kallisto_vst_matrix.rds"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

cat("\nSaved to", out_dir, ":\n")
print(list.files(out_dir))