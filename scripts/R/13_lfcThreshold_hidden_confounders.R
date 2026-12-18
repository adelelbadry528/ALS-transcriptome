# 13_lfcThreshold_hidden_confounders.R
# Two robustness checks on the STAR main model (~ sex + condition), from the
# count matrix in this repository:
#   A. Formal fold-change threshold test: DESeq2 results(lfcThreshold = 0.585,
#      altHypothesis = "greaterAbs") instead of a cut-off applied after the test.
#   B. Hidden confounders: surrogate variables from svaseq (sva) and unwanted-
#      variation factors from RUVg (empirical control genes), each added to the
#      design; DEGs and Wald statistics compared with the main model.
# Output: results/07_robustness_lfcThreshold_SVA_RUV/ (never overwritten)

setwd(here::here())
suppressPackageStartupMessages({ library(DESeq2); library(sva) })
set.seed(42)

out_dir <- "results/07_robustness_lfcThreshold_SVA_RUV"
if (dir.exists(out_dir) && length(list.files(out_dir))) stop("Output folder not empty: ", out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
sink(file.path(out_dir, "summary.txt"), split = TRUE)

LFC <- 0.585; ALPHA <- 0.05
key <- c("CHAT", "STMN2", "NEFL", "CCL2", "CHI3L2", "S100A9", "SPP1",
         "RIPK1", "RIPK3", "MLKL", "HOXC8", "HOXC10")

# ---- Inputs (same filtering and design as script 03) ------------------------
meta <- read.csv("metadata_extended.csv", stringsAsFactors = FALSE)
star <- read.delim("counts/STAR_gene_counts_matrix.tsv", check.names = FALSE)
counts <- as.matrix(star[, -1]); rownames(counts) <- star$gene_id
stopifnot(identical(colnames(counts), meta$sample))
storage.mode(counts) <- "integer"
coldata <- data.frame(condition = factor(meta$condition, levels = c("Control", "ALS")),
                      sex = factor(meta$sex, levels = c("Female", "Male")),
                      row.names = meta$sample)
counts <- counts[rowSums(counts >= 10) >= 4, ]
main <- read.delim("results/02_DESeq2/STAR/STAR_DESeq2_results_all.tsv", stringsAsFactors = FALSE)
g2n  <- setNames(main$gene_name, main$gene_id)
cat("Genes after filter:", nrow(counts), "\n")

run_deseq <- function(design, cd) {
  dds <- DESeqDataSetFromMatrix(counts, cd, design)
  DESeq(dds, quiet = TRUE)
}
deg_count <- function(r) {
  s <- !is.na(r$padj) & r$padj < ALPHA & abs(r$log2FoldChange) >= LFC
  c(total = sum(s), up = sum(s & r$log2FoldChange > 0), down = sum(s & r$log2FoldChange < 0))
}

dds0 <- run_deseq(~ sex + condition, coldata)
res0 <- results(dds0, name = "condition_ALS_vs_Control", alpha = ALPHA)
cat("\nMain model DEGs (padj < 0.05 & |log2FC| >= 0.585, post-hoc cut-off):\n"); print(deg_count(res0))

# ---- A. Formal threshold test ------------------------------------------------
resT <- results(dds0, name = "condition_ALS_vs_Control", alpha = ALPHA,
                lfcThreshold = LFC, altHypothesis = "greaterAbs")
sigT <- !is.na(resT$padj) & resT$padj < ALPHA
sig0 <- !is.na(res0$padj) & res0$padj < ALPHA & abs(res0$log2FoldChange) >= LFC
cat("\n=== A. lfcThreshold test (H0: |log2FC| <= 0.585) ===\n")
cat("Significant genes:", sum(sigT), "(up", sum(sigT & resT$log2FoldChange > 0),
    "/ down", sum(sigT & resT$log2FoldChange < 0), ")\n")
cat("Also DEGs by the post-hoc rule:", sum(sigT & sig0), "of", sum(sigT),
    "| post-hoc DEGs not passing the formal test:", sum(sig0 & !sigT), "\n")
tabT <- data.frame(gene_id = rownames(resT), gene_name = g2n[rownames(resT)],
                   log2FoldChange = resT$log2FoldChange, pvalue_lfcThreshold = resT$pvalue,
                   padj_lfcThreshold = resT$padj, DEG_posthoc_rule = sig0)
tabT <- tabT[order(tabT$padj_lfcThreshold, na.last = TRUE), ]
write.table(tabT, file.path(out_dir, "STAR_lfcThreshold0.585_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- B1. svaseq --------------------------------------------------------------
norm <- counts(estimateSizeFactors(DESeqDataSetFromMatrix(counts, coldata, ~ sex + condition)), normalized = TRUE)
mod  <- model.matrix(~ sex + condition, coldata)
mod0 <- model.matrix(~ sex, coldata)
n_sv_est <- num.sv(log2(norm + 1), mod, method = "be")
n_sv <- min(max(n_sv_est, 1), 2)   # n = 12: at most 2 surrogate variables
cat("\n=== B1. svaseq ===\nnum.sv estimate:", n_sv_est, "| used:", n_sv, "\n")
sv <- svaseq(norm, mod, mod0, n.sv = n_sv)$sv
colnames(sv) <- paste0("SV", seq_len(ncol(sv)))
cd_sv <- cbind(coldata, sv)
cat("Correlation of SVs with condition, sex, RIN, PMI:\n")
cov <- data.frame(ALS = as.numeric(coldata$condition == "ALS"), male = as.numeric(coldata$sex == "Male"),
                  RIN = meta$rin, PMI = meta$pmi_h)
print(round(cor(sv, cov), 2))

# ---- B2. RUVg (empirical control genes) ---------------------------------------
# Controls = 2,000 genes least associated with condition in the main model
# (largest p-values). W = first k left singular vectors of the centred
# log counts of these genes (the RUVg algorithm of Risso et al. 2014).
ctrl <- rownames(res0)[order(res0$pvalue, decreasing = TRUE)][1:2000]
Y  <- log(t(counts[ctrl, ]) + 1)
Yc <- scale(Y, center = TRUE, scale = FALSE)
s  <- svd(Yc)
ruv_fits <- list()
for (k in 1:2) {
  W <- s$u[, 1:k, drop = FALSE] %*% diag(s$d[1:k], k, k)
  W <- scale(W); colnames(W) <- paste0("W", 1:k)   # centred and scaled for the GLM
  ruv_fits[[paste0("RUVg_k", k)]] <- cbind(coldata, W)
}
cat("\n=== B2. RUVg ===\nCorrelation of W1/W2 with condition, sex, RIN, PMI:\n")
print(round(cor(as.matrix(ruv_fits$RUVg_k2[, c("W1", "W2")]), cov), 2))

# ---- Compare models ------------------------------------------------------------
designs <- list(
  SVA     = list(f = as.formula(paste("~", paste(colnames(sv), collapse = " + "), "+ sex + condition")), cd = cd_sv),
  RUVg_k1 = list(f = ~ W1 + sex + condition,      cd = ruv_fits$RUVg_k1),
  RUVg_k2 = list(f = ~ W1 + W2 + sex + condition, cd = ruv_fits$RUVg_k2))
cmp <- data.frame(model = "main (~ sex + condition)", t(deg_count(res0)), wald_r_vs_main = 1,
                  shared_DEGs = sum(sig0), opposite_direction = 0)
keytab <- data.frame(gene = key, main_log2FC = round(res0$log2FoldChange[match(key, g2n[rownames(res0)])], 2),
                     main_padj = signif(res0$padj[match(key, g2n[rownames(res0)])], 2))
for (nm in names(designs)) {
  r <- results(run_deseq(designs[[nm]]$f, designs[[nm]]$cd), name = "condition_ALS_vs_Control", alpha = ALPHA)
  stopifnot(identical(rownames(r), rownames(res0)))
  s1 <- !is.na(r$padj) & r$padj < ALPHA & abs(r$log2FoldChange) >= LFC
  ok <- !is.na(r$stat) & !is.na(res0$stat)
  cmp <- rbind(cmp, data.frame(model = paste(nm, deparse(designs[[nm]]$f)), t(deg_count(r)),
                               wald_r_vs_main = round(cor(r$stat[ok], res0$stat[ok]), 3),
                               shared_DEGs = sum(s1 & sig0),
                               opposite_direction = sum(s1 & sig0 & sign(r$log2FoldChange) != sign(res0$log2FoldChange))))
  i <- match(key, g2n[rownames(r)])
  keytab[[paste0(nm, "_log2FC")]] <- round(r$log2FoldChange[i], 2)
  keytab[[paste0(nm, "_padj")]]   <- signif(r$padj[i], 2)
  write.table(data.frame(gene_id = rownames(r), gene_name = g2n[rownames(r)], as.data.frame(r)),
              file.path(out_dir, paste0("STAR_", nm, "_results_all.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
}
cat("\n=== Model comparison (DEG = padj < 0.05 & |log2FC| >= 0.585) ===\n"); print(cmp, row.names = FALSE)
cat("\n=== Key genes ===\n"); print(keytab, row.names = FALSE)
write.csv(cmp, file.path(out_dir, "model_comparison.csv"), row.names = FALSE)
write.csv(keytab, file.path(out_dir, "key_genes.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
sink()
