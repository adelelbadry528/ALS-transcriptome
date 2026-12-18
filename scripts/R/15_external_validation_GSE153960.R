# 15_external_validation_GSE153960.R
# External validation in an independent cohort: NYGC ALS Consortium bulk RNA-seq
# (GEO GSE153960, gene counts from RSEM/tximport, GENCODE v30), cervical spinal
# cord only, ALS vs non-neurological controls.
#   1. Download counts + sample metadata (cached in data/external/, not tracked).
#   2. One sample per donor; sex inferred from XIST / chrY genes (not in GEO metadata).
#   3. DESeq2 ~ platform + sex + condition (same filter and DEG rule as script 03).
#   4. Compare with this study: log2FC correlation, direction agreement of our DEGs,
#      replication of our DEGs (padj < 0.05, same direction), key genes.
# Output: results/09_external_validation_GSE153960/ (never overwritten)

setwd(here::here())
suppressPackageStartupMessages({ library(DESeq2); library(GEOquery); library(ggplot2) })
options(timeout = 3600)
set.seed(42)

out_dir <- "results/09_external_validation_GSE153960"
if (dir.exists(out_dir) && length(list.files(out_dir))) stop("Output folder not empty: ", out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ext_dir <- "data/external/GSE153960"; dir.create(ext_dir, recursive = TRUE, showWarnings = FALSE)
sink(file.path(out_dir, "summary.txt"), split = TRUE)

LFC <- 0.585; ALPHA <- 0.05
key <- c("CHAT", "STMN2", "NEFL", "CCL2", "CHI3L2", "S100A9", "SPP1", "RIPK1", "RIPK3", "MLKL", "HOXC8", "HOXC10")
strip_ver <- function(x) sub("\\.[0-9]+(_PAR_Y)?$", "", x)

# ---- 1. Download ----------------------------------------------------------------
cnt_file <- file.path(ext_dir, "GSE153960_Gene_counts_matrix_RSEM_Prudencio_et_al_2020.txt.gz")
if (!file.exists(cnt_file))
  download.file(paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153960/suppl/",
                       basename(cnt_file)), cnt_file, mode = "wb")
gse <- getGEO("GSE153960", GSEMatrix = TRUE, getGPL = FALSE, destdir = ext_dir)
pd  <- do.call(rbind, lapply(gse, function(e) {
  p <- pData(e)
  data.frame(gsm = p$geo_accession, title = p$title, platform = p$platform_id,
             tissue = p[["tissue:ch1"]], group = p[["group:ch1"]], subject = p[["subject id:ch1"]],
             sample_alt = p[["sample id alt:ch1"]], stringsAsFactors = FALSE)
}))
cat("GEO samples:", nrow(pd), "\nTissues:\n"); print(sort(table(pd$tissue), decreasing = TRUE))
cat("Groups:\n"); print(table(pd$group))

cnt <- read.delim(cnt_file, check.names = FALSE, stringsAsFactors = FALSE)
if (!is.numeric(cnt[[1]])) { rownames(cnt) <- cnt[[1]]; cnt <- cnt[, -1] }
cnt <- as.matrix(cnt)
cat("\nCount matrix:", nrow(cnt), "genes x", ncol(cnt), "samples; first IDs:",
    head(rownames(cnt), 2), "|", head(colnames(cnt), 3), "\n")

# ---- 2. Cervical spinal cord, ALS vs control, one sample per donor ------------------
# Count-matrix columns are matched to GEO samples by any of their IDs.
idx <- sapply(colnames(cnt), function(cn) {
  m <- which(pd$sample_alt == cn | pd$gsm == cn | grepl(paste0("[", cn, "]"), pd$title, fixed = TRUE))
  if (length(m)) m[1] else NA_integer_
})
cat("Count columns matched to GEO metadata:", sum(!is.na(idx)), "of", ncol(cnt), "\n")
sel <- data.frame(col = colnames(cnt)[!is.na(idx)], pd[idx[!is.na(idx)], ], stringsAsFactors = FALSE)
# Only "ALS Spectrum MND" (no co-diagnosis of another neurological disorder) and
# "Non-Neurological Control"
sel <- sel[grepl("cervical", sel$tissue, ignore.case = TRUE) &
           sel$group %in% c("ALS Spectrum MND", "Non-Neurological Control"), ]
sel$condition <- factor(ifelse(sel$group == "ALS Spectrum MND", "ALS", "Control"), levels = c("Control", "ALS"))
sel <- sel[!duplicated(sel$subject), ]
sel$platform <- factor(sel$platform)
cat("\nSelected cervical spinal cord samples (one per donor):\n"); print(table(sel$condition, sel$platform))
stopifnot(sum(sel$condition == "ALS") >= 5, sum(sel$condition == "Control") >= 5)

X <- round(cnt[, sel$col]); storage.mode(X) <- "integer"
rownames(X) <- make.unique(strip_ver(rownames(X)))

# Sex from XIST and chrY genes (normalised counts)
sf  <- estimateSizeFactors(DESeqDataSetFromMatrix(X, data.frame(row.names = sel$col, c = sel$condition), ~ 1))
nrm <- counts(sf, normalized = TRUE)
id_of <- function(sym, ens) intersect(c(sym, ens), rownames(nrm))
xist <- id_of("XIST", "ENSG00000229807")
ychr <- unlist(lapply(list(c("RPS4Y1", "ENSG00000129824"), c("DDX3Y", "ENSG00000067048"),
                           c("KDM5D", "ENSG00000012817"), c("UTY", "ENSG00000183878")), function(v) id_of(v[1], v[2])))
stopifnot(length(xist) == 1, length(ychr) >= 2)
yscore <- colMeans(log2(nrm[ychr, , drop = FALSE] + 1)); xscore <- log2(nrm[xist, ] + 1)
sel$sex <- factor(ifelse(yscore > xscore, "Male", "Female"), levels = c("Female", "Male"))
cat("\nInferred sex:\n"); print(table(sel$sex, sel$condition))

# ---- 3. DESeq2 ------------------------------------------------------------------------
cd <- data.frame(condition = sel$condition, sex = sel$sex, platform = sel$platform, row.names = sel$col)
des <- if (nlevels(droplevels(cd$platform)) > 1) ~ platform + sex + condition else ~ sex + condition
X <- X[rowSums(X >= 10) >= max(4, round(0.2 * ncol(X))), ]
cat("\nDesign:", deparse(des), "| genes after filter:", nrow(X), "\n")
ext <- results(DESeq(DESeqDataSetFromMatrix(X, cd, des), quiet = TRUE),
               name = "condition_ALS_vs_Control", alpha = ALPHA)
ext <- as.data.frame(ext)
dext <- !is.na(ext$padj) & ext$padj < ALPHA & abs(ext$log2FoldChange) >= LFC
cat("External DEGs (padj < 0.05 & |log2FC| >= 0.585):", sum(dext), "(up", sum(dext & ext$log2FoldChange > 0),
    "/ down", sum(dext & ext$log2FoldChange < 0), ")\n")

# ---- 4. Compare with this study --------------------------------------------------------
ours <- read.delim("results/02_DESeq2/STAR/STAR_DESeq2_results_all.tsv", stringsAsFactors = FALSE)
ours$id <- strip_ver(ours$gene_id)
if (!any(rownames(ext) %in% ours$id)) ours$id <- ours$gene_name   # external IDs may be symbols
m <- merge(ours, data.frame(id = rownames(ext), ext_log2FC = ext$log2FoldChange, ext_padj = ext$padj),
           by = "id")
m <- m[!is.na(m$log2FoldChange) & !is.na(m$ext_log2FC), ]
our_deg <- !is.na(m$padj) & m$padj < ALPHA & abs(m$log2FoldChange) >= LFC
same <- sign(m$log2FoldChange) == sign(m$ext_log2FC)
repl <- our_deg & same & !is.na(m$ext_padj) & m$ext_padj < ALPHA
cat("\n=== Concordance with this study ===\n")
cat("Genes tested in both:", nrow(m), "\n")
cat("log2FC correlation, all shared genes: Pearson", round(cor(m$log2FoldChange, m$ext_log2FC), 3),
    "| Spearman", round(cor(m$log2FoldChange, m$ext_log2FC, method = "spearman"), 3), "\n")
cat("log2FC correlation, our DEGs: Pearson", round(cor(m$log2FoldChange[our_deg], m$ext_log2FC[our_deg]), 3), "\n")
cat("Our DEGs with the same direction externally:", sum(our_deg & same), "of", sum(our_deg),
    sprintf("(%.1f%%)", 100 * mean(same[our_deg])), "\n")
cat("Our DEGs replicated (external padj < 0.05, same direction):", sum(repl), "of", sum(our_deg),
    sprintf("(%.1f%%)", 100 * sum(repl) / sum(our_deg)), "\n")
for (d in c("up", "down")) {
  s <- our_deg & (if (d == "up") m$log2FoldChange > 0 else m$log2FoldChange < 0)
  cat("  ", d, ": same direction", sprintf("%.1f%%", 100 * mean(same[s])), "| replicated",
      sprintf("%.1f%%", 100 * mean(repl[s])), "\n")
}
kt <- m[match(key, m$gene_name), c("gene_name", "log2FoldChange", "padj", "ext_log2FC", "ext_padj")]
kt$gene_name <- key
kt[, c(2, 4)] <- round(kt[, c(2, 4)], 2); kt[, c(3, 5)] <- signif(kt[, c(3, 5)], 2)
names(kt) <- c("gene", "this_study_log2FC", "this_study_padj", "GSE153960_log2FC", "GSE153960_padj")
cat("\n=== Key genes ===\n"); print(kt, row.names = FALSE)

write.csv(kt, file.path(out_dir, "key_genes.csv"), row.names = FALSE)
write.csv(data.frame(sample = sel$col, gsm = sel$gsm, subject = sel$subject, platform = sel$platform,
                     condition = sel$condition, inferred_sex = sel$sex),
          file.path(out_dir, "samples_used.csv"), row.names = FALSE)
write.table(m[, c("gene_id", "gene_name", "log2FoldChange", "padj", "ext_log2FC", "ext_padj")],
            file.path(out_dir, "this_study_vs_GSE153960.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
p <- ggplot(m, aes(log2FoldChange, ext_log2FC)) +
  geom_point(aes(colour = our_deg), size = 0.6, alpha = 0.5) +
  geom_hline(yintercept = 0, linewidth = 0.3) + geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_point(data = m[m$gene_name %in% key, ], colour = "black", size = 1.8) +
  geom_text(data = m[m$gene_name %in% key, ], aes(label = gene_name), vjust = -0.8, size = 3) +
  scale_colour_manual(values = c(`FALSE` = "grey70", `TRUE` = "#D55E00"), labels = c("other", "DEG in this study"), name = NULL) +
  labs(x = "log2FC ALS vs Control, this study (n = 12)",
       y = sprintf("log2FC ALS vs Control, GSE153960 cervical cord (n = %d)", nrow(sel)),
       title = "External validation in the NYGC ALS Consortium cohort") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")
ggsave(file.path(out_dir, "log2FC_this_study_vs_GSE153960.png"), p, width = 7, height = 7, dpi = 200)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
sink()
