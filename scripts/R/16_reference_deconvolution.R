# 16_reference_deconvolution.R
# Reference-based cell-type deconvolution of the bulk spinal cord RNA-seq with a
# human spinal cord single-nucleus atlas (Yadav et al., Neuron 2023; GEO GSE190442:
# 55,289 nuclei, 7 donors, lumbar cord), using Bisque (Jew et al., Nat Commun 2020),
# which models the systematic difference between single-nucleus and bulk data.
#   1. Reference: post-QC counts + annotation from GEO (cached in data/external/).
#      Cell types: Oligodendrocytes, Microglia (incl. macrophages), Astrocytes, OPC,
#      Motor neurons, Other neurons, Vascular (endothelial + pericytes), Meninges.
#      Types with < 250 nuclei (Schwann, lymphocytes, ependymal) are left out.
#   2. Marker genes: top 50 per type from donor-level pseudobulk (CPM fold change
#      against the next-highest type), restricted to genes in the bulk data.
#   3. Bisque reference-based decomposition with a random sample of 1,500 nuclei
#      per donor, which keeps the cell-type composition of the reference (Bisque
#      anchors its estimates to the reference composition).
#   4. Proportions ALS vs Control; agreement with the marker scores of script 14;
#      DESeq2 with total-neuron and microglia proportions as covariates.
# Output: results/10_reference_deconvolution/ (never overwritten)

setwd(here::here())
suppressPackageStartupMessages({ library(data.table); library(Biobase); library(BisqueRNA)
  library(DESeq2); library(ggplot2) })
set.seed(42)

out_dir <- "results/10_reference_deconvolution"
if (dir.exists(out_dir) && length(list.files(out_dir))) stop("Output folder not empty: ", out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ref_dir <- "data/external/GSE190442"; dir.create(ref_dir, recursive = TRUE, showWarnings = FALSE)
options(timeout = 7200)
for (f in c("GSE190442_aggregated_metadata_postqc.csv.gz", "GSE190442_aggregated_counts_postqc.csv.gz"))
  if (!file.exists(file.path(ref_dir, f)))
    download.file(paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE190nnn/GSE190442/suppl/", f),
                  file.path(ref_dir, f), mode = "wb")
sink(file.path(out_dir, "summary.txt"), split = TRUE)

N_MARKERS <- 50; PER_DONOR <- 1500; LFC <- 0.585; ALPHA <- 0.05
key <- c("CHAT", "STMN2", "NEFL", "CCL2", "CHI3L2", "S100A9", "SPP1", "RIPK1", "RIPK3", "HOXC8", "HOXC10")

# ---- 1. Bulk data (gene symbols) ---------------------------------------------------
meta <- read.csv("metadata_extended.csv", stringsAsFactors = FALSE)
star <- read.delim("counts/STAR_gene_counts_matrix.tsv", check.names = FALSE)
counts <- as.matrix(star[, -1]); rownames(counts) <- star$gene_id
stopifnot(identical(colnames(counts), meta$sample)); storage.mode(counts) <- "integer"
main <- read.delim("results/02_DESeq2/STAR/STAR_DESeq2_results_all.tsv", stringsAsFactors = FALSE)
g2n  <- setNames(main$gene_name, main$gene_id)
sym  <- g2n[rownames(counts)]; ok <- !is.na(sym) & !duplicated(sym)
bulk_sym <- counts[ok, ]; rownames(bulk_sym) <- sym[ok]

# ---- 2. Reference: annotation, cell types, subsample ---------------------------------
cache <- file.path(ref_dir, "reference_compact_v2.rds")
if (!file.exists(cache)) {
  sc_meta <- read.csv(file.path(ref_dir, "GSE190442_aggregated_metadata_postqc.csv.gz"), row.names = 1, stringsAsFactors = FALSE)
  top <- sc_meta$top_level_annotation
  ct <- ifelse(top == "Neurons" & sc_meta$subtype_annotation == "Motoneurons", "MotorNeurons",
        ifelse(top == "Neurons", "OtherNeurons",
        ifelse(top == "Astrcytes", "Astrocytes",
        ifelse(top %in% c("Endothelial", "Pericytes"), "Vascular", top))))
  keep_types <- c("Oligodendrocytes", "Microglia", "Astrocytes", "OPC", "MotorNeurons", "OtherNeurons", "Vascular", "Meninges")
  sc_meta$cellType <- ct; sc_meta$SubjectName <- paste0("donor", sc_meta$sample)
  sc_meta <- sc_meta[sc_meta$cellType %in% keep_types, ]
  sub <- unlist(lapply(split(rownames(sc_meta), sc_meta$SubjectName),
                       function(x) if (length(x) > PER_DONOR) sample(x, PER_DONOR) else x))

  # Stream the gene x nucleus count matrix in chunks: pseudobulk (all kept nuclei)
  # per type x donor, and full counts for the subsampled nuclei.
  con <- gzfile(file.path(ref_dir, "GSE190442_aggregated_counts_postqc.csv.gz"), "r")
  header <- scan(text = readLines(con, n = 1), what = "", sep = ",", quiet = TRUE)
  cells <- gsub(".", "-", header[-1], fixed = TRUE)
  col_meta <- match(cells, rownames(sc_meta))            # NA = nucleus not used
  pb_group <- factor(paste(sc_meta$cellType, sc_meta$SubjectName)[col_meta])
  sub_cols <- which(cells %in% sub)
  pb_list <- list(); sub_list <- list(); genes <- character(0)
  repeat {
    lines <- readLines(con, n = 1000)
    if (!length(lines)) break
    ch <- fread(text = paste(lines, collapse = "\n"), header = FALSE)
    g <- ch[[1]]; m <- as.matrix(ch[, -1]); storage.mode(m) <- "integer"
    used <- !is.na(col_meta)
    pb_list[[length(pb_list) + 1]] <- t(rowsum(t(m[, used, drop = FALSE]), pb_group[used]))
    sub_list[[length(sub_list) + 1]] <- m[, sub_cols, drop = FALSE]
    genes <- c(genes, g)
  }
  close(con)
  pb <- do.call(rbind, pb_list); rownames(pb) <- genes
  sc <- do.call(rbind, sub_list); rownames(sc) <- genes; colnames(sc) <- cells[sub_cols]
  saveRDS(list(pb = pb, sc = sc, sc_meta = sc_meta[colnames(sc), c("cellType", "SubjectName")],
               n_nuclei = table(sc_meta$cellType)), cache)
}
ref <- readRDS(cache)
cat("Reference nuclei used per cell type (all donors):\n"); print(ref$n_nuclei)
cat("Subsampled nuclei for Bisque:", ncol(ref$sc), "| genes:", nrow(ref$sc), "\n")

# ---- 3. Marker genes from donor-level pseudobulk ----------------------------------------
pb_type <- sapply(split(colnames(ref$pb), sub(" .*", "", colnames(ref$pb))), function(cc) rowSums(ref$pb[, cc, drop = FALSE]))
cpm <- t(t(pb_type) / colSums(pb_type)) * 1e6
cpm <- cpm[rownames(cpm) %in% rownames(bulk_sym), ]
mk_list <- lapply(setNames(colnames(cpm), colnames(cpm)), function(tp) {
  others <- apply(cpm[, setdiff(colnames(cpm), tp), drop = FALSE], 1, max)
  lfc <- log2((cpm[, tp] + 1) / (others + 1))
  cand <- lfc[cpm[, tp] >= 20 & lfc >= 1]
  head(names(sort(cand, decreasing = TRUE)), N_MARKERS)
})
mk_tab <- data.frame(gene = unlist(mk_list), cell_type = rep(names(mk_list), lengths(mk_list)))
markers <- unique(mk_tab$gene)
cat("\nMarker genes per cell type:\n"); print(table(mk_tab$cell_type))
write.csv(mk_tab, file.path(out_dir, "marker_genes.csv"), row.names = FALSE)

# ---- 4. Bisque ----------------------------------------------------------------------------
genes <- intersect(rownames(ref$sc), rownames(bulk_sym))
sc.eset <- ExpressionSet(assayData = ref$sc[genes, ], phenoData = AnnotatedDataFrame(ref$sc_meta))
bulk.eset <- ExpressionSet(assayData = bulk_sym[genes, ])
res <- ReferenceBasedDecomposition(bulk.eset, sc.eset, markers = markers, use.overlap = FALSE)
props <- t(res$bulk.props)[colnames(counts), , drop = FALSE]
props <- props[, c("MotorNeurons", "OtherNeurons", "Astrocytes", "Microglia", "Oligodendrocytes", "OPC", "Vascular", "Meninges")]
write.csv(data.frame(sample = rownames(props), condition = meta$condition, round(props, 4)),
          file.path(out_dir, "cell_type_proportions.csv"), row.names = FALSE)

# ---- 5. ALS vs Control --------------------------------------------------------------------
cond <- factor(meta$condition, levels = c("Control", "ALS"))
tst <- do.call(rbind, lapply(colnames(props), function(ct) {
  x <- props[, ct]
  data.frame(cell_type = ct, mean_Control = round(mean(x[cond == "Control"]), 3), mean_ALS = round(mean(x[cond == "ALS"]), 3),
             p = signif(wilcox.test(x ~ cond, exact = TRUE)$p.value, 3))
}))
tst$FDR <- signif(p.adjust(tst$p, "BH"), 3)
cat("\n=== Estimated proportions, ALS vs Control (Wilcoxon) ===\n"); print(tst, row.names = FALSE)
write.csv(tst, file.path(out_dir, "proportions_ALS_vs_Control.csv"), row.names = FALSE)

# Agreement with the marker-based scores of script 14 (if present)
f14 <- "results/08_celltype_deconvolution/celltype_scores.csv"
if (file.exists(f14)) {
  s14 <- read.csv(f14, row.names = 1, check.names = FALSE)[rownames(props), ]
  pairs <- list(Neurons = rowSums(props[, c("MotorNeurons", "OtherNeurons")]), Astrocytes = props[, "Astrocytes"],
                Microglia = props[, "Microglia"], Oligodendrocytes = props[, "Oligodendrocytes"], OPCs = props[, "OPC"])
  agr <- data.frame(cell_type = names(pairs), spearman_vs_BRETIGEA = sapply(names(pairs), function(n)
    round(cor(pairs[[n]], s14[[n]], method = "spearman"), 2)))
  cat("\nAgreement with marker scores (script 14), Spearman across the 12 samples:\n"); print(agr, row.names = FALSE)
  write.csv(agr, file.path(out_dir, "agreement_with_script14.csv"), row.names = FALSE)
}

long <- data.frame(sample = rep(rownames(props), ncol(props)), condition = rep(cond, ncol(props)),
                   cell_type = factor(rep(colnames(props), each = nrow(props)), levels = colnames(props)),
                   proportion = as.vector(props))
p1 <- ggplot(long, aes(sample, proportion, fill = cell_type)) + geom_col(width = 0.85) +
  facet_grid(~ condition, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c("#D55E00", "#E69F00", "#009E73", "#CC79A7", "#0072B2", "#56B4E9", "#F0E442", "#999999")) +
  labs(x = NULL, y = "Estimated proportion (Bisque)", fill = NULL,
       title = "Cell-type composition from a human spinal cord snRNA-seq reference") +
  theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 60, hjust = 1))
ggsave(file.path(out_dir, "proportions_stacked.png"), p1, width = 9, height = 5, dpi = 200)
p2 <- ggplot(long, aes(condition, proportion, colour = condition)) +
  geom_boxplot(outlier.shape = NA, width = 0.5) + geom_jitter(width = 0.12, size = 2) +
  facet_wrap(~ cell_type, scales = "free_y", nrow = 2) +
  scale_colour_manual(values = c(Control = "#0072B2", ALS = "#D55E00")) +
  labs(x = NULL, y = "Estimated proportion") + theme_bw(base_size = 11) + theme(legend.position = "none")
ggsave(file.path(out_dir, "proportions_boxplot.png"), p2, width = 9, height = 5.5, dpi = 200)

# ---- 6. DESeq2 adjusted for neuron and microglia proportions ---------------------------
cd0 <- data.frame(condition = cond, sex = factor(meta$sex, levels = c("Female", "Male")), row.names = meta$sample)
cd1 <- cbind(cd0, neu = as.numeric(scale(rowSums(props[, c("MotorNeurons", "OtherNeurons")]))),
             mic = as.numeric(scale(props[, "Microglia"])))
cat("\nCorrelation with condition (ALS = 1): total neurons", round(cor(cd1$neu, as.numeric(cond == "ALS")), 2),
    "| microglia", round(cor(cd1$mic, as.numeric(cond == "ALS")), 2), "\n")
cf <- counts[rowSums(counts >= 10) >= 4, ]
r0 <- results(DESeq(DESeqDataSetFromMatrix(cf, cd0, ~ sex + condition), quiet = TRUE), name = "condition_ALS_vs_Control", alpha = ALPHA)
r1 <- results(DESeq(DESeqDataSetFromMatrix(cf, cd1, ~ neu + mic + sex + condition), quiet = TRUE), name = "condition_ALS_vs_Control", alpha = ALPHA)
deg <- function(r) !is.na(r$padj) & r$padj < ALPHA & abs(r$log2FoldChange) >= LFC
cat("DEGs main model:", sum(deg(r0)), "| adjusted for neuron + microglia proportions:", sum(deg(r1)),
    "(up", sum(deg(r1) & r1$log2FoldChange > 0), "/ down", sum(deg(r1) & r1$log2FoldChange < 0), ") | shared:", sum(deg(r0) & deg(r1)), "\n")
i <- match(key, g2n[rownames(r0)])
kt <- data.frame(gene = key, main_log2FC = round(r0$log2FoldChange[i], 2), main_padj = signif(r0$padj[i], 2),
                 adj_log2FC = round(r1$log2FoldChange[i], 2), adj_padj = signif(r1$padj[i], 2))
cat("\n=== Key genes, main vs proportion-adjusted model ===\n"); print(kt, row.names = FALSE)
write.csv(kt, file.path(out_dir, "key_genes_proportion_adjusted.csv"), row.names = FALSE)
write.table(data.frame(gene_id = rownames(r1), gene_name = g2n[rownames(r1)], as.data.frame(r1)),
            file.path(out_dir, "STAR_proportion_adjusted_results_all.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
sink()
