# 08_sensitivity_covariates.R
# Sensitivity analysis: does ALS-vs-Control change when RIN and/or PMI are added to the design?
# Reads saved dds + main results only; writes to a NEW folder; main results are untouched.
suppressPackageStartupMessages(library(DESeq2))

proj    <- "D:/ALS_transcriptome_project"
out_dir <- file.path(proj, "results/02_DESeq2_sensitivity_covariates")
thr <- 0.585; alpha <- 0.05
expected_main <- c(STAR = 5706, kallisto = 5253)
key_genes <- c("CHAT", "STMN2", "NEFL", "CCL2", "S100A9", "CHI3L2", "HOXC8", "HOXC10")

if (dir.exists(out_dir) && length(list.files(out_dir)) > 0)
  stop("Output folder not empty, stopping to avoid overwriting: ", out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
sink(file.path(out_dir, "sensitivity_covariates_summary.txt"), split = TRUE)
on.exit(sink(), add = TRUE)

md <- read.csv(file.path(proj, "metadata_extended.csv"), stringsAsFactors = FALSE)
cat("Sensitivity: covariates added to the design | contrast ALS vs Control | DEG: padj <", alpha,
    "& |log2FC| >=", thr, "\n")
cat("DESeq2", as.character(packageVersion("DESeq2")), "\n")
cat("NOTE: sex/RIN/PMI come from metadata_extended.csv (transcribed from the preprint, NOT yet verified against the PDF)\n")

models <- list(
  M0_sex_condition         = ~ sex + condition,
  M1_sex_RIN_condition     = ~ sex + rin_z + condition,
  M2_sex_PMI_condition     = ~ sex + pmi_z + condition,
  M3_sex_RIN_PMI_condition = ~ sex + rin_z + pmi_z + condition
)

run_pipe <- function(pipe) {
  d    <- file.path(proj, "results/02_DESeq2", pipe)
  dds  <- readRDS(file.path(d, paste0(pipe, "_dds.rds")))
  main <- read.delim(file.path(d, paste0(pipe, "_DESeq2_results_all.tsv")),
                     stringsAsFactors = FALSE, check.names = FALSE)
  m <- md[match(colnames(dds), md$sample), ]
  stopifnot(!anyNA(m$sample), identical(m$sample, colnames(dds)))
  stopifnot(levels(dds$condition)[1] == "Control")
  stopifnot(all(as.character(dds$condition) == m$condition))

  cat("\n==================", pipe, "==================\n")
  cat("genes in dds:", nrow(dds), "| samples:", ncol(dds), "\n")
  if ("sex" %in% colnames(colData(dds))) {
    cat("sex stored in dds vs metadata_extended:\n")
    print(table(dds = as.character(colData(dds)$sex), metadata = m$sex))
  }
  colData(dds)$sex   <- factor(m$sex, levels = c("Female", "Male"))
  colData(dds)$rin_z <- as.numeric(scale(m$rin))
  colData(dds)$pmi_z <- as.numeric(scale(m$pmi_h))

  base_def <- !is.na(main$padj) & main$padj < alpha & abs(main$log2FoldChange) >= thr
  names(base_def) <- main$gene_id

  for (nm in names(models)) {
    f  <- models[[nm]]
    d2 <- dds
    design(d2) <- f
    mm <- model.matrix(f, colData(d2))
    if (qr(mm)$rank < ncol(mm)) { cat("\n[", nm, "] design not full rank - skipped\n"); next }
    d2 <- DESeq(d2, quiet = TRUE)
    r  <- results(d2, contrast = c("condition", "ALS", "Control"), alpha = alpha)

    df <- data.frame(gene_id = rownames(r),
                     gene_name = main$gene_name[match(rownames(r), main$gene_id)],
                     baseMean = r$baseMean, log2FoldChange = r$log2FoldChange,
                     lfcSE = r$lfcSE, stat = r$stat, pvalue = r$pvalue, padj = r$padj,
                     stringsAsFactors = FALSE)
    write.table(df, file.path(out_dir, sprintf("%s_%s_results_all.tsv", pipe, nm)),
                sep = "\t", quote = FALSE, row.names = FALSE)

    deg <- !is.na(df$padj) & df$padj < alpha & abs(df$log2FoldChange) >= thr
    inmain <- base_def[df$gene_id]
    mi  <- match(df$gene_id, main$gene_id)
    ok  <- !is.na(df$padj) & !is.na(main$padj[mi])

    cat("\n[", pipe, "|", nm, "] design:", deparse(f), "\n")
    cat("DEGs:", sum(deg), "(up", sum(deg & df$log2FoldChange > 0),
        "/ down", sum(deg & df$log2FoldChange < 0), ")",
        "| main model DEGs:", sum(base_def), "\n")
    if (nm == "M0_sex_condition")
      cat("reproduction check vs saved main results:",
          if (sum(deg) == expected_main[[pipe]]) "MATCH" else "DIFFERENT - report this",
          "| max |LFC diff| =", signif(max(abs(df$log2FoldChange[ok] - main$log2FoldChange[mi][ok])), 3), "\n")
    cat("main DEGs retained:", sum(deg & inmain), "of", sum(base_def),
        sprintf("(%.1f%%)", 100 * sum(deg & inmain) / sum(base_def)),
        "| new DEGs not in main:", sum(deg & !inmain), "\n")
    cat("log2FC vs main model: Pearson", round(cor(df$log2FoldChange[ok], main$log2FoldChange[mi][ok]), 4),
        "| Spearman", round(cor(df$log2FoldChange[ok], main$log2FoldChange[mi][ok], method = "spearman"), 4),
        "| Wald stat Pearson", round(cor(df$stat[ok], main$stat[mi][ok]), 4), "\n")
    kg <- df[df$gene_name %in% key_genes, c("gene_name", "log2FoldChange", "padj")]
    kg$LFC_main  <- main$log2FoldChange[match(kg$gene_name, main$gene_name)]
    kg$padj_main <- main$padj[match(kg$gene_name, main$gene_name)]
    print(kg[order(kg$gene_name), ], row.names = FALSE, digits = 3)
  }
}

run_pipe("STAR")
run_pipe("kallisto")
cat("\nSaved to:", out_dir, "\n")
