# 12_documented_checks.R
# Documented, read-only re-run of three checks first done in the R console on 2026-12-08:
#   A) sex check vs metadata + PCA vs covariates (RIN, PMI, age)
#   B) ribosomal protein (RPL/RPS) genes
#   C) key genes vs directions reported in the source preprint
# Writes only to a NEW folder; reads saved dds objects and DESeq2 result tables.
suppressPackageStartupMessages(library(DESeq2))
options(width = 200)

proj    <- "D:/ALS_transcriptome_project"
out_dir <- file.path(proj, "results/06_checks")
if (dir.exists(out_dir) && length(list.files(out_dir)) > 0)
  stop("Output folder not empty, stopping to avoid overwriting: ", out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
sink(file.path(out_dir, "checks_summary.txt"), split = TRUE)
on.exit(sink(), add = TRUE)

md <- read.csv(file.path(proj, "metadata_extended.csv"), stringsAsFactors = FALSE)
read_res <- function(pipe)
  read.delim(file.path(proj, sprintf("results/02_DESeq2/%s/%s_DESeq2_results_all.tsv", pipe, pipe)),
             stringsAsFactors = FALSE, check.names = FALSE)

cat("Documented read-only checks | metadata_extended.csv verified against Table S1 of the preprint (v1) on 2026-12-08\n")
cat("DESeq2", as.character(packageVersion("DESeq2")), "\n")

## ---------------- A) sex check + PCA vs covariates ----------------
check_A <- function(pipe) {
  cat("\n==================", pipe, "(A: sex + PCA vs covariates) ==================\n")
  dds <- readRDS(file.path(proj, sprintf("results/02_DESeq2/%s/%s_dds.rds", pipe, pipe)))
  res <- read_res(pipe)
  stopifnot(all(colnames(dds) %in% md$sample))
  m <- md[match(colnames(dds), md$sample), ]
  if (is.null(sizeFactors(dds))) dds <- estimateSizeFactors(dds)
  nc <- counts(dds, normalized = TRUE)

  genes <- c("XIST", "RPS4Y1", "KDM5D", "DDX3Y", "UTY")
  ids   <- intersect(res$gene_id[res$gene_name %in% genes], rownames(nc))
  lab   <- res$gene_name[match(ids, res$gene_id)]
  cat("sex genes found in dds:", paste(sort(unique(lab)), collapse = ", "), "\n")
  e  <- log2(nc[ids, , drop = FALSE] + 1); rownames(e) <- lab
  yg <- intersect(c("RPS4Y1", "KDM5D", "DDX3Y", "UTY"), lab)
  tab <- data.frame(sample = m$sample, sex_meta = m$sex, condition = m$condition,
                    XIST_log2 = round(e["XIST", ], 2),
                    Y_mean_log2 = round(colMeans(e[yg, , drop = FALSE]), 2))
  print(tab, row.names = FALSE)
  cat("Y genes: min Male =", min(tab$Y_mean_log2[tab$sex_meta == "Male"]),
      "| max Female =", max(tab$Y_mean_log2[tab$sex_meta == "Female"]), "\n")
  cat("XIST   : min Female =", min(tab$XIST_log2[tab$sex_meta == "Female"]),
      "| max Male =", max(tab$XIST_log2[tab$sex_meta == "Male"]), "\n")

  vsd <- tryCatch(vst(dds, blind = TRUE), error = function(e) varianceStabilizingTransformation(dds, blind = TRUE))
  mat <- assay(vsd)
  top <- order(apply(mat, 1, var), decreasing = TRUE)[1:500]
  pc  <- prcomp(t(mat[top, ]))
  ve  <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  cat("\nvariance explained PC1-4 (%):", ve[1:4], "\n")
  cov <- data.frame(condition_ALS = as.integer(m$condition == "ALS"),
                    sex_Male = as.integer(m$sex == "Male"),
                    age = m$age, RIN = m$rin, PMI = m$pmi_h)
  cr <- sapply(as.data.frame(pc$x[, 1:4]), function(p) sapply(cov, function(v) cor(p, v)))
  cat("correlation of PCs with covariates (descriptive only, n = 12):\n")
  print(round(cr, 2))
  for (v in c("rin", "pmi_h", "age"))
    cat(sprintf("%-6s ALS median %.1f | Control median %.1f | Wilcoxon p = %.3f\n", v,
                median(m[[v]][m$condition == "ALS"]), median(m[[v]][m$condition == "Control"]),
                wilcox.test(m[[v]] ~ m$condition)$p.value))
}

## ---------------- B) ribosomal protein genes ----------------
check_B <- function(pipe) {
  t  <- read_res(pipe); t <- t[!is.na(t$padj), ]
  rp <- grepl("^RP[LS][0-9]+A?$", t$gene_name)
  cat(sprintf("\n[%s] RPL/RPS genes (approx., pseudogenes excluded): %d of %d tested\n", pipe, sum(rp), nrow(t)))
  cat(sprintf("  median log2FC: RP genes %.2f | all other genes %.2f\n",
              median(t$log2FoldChange[rp]), median(t$log2FoldChange[!rp])))
  cat(sprintf("  RP genes with log2FC>0: %.0f%% | with padj<0.05: %.0f%% | median baseMean %.0f\n",
              100 * mean(t$log2FoldChange[rp] > 0), 100 * mean(t$padj[rp] < 0.05), median(t$baseMean[rp])))
}

## ---------------- C) key genes vs the preprint ----------------
expected <- c(CHI3L2 = "up", CCL2 = "up", SPP1 = "up", RIPK1 = "up", RIPK3 = "up", MLKL = "up",
              NEFL = "down", CHAT = "down", STMN2 = "down")
check_C <- function(pipe) {
  t <- read_res(pipe)
  x <- t[match(names(expected), t$gene_name), c("gene_name", "baseMean", "log2FoldChange", "padj")]
  x$expected     <- unname(expected)
  x$direction_ok <- ifelse(is.na(x$log2FoldChange), NA, (x$log2FoldChange > 0) == (x$expected == "up"))
  x$padj_lt_0.05 <- !is.na(x$padj) & x$padj < 0.05
  cat("\n==", pipe, "(C: key genes) ==\n"); print(x, row.names = FALSE, digits = 3)
  cat("direction concordant:", sum(x$direction_ok, na.rm = TRUE), "of", nrow(x),
      "| padj<0.05:", sum(x$padj_lt_0.05), "of", nrow(x), "\n")
}

for (pipe in c("STAR", "kallisto")) check_A(pipe)
cat("\n==================== B) ribosomal protein genes ====================")
for (pipe in c("STAR", "kallisto")) check_B(pipe)
cat("\n==================== C) key genes vs preprint ====================")
cat("\n(STMN2 direction is our expectation for a neuronal gene, not a statement taken from the preprint text)\n")
for (pipe in c("STAR", "kallisto")) check_C(pipe)
cat("\nSaved to:", out_dir, "\n")
