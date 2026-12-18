# 09_enrichment_GSEA_GO.R
# GSEA (GO Biological Process) ranked by DESeq2 Wald statistic (ALS vs Control; positive = up in ALS).
# Two rankings per pipeline: "main" (~ sex + condition) and "M3" (~ sex + RIN + PMI + condition, sensitivity).
# Genes: tested (padj and stat not NA), strict 1-to-1 ENSEMBL<->ENTREZ mapping. NEW output folder.
suppressPackageStartupMessages({ library(clusterProfiler); library(org.Hs.eg.db) })

proj    <- "D:/ALS_transcriptome_project"
out_dir <- file.path(proj, "results/04_enrichment/GSEA_GO")
alpha   <- 0.05

if (dir.exists(out_dir) && length(list.files(out_dir)) > 0)
  stop("Output folder not empty, stopping to avoid overwriting: ", out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
sink(file.path(out_dir, "GSEA_summary.txt"), split = TRUE)
on.exit(sink(), add = TRUE)
set.seed(1234)

cat("GSEA GO BP | ranking: Wald stat | BH | GO size 10-500 | clusterProfiler",
    as.character(packageVersion("clusterProfiler")), "\n")
cat("NOTE: M3 uses RIN/PMI from metadata_extended.csv (not yet verified against the PDF)\n")

get_rank <- function(pipe, tag) {
  f <- if (tag == "main")
         file.path(proj, sprintf("results/02_DESeq2/%s/%s_DESeq2_results_all.tsv", pipe, pipe))
       else
         file.path(proj, sprintf("results/02_DESeq2_sensitivity_covariates/%s_M3_sex_RIN_PMI_condition_results_all.tsv", pipe))
  t <- read.delim(f, stringsAsFactors = FALSE, check.names = FALSE)
  t <- t[!is.na(t$padj) & !is.na(t$stat), ]
  t$ens <- sub("\\..*$", "", t$gene_id)
  m <- suppressMessages(suppressWarnings(
         bitr(unique(t$ens), fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)))
  n1 <- table(m$ENSEMBL); n2 <- table(m$ENTREZID)
  m1 <- m[n1[m$ENSEMBL] == 1 & n2[m$ENTREZID] == 1, ]
  tt <- merge(t, m1, by.x = "ens", by.y = "ENSEMBL")
  stopifnot(!any(duplicated(tt$ENTREZID)))
  gl <- setNames(tt$stat, tt$ENTREZID)
  list(gl = sort(gl, decreasing = TRUE), sym = setNames(tt$gene_name, tt$ENTREZID),
       n_tested = nrow(t), n_any = length(unique(m$ENSEMBL)))
}

show_top <- function(res, sign_label, keep) {
  x <- res[keep, ]
  x <- x[order(x$p.adjust), ]
  cat(" top", sign_label, "terms:\n")
  if (nrow(x) > 0) print(head(x[, c("Description", "setSize", "NES", "p.adjust")], 5), row.names = FALSE, digits = 3)
}

all_res <- list()
for (pipe in c("STAR", "kallisto")) for (tag in c("main", "M3")) {
  r <- get_rank(pipe, tag)
  cat("\n=====", pipe, "|", tag, "=====\n")
  cat("tested genes:", r$n_tested, "| with any ENTREZ:", r$n_any, "| ranked (1-to-1):", length(r$gl), "\n")
  gse <- gseGO(geneList = r$gl, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
               minGSSize = 10, maxGSSize = 500, pvalueCutoff = 1, pAdjustMethod = "BH",
               eps = 0, seed = TRUE, verbose = FALSE)
  res <- as.data.frame(gse)
  if (nrow(res) > 0)
    res$core_symbols <- vapply(strsplit(res$core_enrichment, "/"),
                               function(x) paste(r$sym[x], collapse = "/"), character(1))
  write.table(res, file.path(out_dir, sprintf("%s_%s_GO_BP_GSEA_full.tsv", pipe, tag)),
              sep = "\t", quote = FALSE, row.names = FALSE)
  all_res[[paste(pipe, tag)]] <- res
  sig <- res$p.adjust < alpha
  cat("GO terms tested:", nrow(res), "| significant:", sum(sig),
      "(NES>0:", sum(sig & res$NES > 0), "/ NES<0:", sum(sig & res$NES < 0), ")\n")
  show_top(res, "positive NES (up in ALS)", sig & res$NES > 0)
  show_top(res, "negative NES (down in ALS)", sig & res$NES < 0)
}

cmp <- function(a, b, label) {
  sa <- a[a$p.adjust < alpha, c("ID", "NES")]; sb <- b[b$p.adjust < alpha, c("ID", "NES")]
  sh <- merge(sa, sb, by = "ID")
  cat(sprintf("%-26s | sig A %4d | sig B %4d | shared %4d | Jaccard %.3f | same NES sign %d/%d\n",
              label, nrow(sa), nrow(sb), nrow(sh), nrow(sh) / (nrow(sa) + nrow(sb) - nrow(sh)),
              sum(sign(sh$NES.x) == sign(sh$NES.y)), nrow(sh)))
}
cat("\n===== agreement between analyses (significant GO terms) =====\n")
cmp(all_res[["STAR main"]],     all_res[["STAR M3"]],     "STAR: main vs M3")
cmp(all_res[["kallisto main"]], all_res[["kallisto M3"]], "kallisto: main vs M3")
cmp(all_res[["STAR main"]],     all_res[["kallisto main"]], "main: STAR vs kallisto")
cmp(all_res[["STAR M3"]],       all_res[["kallisto M3"]],   "M3: STAR vs kallisto")
cat("\nSaved to:", out_dir, "\n")
