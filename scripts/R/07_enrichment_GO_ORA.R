# 07_enrichment_GO_ORA.R
# GO Biological Process over-representation analysis, STAR and kallisto separately.
# DEG definition (unchanged): padj < 0.05 & |log2FC| >= 0.585 (unshrunken).
# Background = tested genes (padj not NA) with a 1-to-1 ENSEMBL<->ENTREZ mapping.
suppressPackageStartupMessages({ library(clusterProfiler); library(org.Hs.eg.db) })

proj    <- "D:/ALS_transcriptome_project"
out_dir <- file.path(proj, "results/04_enrichment/GO_ORA")
thr <- 0.585; alpha <- 0.05

if (dir.exists(out_dir) && length(list.files(out_dir)) > 0)
  stop("Output folder not empty, stopping to avoid overwriting: ", out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
sink(file.path(out_dir, "ORA_summary.txt"), split = TRUE)
on.exit(sink(), add = TRUE)

cat("GO BP ORA | DEG: padj <", alpha, "& |log2FC| >=", thr, "| BH | GO size 10-500\n")
cat("clusterProfiler", as.character(packageVersion("clusterProfiler")),
    "| org.Hs.eg.db", as.character(packageVersion("org.Hs.eg.db")), "\n")

run_pipe <- function(pipe) {
  f <- file.path(proj, sprintf("results/02_DESeq2/%s/%s_DESeq2_results_all.tsv", pipe, pipe))
  t <- read.delim(f, check.names = FALSE, stringsAsFactors = FALSE)
  t <- t[!is.na(t$padj), ]
  t$ens <- sub("\\..*$", "", t$gene_id)
  m <- suppressMessages(suppressWarnings(
         bitr(unique(t$ens), fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)))
  n1 <- table(m$ENSEMBL); n2 <- table(m$ENTREZID)
  m1 <- m[n1[m$ENSEMBL] == 1 & n2[m$ENTREZID] == 1, ]          # strict 1-to-1
  tt <- merge(t, m1, by.x = "ens", by.y = "ENSEMBL")
  stopifnot(!any(duplicated(tt$ENTREZID)))

  deg_all <- t$padj < alpha & abs(t$log2FoldChange) >= thr
  deg_ok  <- tt$padj < alpha & abs(tt$log2FoldChange) >= thr
  cat("\n=====", pipe, "=====\n")
  cat("tested genes:", nrow(t), "| with any ENTREZ:", length(unique(m$ENSEMBL)),
      "| 1-to-1 (universe):", nrow(tt), "\n")
  cat("DEGs total:", sum(deg_all), "| in universe:", sum(deg_ok),
      "| lost (no/ambiguous ENTREZ):", sum(deg_all) - sum(deg_ok), "\n")

  universe <- tt$ENTREZID
  sets <- list(up   = tt$ENTREZID[deg_ok & tt$log2FoldChange > 0],
               down = tt$ENTREZID[deg_ok & tt$log2FoldChange < 0],
               all  = tt$ENTREZID[deg_ok])
  for (s in names(sets)) {
    ego <- enrichGO(gene = sets[[s]], universe = universe, OrgDb = org.Hs.eg.db,
                    keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH",
                    pvalueCutoff = 1, qvalueCutoff = 1,
                    minGSSize = 10, maxGSSize = 500, readable = TRUE)
    res <- as.data.frame(ego)
    write.table(res, file.path(out_dir, sprintf("%s_GO_BP_ORA_%s_full.tsv", pipe, s)),
                sep = "\t", quote = FALSE, row.names = FALSE)
    sig <- res[res$p.adjust < alpha, ]
    cat(sprintf("\n[%s | %s] input genes: %d | GO terms tested: %d | significant (p.adjust<%.2f): %d\n",
                pipe, s, length(sets[[s]]), nrow(res), alpha, nrow(sig)))
    if (nrow(sig) > 0) print(head(sig[, c("Description", "GeneRatio", "BgRatio", "p.adjust")], 5), row.names = FALSE)

    sim <- tryCatch(simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min), error = function(e) e)
    if (inherits(sim, "error")) {
      cat("  simplify() failed (not fatal):", conditionMessage(sim), "\n")
    } else {
      sr <- as.data.frame(sim)
      write.table(sr, file.path(out_dir, sprintf("%s_GO_BP_ORA_%s_simplified.tsv", pipe, s)),
                  sep = "\t", quote = FALSE, row.names = FALSE)
      cat("  simplified: significant terms =", sum(sr$p.adjust < alpha), "\n")
    }
  }
}

run_pipe("STAR")
run_pipe("kallisto")
cat("\nSaved to:", out_dir, "\n")
