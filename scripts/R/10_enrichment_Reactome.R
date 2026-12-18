# 10_enrichment_Reactome.R
# Reactome enrichment (ReactomePA): ORA on main DEGs (up/down/all) and GSEA ranked by Wald stat (main and M3).
# DEG: padj < 0.05 & |log2FC| >= 0.585 (unshrunken). Genes: tested, strict 1-to-1 ENSEMBL<->ENTREZ.
# ORA universe = tested genes with 1-to-1 ENTREZ. NEW output folder. NA rows are excluded from all counts.
suppressPackageStartupMessages({ library(clusterProfiler); library(org.Hs.eg.db); library(ReactomePA) })

proj    <- "D:/ALS_transcriptome_project"
out_dir <- file.path(proj, "results/04_enrichment/Reactome")
thr <- 0.585; alpha <- 0.05

if (dir.exists(out_dir) && length(list.files(out_dir)) > 0)
  stop("Output folder not empty, stopping to avoid overwriting: ", out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
sink(file.path(out_dir, "Reactome_summary.txt"), split = TRUE)
on.exit(sink(), add = TRUE)
set.seed(1234)

wlog  <- character(0)
quiet <- function(expr) withCallingHandlers(expr, warning = function(w) {
  wlog <<- c(wlog, conditionMessage(w)); invokeRestart("muffleWarning") })

cat("Reactome | ReactomePA", as.character(packageVersion("ReactomePA")),
    "| reactome.db", as.character(packageVersion("reactome.db")),
    "| clusterProfiler", as.character(packageVersion("clusterProfiler")), "\n")
cat("ORA: BH, size 10-500, main model | GSEA: Wald stat, multilevel fgsea, BH, size 10-500\n")
cat("NOTE: M3 uses RIN/PMI from metadata_extended.csv (not yet verified against the PDF)\n")

prep <- function(pipe, tag) {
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
  list(tt = tt, n_tested = nrow(t), n_any = length(unique(m$ENSEMBL)))
}

to_df <- function(x) { if (is.null(x)) return(NULL); d <- as.data.frame(x); if (nrow(d) == 0) NULL else d }
sigf  <- function(r) { if (is.null(r)) return(NULL)
  k <- !is.na(r$p.adjust) & r$p.adjust < alpha
  if ("NES" %in% names(r)) k <- k & !is.na(r$NES)
  r[k, ] }
add_sym <- function(r, col, sym) { if (!is.null(r))
  r$symbols <- vapply(strsplit(r[[col]], "/"), function(x) paste(sym[x], collapse = "/"), character(1)); r }
top <- function(r, keep, label, cols) {
  cat(" top", label, ":\n")
  x <- r[keep, ]; x <- x[order(x$p.adjust), ]
  if (nrow(x) > 0) print(head(x[, cols], 5), row.names = FALSE, digits = 3)
}
cmp <- function(a, b, label) {
  sa <- sigf(a); sb <- sigf(b)
  if (is.null(sa) || is.null(sb)) { cat(sprintf("%-34s | one side has no results\n", label)); return(invisible()) }
  if ("NES" %in% names(sa)) {
    sh <- merge(sa[, c("ID", "NES")], sb[, c("ID", "NES")], by = "ID")
    same <- sprintf("same NES sign %d/%d", sum(sign(sh$NES.x) == sign(sh$NES.y)), nrow(sh))
  } else { sh <- merge(sa[, "ID", drop = FALSE], sb[, "ID", drop = FALSE], by = "ID"); same <- "" }
  cat(sprintf("%-34s | A %4d | B %4d | shared %4d | Jaccard %.3f | %s\n", label, nrow(sa), nrow(sb),
              nrow(sh), nrow(sh) / (nrow(sa) + nrow(sb) - nrow(sh)), same))
}

ora <- list(); gse <- list()

## ---------------- ORA (main) ----------------
for (pipe in c("STAR", "kallisto")) {
  p <- prep(pipe, "main"); tt <- p$tt
  sym <- setNames(tt$gene_name, tt$ENTREZID)
  deg <- tt$padj < alpha & abs(tt$log2FoldChange) >= thr
  sets <- list(up = tt$ENTREZID[deg & tt$log2FoldChange > 0],
               down = tt$ENTREZID[deg & tt$log2FoldChange < 0],
               all = tt$ENTREZID[deg])
  cat("\n===== ORA |", pipe, "=====\n")
  cat("tested:", p$n_tested, "| with any ENTREZ:", p$n_any, "| universe (1-to-1):", nrow(tt),
      "| DEGs in universe:", sum(deg), "\n")
  for (s in names(sets)) {
    r <- to_df(quiet(enrichPathway(gene = sets[[s]], universe = tt$ENTREZID, organism = "human",
                                   pvalueCutoff = 1, qvalueCutoff = 1, pAdjustMethod = "BH",
                                   minGSSize = 10, maxGSSize = 500, readable = FALSE)))
    r <- add_sym(r, "geneID", sym)
    ora[[paste(pipe, s)]] <- r
    if (!is.null(r)) write.table(r, file.path(out_dir, sprintf("%s_Reactome_ORA_%s_full.tsv", pipe, s)),
                                 sep = "\t", quote = FALSE, row.names = FALSE)
    sg <- sigf(r)
    cat(sprintf("\n[ORA %s | %s] input genes %d | pathways tested %d | significant %d\n",
                pipe, s, length(sets[[s]]), if (is.null(r)) 0 else nrow(r), if (is.null(sg)) 0 else nrow(sg)))
    if (!is.null(r)) top(r, !is.na(r$p.adjust) & r$p.adjust < alpha, "significant pathways",
                         c("Description", "GeneRatio", "BgRatio", "p.adjust"))
  }
}

## ---------------- GSEA (main and M3) ----------------
for (pipe in c("STAR", "kallisto")) for (tag in c("main", "M3")) {
  p <- prep(pipe, tag); tt <- p$tt
  gl  <- sort(setNames(tt$stat, tt$ENTREZID), decreasing = TRUE)
  sym <- setNames(tt$gene_name, tt$ENTREZID)
  cat("\n===== GSEA |", pipe, "|", tag, "=====\n")
  cat("tested:", p$n_tested, "| with any ENTREZ:", p$n_any, "| ranked (1-to-1):", length(gl), "\n")
  r <- to_df(quiet(gsePathway(geneList = gl, organism = "human", minGSSize = 10, maxGSSize = 500,
                              pvalueCutoff = 1, pAdjustMethod = "BH", verbose = FALSE)))
  r <- add_sym(r, "core_enrichment", sym)
  gse[[paste(pipe, tag)]] <- r
  if (!is.null(r)) write.table(r, file.path(out_dir, sprintf("%s_%s_Reactome_GSEA_full.tsv", pipe, tag)),
                               sep = "\t", quote = FALSE, row.names = FALSE)
  sg <- sigf(r)
  cat("pathways tested:", if (is.null(r)) 0 else nrow(r),
      "| NA rows excluded:", if (is.null(r)) 0 else sum(is.na(r$p.adjust) | is.na(r$NES)),
      "| significant:", if (is.null(sg)) 0 else nrow(sg),
      "(NES>0:", if (is.null(sg)) 0 else sum(sg$NES > 0), "/ NES<0:", if (is.null(sg)) 0 else sum(sg$NES < 0), ")\n")
  if (!is.null(sg)) {
    top(sg, sg$NES > 0, "up in ALS (NES>0)",   c("Description", "setSize", "NES", "p.adjust"))
    top(sg, sg$NES < 0, "down in ALS (NES<0)", c("Description", "setSize", "NES", "p.adjust"))
  }
}

cat("\n===== agreement (significant pathways, NA excluded) =====\n")
for (s in c("up", "down", "all")) cmp(ora[[paste("STAR", s)]], ora[[paste("kallisto", s)]], paste("ORA", s, ": STAR vs kallisto"))
cmp(gse[["STAR main"]],     gse[["STAR M3"]],       "GSEA STAR: main vs M3")
cmp(gse[["kallisto main"]], gse[["kallisto M3"]],   "GSEA kallisto: main vs M3")
cmp(gse[["STAR main"]],     gse[["kallisto main"]], "GSEA main: STAR vs kallisto")
cmp(gse[["STAR M3"]],       gse[["kallisto M3"]],   "GSEA M3: STAR vs kallisto")

cat("\n===== warnings raised during the run (unique) =====\n")
if (length(wlog) == 0) cat("none\n") else print(unique(wlog))
cat("\nSaved to:", out_dir, "\n")
