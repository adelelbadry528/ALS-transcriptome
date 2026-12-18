# 09b_GSEA_summary_corrected.R
# Recomputes the GSEA summary from the saved full tables, excluding rows with NA p.adjust/NES.
# Reason: the summary written by 09_enrichment_GSEA_GO.R counted NA rows (2-3 empty rows per table).
# Does not modify 09, GSEA_summary.txt or the *_full.tsv tables.
proj  <- "D:/ALS_transcriptome_project"
d     <- file.path(proj, "results/04_enrichment/GSEA_GO")
out   <- file.path(d, "GSEA_summary_corrected.txt")
alpha <- 0.05
if (file.exists(out)) stop("Already exists, stopping to avoid overwriting: ", out)
sink(out, split = TRUE); on.exit(sink(), add = TRUE)

cat("GSEA GO BP summary (corrected) | significant = p.adjust <", alpha, "and NES not NA\n")
cat("Source tables: *_GO_BP_GSEA_full.tsv (produced by 09_enrichment_GSEA_GO.R)\n")
cat("Why corrected: fgsea returned NA p-value/NES for 2-3 gene sets per run (unbalanced gene-level statistics),\n")
cat("and one gene set had an NA ID; these rows are empty and are excluded here.\n")
cat("M3 = ~ sex + RIN + PMI + condition (RIN/PMI from metadata_extended.csv, not yet verified against the PDF)\n")

rd <- function(p, t) read.delim(file.path(d, sprintf("%s_%s_GO_BP_GSEA_full.tsv", p, t)),
                                stringsAsFactors = FALSE)
x <- list("STAR main" = rd("STAR", "main"), "STAR M3" = rd("STAR", "M3"),
          "kallisto main" = rd("kallisto", "main"), "kallisto M3" = rd("kallisto", "M3"))
sigf <- function(r) r[!is.na(r$p.adjust) & r$p.adjust < alpha & !is.na(r$NES), ]

for (n in names(x)) {
  r <- x[[n]]; s <- sigf(r)
  cat(sprintf("\n===== %s =====\nrows %d | NA rows excluded %d | significant %d (NES>0 %d / NES<0 %d)\n",
              n, nrow(r), sum(is.na(r$p.adjust) | is.na(r$NES)), nrow(s), sum(s$NES > 0), sum(s$NES < 0)))
  for (sg in c("up in ALS (NES>0)", "down in ALS (NES<0)")) {
    y <- if (grepl("up", sg)) s[s$NES > 0, ] else s[s$NES < 0, ]
    y <- y[order(y$p.adjust), ]
    cat(" top", sg, ":\n")
    print(head(y[, c("Description", "setSize", "NES", "p.adjust")], 5), row.names = FALSE, digits = 3)
  }
}

cmp2 <- function(a, b, label) {
  sa <- sigf(a)[, c("ID", "NES")]; sb <- sigf(b)[, c("ID", "NES")]
  sh <- merge(sa, sb, by = "ID")
  cat(sprintf("%-24s | A %4d | B %4d | shared %4d | Jaccard %.3f | same NES sign %d/%d\n",
              label, nrow(sa), nrow(sb), nrow(sh), nrow(sh) / (nrow(sa) + nrow(sb) - nrow(sh)),
              sum(sign(sh$NES.x) == sign(sh$NES.y)), nrow(sh)))
}
cat("\n===== agreement between analyses (significant GO terms) =====\n")
cmp2(x[["STAR main"]],     x[["STAR M3"]],       "STAR: main vs M3")
cmp2(x[["kallisto main"]], x[["kallisto M3"]],   "kallisto: main vs M3")
cmp2(x[["STAR main"]],     x[["kallisto main"]], "main: STAR vs kallisto")
cmp2(x[["STAR M3"]],       x[["kallisto M3"]],   "M3: STAR vs kallisto")
cat("\nSaved to:", out, "\n")
