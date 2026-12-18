# 11_figures.R
# Final figures from saved results (no new analysis). Default sizes. NEW output folder.
suppressPackageStartupMessages({ library(DESeq2); library(ggplot2) })

proj    <- "D:/ALS_transcriptome_project"
out_dir <- file.path(proj, "results/05_figures")
alpha <- 0.05; thr <- 0.585
cols  <- c(ALS = "#B2182B", Control = "#2166AC")

if (dir.exists(out_dir) && length(list.files(out_dir)) > 0)
  stop("Output folder not empty, stopping to avoid overwriting: ", out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_bw(base_size = 12))

md  <- read.csv(file.path(proj, "metadata_extended.csv"), stringsAsFactors = FALSE)
res <- lapply(c(STAR = "STAR", kallisto = "kallisto"), function(p)
  read.delim(file.path(proj, sprintf("results/02_DESeq2/%s/%s_DESeq2_results_all.tsv", p, p)),
             stringsAsFactors = FALSE, check.names = FALSE))

## ---- shared DEGs: same direction in both pipelines, real gene names; top 20 up + 20 down by STAR Wald stat ----
deg_ids <- function(r) r$gene_id[!is.na(r$padj) & r$padj < alpha & abs(r$log2FoldChange) >= thr]
shared  <- intersect(deg_ids(res$STAR), deg_ids(res$kallisto))
s <- res$STAR[match(shared, res$STAR$gene_id), ]
k <- res$kallisto[match(shared, res$kallisto$gene_id), ]
s <- s[sign(s$log2FoldChange) == sign(k$log2FoldChange), ]
s <- s[!grepl("^ENSG", s$gene_name) & !duplicated(s$gene_name), ]
sel <- c(head(s$gene_id[order(-s$stat)], 20), head(s$gene_id[order(s$stat)], 20))
sel_names <- res$STAR$gene_name[match(sel, res$STAR$gene_id)]
cat("shared same-direction DEGs with names:", nrow(s), "| heatmap genes:", length(sel), "\n")

wrap <- function(w) scales::label_wrap(w)
pct  <- function(x) as.numeric(sub("/.*", "", x)) / as.numeric(sub(".*/", "", x))

for (pipe in c("STAR", "kallisto")) {
  cat("\n==", pipe, "==\n")
  dds <- readRDS(file.path(proj, sprintf("results/02_DESeq2/%s/%s_dds.rds", pipe, pipe)))
  m   <- md[match(colnames(dds), md$sample), ]
  stopifnot(identical(m$sample, colnames(dds)))
  vsd <- tryCatch(vst(dds, blind = TRUE), error = function(e) varianceStabilizingTransformation(dds, blind = TRUE))
  mat <- assay(vsd)

  ## 1) PCA
  top <- order(apply(mat, 1, var), decreasing = TRUE)[1:500]
  pc  <- prcomp(t(mat[top, ])); ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  df  <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], condition = m$condition, sex = m$sex,
                    lab = sub("SRR32032", "", m$sample))
  p1 <- ggplot(df, aes(PC1, PC2, colour = condition, shape = sex)) +
    geom_point(size = 4) + geom_text(aes(label = lab), vjust = -1.2, size = 3, show.legend = FALSE) +
    scale_colour_manual(values = cols) +
    labs(title = sprintf("%s: PCA (VST, top 500 variable genes)", pipe),
         x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]))
  ggsave(file.path(out_dir, sprintf("%s_PCA.png", pipe)), p1, width = 7, height = 5, dpi = 300)

  ## 2) heatmap of shared DEGs
  stopifnot(all(sel %in% rownames(mat)))
  z <- t(scale(t(mat[sel, ]))); rownames(z) <- sel_names
  gene_order <- rownames(z)[hclust(dist(z))$order]
  ord  <- m$sample[order(m$condition, m$sample)]
  lab  <- setNames(sprintf("%s\n%s | %s", sub("SRR32032", "", m$sample), m$condition, substr(m$sex, 1, 1)), m$sample)
  long <- data.frame(gene = factor(rep(rownames(z), ncol(z)), levels = rev(gene_order)),
                     sample = factor(rep(colnames(z), each = nrow(z)), levels = ord),
                     z = as.vector(z))
  p2 <- ggplot(long, aes(sample, gene, fill = z)) + geom_tile() +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                         limits = c(-2.5, 2.5), oob = scales::squish, name = "row z-score") +
    scale_x_discrete(labels = lab[ord]) +
    labs(title = sprintf("%s: top shared DEGs (20 up + 20 down in ALS), VST row z-scores", pipe), x = NULL, y = NULL) +
    theme(axis.text.x = element_text(size = 7), axis.text.y = element_text(size = 8), panel.grid = element_blank())
  ggsave(file.path(out_dir, sprintf("%s_heatmap_shared_DEGs.png", pipe)), p2, width = 8, height = 9, dpi = 300)

  ## 3) GO BP ORA dotplot (simplified), top 10 per direction
  go <- do.call(rbind, lapply(c(up = "up", down = "down"), function(dir) {
    x <- read.delim(file.path(proj, sprintf("results/04_enrichment/GO_ORA/%s_GO_BP_ORA_%s_simplified.tsv", pipe, dir)),
                    stringsAsFactors = FALSE)
    x <- head(x[!is.na(x$p.adjust) & x$p.adjust < alpha, ][order(x$p.adjust[!is.na(x$p.adjust) & x$p.adjust < alpha]), ], 10)
    x$direction <- ifelse(dir == "up", "Up in ALS", "Down in ALS"); x }))
  go$ratio <- pct(go$GeneRatio)
  go$Description <- factor(go$Description, levels = rev(unique(go$Description)))
  p3 <- ggplot(go, aes(ratio, Description, size = Count, colour = -log10(p.adjust))) +
    geom_point() + facet_wrap(~ direction, scales = "free_y", ncol = 1) +
    scale_colour_viridis_c(name = "-log10(p.adjust)") + scale_y_discrete(labels = wrap(45)) +
    labs(title = sprintf("%s: GO Biological Process ORA (simplified)", pipe), x = "GeneRatio", y = NULL)
  ggsave(file.path(out_dir, sprintf("%s_GO_BP_ORA_dotplot.png", pipe)), p3, width = 8, height = 9, dpi = 300)

  ## 4) Reactome GSEA (main), top 10 per direction by |NES| among p.adjust < alpha
  rg <- read.delim(file.path(proj, sprintf("results/04_enrichment/Reactome/%s_main_Reactome_GSEA_full.tsv", pipe)),
                   stringsAsFactors = FALSE)
  rg <- rg[!is.na(rg$p.adjust) & rg$p.adjust < alpha & !is.na(rg$NES), ]
  rg <- rbind(head(rg[rg$NES > 0, ][order(-rg$NES[rg$NES > 0]), ], 10),
              head(rg[rg$NES < 0, ][order(rg$NES[rg$NES < 0]), ], 10))
  rg$direction <- ifelse(rg$NES > 0, "Up in ALS", "Down in ALS")
  rg$Description <- factor(rg$Description, levels = rg$Description[order(rg$NES)])
  p4 <- ggplot(rg, aes(NES, Description, fill = direction)) + geom_col() +
    scale_fill_manual(values = c("Up in ALS" = cols[["ALS"]], "Down in ALS" = cols[["Control"]]), name = NULL) +
    scale_y_discrete(labels = wrap(50)) +
    labs(title = sprintf("%s: Reactome GSEA (main model)", pipe),
         subtitle = "top 10 per direction by |NES|, p.adjust < 0.05", x = "NES", y = NULL)
  ggsave(file.path(out_dir, sprintf("%s_Reactome_GSEA_NES.png", pipe)), p4, width = 9, height = 7, dpi = 300)
  cat("saved 4 figures for", pipe, "\n")
}

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("\nFiles in", out_dir, ":\n"); print(list.files(out_dir))
