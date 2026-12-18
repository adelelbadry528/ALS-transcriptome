# 00_tximport_kallisto.R
# Gene-level import of the 12 kallisto quantifications (tximport).
# ALREADY RUN on 2026-11-12. Kept for documentation / reproducibility.
# Re-running stops at the output-folder check below (folder is not empty) so nothing is overwritten.
# Output folder: results/kallisto_tximport

setwd(here::here())  # project root (folder with the .Rproj / .here file)

suppressPackageStartupMessages({
  library(tximport)
  library(readr)
})

# ---- 0) Output folder (refuse to overwrite) ----
out_dir <- "results/kallisto_tximport"
if (dir.exists(out_dir) && length(list.files(out_dir)) > 0) {
  stop("Output folder already has files; stopping to avoid overwriting")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 1) Samples, files, tx2gene ----
meta    <- read.csv("metadata.csv", stringsAsFactors = FALSE)
samples <- meta$sample
files   <- file.path("kallisto/quant", samples, "abundance.tsv")
names(files) <- samples
stopifnot(length(samples) == 12, all(file.exists(files)))

tx2gene <- read.delim("kallisto/tx2gene/gencode.v50.tx2gene.tsv",
                      stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(tx2gene$transcript_id))

# ---- 2) tximport ----
txi <- tximport(files,
                type = "kallisto",
                tx2gene = tx2gene[, c("transcript_id", "gene_id")],
                txOut = FALSE,
                countsFromAbundance = "no",
                ignoreTxVersion = FALSE)

# ---- 3) Validation ----
cat("\n=== Validation ===\n")
cat("dim(counts):", dim(txi$counts), "(expect 78733 x 12)\n")
cat("sample order matches metadata:", identical(colnames(txi$counts), samples), "\n")
cat("any NA in counts:", anyNA(txi$counts), "\n")
cat("any negative counts:", any(txi$counts < 0), "\n")
cat("duplicated gene IDs:", anyDuplicated(rownames(txi$counts)), "\n")

star <- read.delim("counts/STAR_gene_counts_matrix.tsv", check.names = FALSE)
cat("gene sets identical to STAR matrix:", setequal(rownames(txi$counts), star$gene_id), "\n")

cat("\nLibrary sizes (sum of estimated counts):\n")
print(round(colSums(txi$counts)))

# ---- 4) Save outputs ----
saveRDS(txi, file.path(out_dir, "kallisto_txi_gene.rds"))

write_mat <- function(m, name) {
  df <- data.frame(gene_id = rownames(m), m, check.names = FALSE)
  write.table(df, file.path(out_dir, name), sep = "\t",
              quote = FALSE, row.names = FALSE)
}
write_mat(txi$counts,    "kallisto_gene_counts.tsv")
write_mat(txi$length,    "kallisto_gene_lengths.tsv")
write_mat(txi$abundance, "kallisto_gene_tpm.tsv")

writeLines(c(
  "tximport settings: type=kallisto, txOut=FALSE, countsFromAbundance=no, ignoreTxVersion=FALSE",
  "tx2gene: kallisto/tx2gene/gencode.v50.tx2gene.tsv (from gencode.v50.annotation.gtf)",
  paste("date:", Sys.time())
), file.path(out_dir, "tximport_provenance.txt"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

cat("\nSaved to", out_dir, ":\n")
print(list.files(out_dir))