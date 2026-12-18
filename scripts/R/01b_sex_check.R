# 01b_sex_check.R
# Checks the sex listed in metadata_extended.csv against sex-gene expression (XIST, Y-linked genes)
# and shows how PC2 of the STAR PCA relates to sex. Output: results/01_exploratory/sex_check.tsv

setwd(here::here())  # project root (folder with the .Rproj / .here file)

out_file <- "results/01_exploratory/sex_check.tsv"
if (file.exists(out_file)) stop("Output file already exists; stopping to avoid overwriting")

meta    <- read.csv("metadata_extended.csv", stringsAsFactors = FALSE)
tx2gene <- read.delim("kallisto/tx2gene/gencode.v50.tx2gene.tsv", stringsAsFactors = FALSE)
star    <- read.delim("counts/STAR_gene_counts_matrix.tsv", check.names = FALSE)

counts <- as.matrix(star[, -1]); rownames(counts) <- star$gene_id
stopifnot(identical(colnames(counts), meta$sample))

# log2 counts-per-million (no filtering, so sex genes are not lost)
log2cpm <- log2(t(t(counts) / colSums(counts) * 1e6) + 1)

genes <- c("XIST", "RPS4Y1", "DDX3Y", "KDM5D", "UTY")
ids <- unique(tx2gene[tx2gene$gene_name %in% genes, c("gene_id", "gene_name")])
ids <- ids[ids$gene_id %in% rownames(log2cpm), ]
cat("Genes found:\n"); print(ids, row.names = FALSE)

xist  <- colMeans(log2cpm[ids$gene_id[ids$gene_name == "XIST"],  , drop = FALSE])
ymean <- colMeans(log2cpm[ids$gene_id[ids$gene_name != "XIST"], , drop = FALSE])

pca <- read.delim("results/01_exploratory/STAR/pca_coordinates.tsv", check.names = FALSE)
rownames(pca) <- if ("name" %in% colnames(pca)) pca$name else rownames(pca)

res <- data.frame(
  sample        = meta$sample,
  condition     = meta$condition,
  sex_metadata  = meta$sex,
  log2cpm_XIST  = round(xist, 2),
  log2cpm_Ygenes = round(ymean, 2),
  sex_predicted = ifelse(ymean > xist, "Male", "Female"),
  PC1 = round(pca[meta$sample, "PC1"], 1),
  PC2 = round(pca[meta$sample, "PC2"], 1)
)
res$match <- res$sex_metadata == res$sex_predicted

cat("\n=== Sex check ===\n")
print(res, row.names = FALSE)
cat("\nAll predicted sexes match the metadata:", all(res$match), "\n")
cat("Correlation between PC2 and male(1)/female(0):",
    round(cor(res$PC2, as.numeric(res$sex_metadata == "Male")), 3), "\n")

write.table(res, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nSaved:", out_file, "\n")
