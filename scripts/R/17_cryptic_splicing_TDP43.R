# 17_cryptic_splicing_TDP43.R
# TDP-43 loss of function is the molecular hallmark of ALS. It lets cryptic exons
# into some transcripts, most specifically STMN2 (cryptic exon 2a, truncated
# STMN2) and UNC13A (cryptic exon between exons 20 and 21).
#   A. Junction reads from STAR SJ.out.tab (unique reads):
#      STMN2 exon 1 -> cryptic exon 2a (intron chr8:79,611,215-79,616,821) versus
#      exon 1 -> exon 2 (chr8:79,611,215-79,636,801); UNC13A junctions that start or
#      end inside intron 20 (chr19:17,641,557-17,642,844, minus strand).
#   B. Read coverage of the STMN2 cryptic exon 2a region in the BAM files
#      (chr8:79,616,822-79,617,100) against an intron-1 background window of the
#      same size, as a junction-independent measure.
#   C. Genome-wide screen for cryptic-exon-like junctions: not in GENCODE
#      (SJ.out.tab column 6 = 0), one end at an annotated splice site, >= 2 unique
#      reads in >= 3 of 8 ALS samples and none in controls, inside a protein-coding
#      gene expressed in the controls (median >= 100 annotated-junction reads per
#      control), so that absence in controls is not simply absence of the transcript.
# Needs the STAR outputs in aligned/ (not in the repository because of their size).
# Output: results/11_cryptic_splicing/ (never overwritten)

setwd(here::here())
suppressPackageStartupMessages({ library(data.table); library(Rsamtools); library(GenomicAlignments); library(GenomicRanges) })

out_dir <- "results/11_cryptic_splicing"
if (dir.exists(out_dir) && length(list.files(out_dir))) stop("Output folder not empty: ", out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
sink(file.path(out_dir, "summary.txt"), split = TRUE)

meta <- read.csv("metadata.csv", stringsAsFactors = FALSE)
star_file <- function(s, suffix) {
  f <- file.path("aligned", paste0(s, "_rerun"), paste0(s, suffix))    # verified re-run (SRR32032815)
  if (file.exists(f)) f else file.path("aligned", s, paste0(s, suffix))
}
sj <- rbindlist(lapply(meta$sample, function(s) {
  d <- fread(star_file(s, "_SJ.out.tab"), header = FALSE,
             col.names = c("chr", "start", "end", "strand", "motif", "annotated", "unique", "multi", "overhang"))
  d[, sample := s]
}))
sj[, condition := meta$condition[match(sample, meta$sample)]]
mapped <- sapply(meta$sample, function(s) {
  l <- readLines(star_file(s, "_Log.final.out"))
  as.numeric(trimws(sub(".*\\|", "", grep("Uniquely mapped reads number", l, value = TRUE))))
})

# ---- A. STMN2 and UNC13A junctions --------------------------------------------------
jx <- function(ch, s0, e0) sapply(meta$sample, function(x) sj[sample == x & chr == ch & start == s0 & end == e0, sum(unique)])
A <- data.frame(sample = meta$sample, condition = meta$condition, unique_mapped_M = round(mapped / 1e6, 1),
  STMN2_exon1_exon2 = jx("chr8", 79611215, 79636801),
  STMN2_exon1_cryptic2a = jx("chr8", 79611215, 79616821),
  UNC13A_exon20_exon21 = jx("chr19", 17641557, 17642844),
  UNC13A_intron20_cryptic = sapply(meta$sample, function(x) sj[sample == x & chr == "chr19" &
    ((start == 17641557 & end < 17642844) | (end == 17642844 & start > 17641557)), sum(unique)]))
A$STMN2_cryptic_fraction <- round(A$STMN2_exon1_cryptic2a / (A$STMN2_exon1_cryptic2a + A$STMN2_exon1_exon2), 3)
cat("=== A. Junction reads (unique) ===\n"); print(A, row.names = FALSE)
pres <- table(factor(A$condition, levels = c("ALS", "Control")), A$STMN2_exon1_cryptic2a > 0)
cat("\nSTMN2 cryptic exon 2a junction detected (>= 1 read): ALS", sum(A$STMN2_exon1_cryptic2a[A$condition == "ALS"] > 0), "of 8,",
    "Control", sum(A$STMN2_exon1_cryptic2a[A$condition == "Control"] > 0), "of 4; Fisher p =",
    signif(fisher.test(pres)$p.value, 3), "\n")
write.csv(A, file.path(out_dir, "STMN2_UNC13A_junctions.csv"), row.names = FALSE)

# ---- B. Coverage of the STMN2 cryptic exon 2a region -----------------------------------
win <- GRanges("chr8", IRanges(c(79616822, 79625000), width = 279), name = c("cryptic_exon_2a", "intron1_background"))
# Count only reads with aligned bases inside each window: spliced reads that skip
# intron 1 (exon 1 -> exon 2) span both windows and must not be counted.
p <- ScanBamParam(which = win, mapqFilter = 255, flag = scanBamFlag(isSecondaryAlignment = FALSE))
B <- do.call(rbind, lapply(meta$sample, function(s) {
  ga <- readGAlignments(star_file(s, "_Aligned.sortedByCoord.out.bam"), param = p, use.names = TRUE)
  ga <- ga[!duplicated(paste(names(ga), start(ga), cigar(ga)))]   # a read returned for both windows counts once
  n <- countOverlaps(win, grglist(ga))
  data.frame(sample = s, condition = meta$condition[meta$sample == s],
             cryptic_2a_reads = n[1], intron1_background_reads = n[2],
             cryptic_per_100M = round(n[1] / mapped[s] * 1e8, 1),
             cryptic_over_background = round((n[1] + 1) / (n[2] + 1), 2))
}))
cat("\n=== B. Reads in the cryptic exon 2a window vs an intron-1 background window (279 bp each) ===\n")
print(B, row.names = FALSE)
cat("Wilcoxon ALS vs Control, cryptic/background ratio: p =",
    signif(wilcox.test(cryptic_over_background ~ condition, data = B, exact = FALSE)$p.value, 3), "\n")
write.csv(B, file.path(out_dir, "STMN2_cryptic_exon_coverage.csv"), row.names = FALSE)

# ---- C. Genome-wide screen for cryptic-exon-like junctions ----------------------------
nov <- sj[annotated == 0, .(reads = sum(unique)), by = .(chr, start, end, sample)]
w <- dcast(nov, chr + start + end ~ sample, value.var = "reads", fill = 0)
als <- meta$sample[meta$condition == "ALS"]; ctl <- meta$sample[meta$condition == "Control"]
for (x in setdiff(meta$sample, names(w))) w[, (x) := 0]
w[, n_ALS := rowSums(.SD >= 2), .SDcols = als]
w[, n_Control := rowSums(.SD > 0), .SDcols = ctl]
cand <- w[n_ALS >= 3 & n_Control == 0]
ann <- unique(sj[annotated == 1, .(chr, start, end)])
cand[, anchored := paste(chr, start) %in% paste(ann$chr, ann$start) | paste(chr, end) %in% paste(ann$chr, ann$end)]

# protein-coding genes from the GENCODE annotation (streamed)
con <- gzfile("reference/annotation/gencode.v50.annotation.gtf.gz", "r"); genes <- list()
repeat {
  l <- readLines(con, n = 200000); if (!length(l)) break
  l <- l[grepl("\tgene\t", l, fixed = TRUE)]
  if (length(l)) { f <- tstrsplit(l, "\t", fixed = TRUE)
    genes[[length(genes) + 1]] <- data.table(chr = f[[1]], gstart = as.integer(f[[4]]), gend = as.integer(f[[5]]),
      gene = sub('.*gene_name "([^"]+)".*', "\\1", f[[9]]), type = sub('.*gene_type "([^"]+)".*', "\\1", f[[9]])) }
}
close(con); genes <- rbindlist(genes)[type == "protein_coding"]
gr_g <- GRanges(genes$chr, IRanges(genes$gstart, genes$gend))

# expression of each gene in controls: median annotated-junction reads per control sample
ctl_aj <- sj[annotated == 1 & condition == "Control"]
ov_e <- findOverlaps(GRanges(ctl_aj$chr, IRanges(ctl_aj$start, ctl_aj$end)), gr_g, type = "within")
ge <- data.table(g = subjectHits(ov_e), sample = ctl_aj$sample[queryHits(ov_e)], reads = ctl_aj$unique[queryHits(ov_e)])
ge <- ge[, .(r = sum(reads)), by = .(g, sample)][, .(ctl_median = median(c(r, rep(0, length(ctl) - .N)))), by = g]
genes[, ctl_median := 0]; genes[ge$g, ctl_median := ge$ctl_median]

ov <- findOverlaps(GRanges(cand$chr, IRanges(cand$start, cand$end)), gr_g, type = "within")
best <- data.table(q = queryHits(ov), gene = genes$gene[subjectHits(ov)], ctl = genes$ctl_median[subjectHits(ov)])
best <- best[order(q, -ctl)][!duplicated(q)]
cand[, gene := NA_character_]; cand[, gene_ctl_median_reads := NA_real_]
cand[best$q, `:=`(gene = best$gene, gene_ctl_median_reads = best$ctl)]
cand[, total_ALS_reads := rowSums(.SD), .SDcols = als]
keep <- cand$anchored & !is.na(cand$gene_ctl_median_reads) & cand$gene_ctl_median_reads >= 100
cat("\n=== C. Cryptic-exon-like junctions ===\n")
cat("Unannotated junctions in >= 3 of 8 ALS (>= 2 reads) and no control:", nrow(cand),
    "| anchored at a known splice site:", sum(cand$anchored),
    "| and inside a protein-coding gene expressed in controls:", sum(keep), "\n")
# Chance level: the same count (unannotated, anchored, >= 3 of 8 with >= 2 reads, 0 of 4)
# for every one of the 495 ways to split the 12 samples into 8 vs 4
M <- as.matrix(w[, meta$sample, with = FALSE])
anch_all <- paste(w$chr, w$start) %in% paste(ann$chr, ann$start) | paste(w$chr, w$end) %in% paste(ann$chr, ann$end)
M <- M[anch_all, , drop = FALSE]
splits <- combn(12, 4)
null_n <- apply(splits, 2, function(ci) sum(rowSums(M[, -ci, drop = FALSE] >= 2) >= 3 & rowSums(M[, ci, drop = FALSE] > 0) == 0))
true_ci <- which(apply(splits, 2, function(ci) setequal(meta$sample[ci], ctl)))
cat("Anchored ALS-only junctions with the real labels:", null_n[true_ci], "| other 494 splits: median", median(null_n[-true_ci]),
    ", range", min(null_n[-true_ci]), "-", max(null_n[-true_ci]), "| rank of the real split:",
    sum(null_n >= null_n[true_ci]), "of 495\n")
write.csv(data.frame(split = seq_along(null_n), n_junctions = null_n, real_labels = seq_along(null_n) == true_ci),
          file.path(out_dir, "permutation_splits.csv"), row.names = FALSE)
hits <- cand[keep]; setorder(hits, -n_ALS, -total_ALS_reads)
# examples of cryptic-exon targets reported in TDP-43 depletion studies
known <- c("STMN2", "UNC13A", "KALRN", "CAMK2B", "AGRN", "SYT7", "PFKP", "ATG4B", "RAP1GAP", "HDGFL2", "ELAVL3", "SETD5", "MYO18A")
cat("Known TDP-43 cryptic-exon genes among the filtered junctions:",
    if (any(hits$gene %in% known)) paste(unique(hits$gene[hits$gene %in% known]), collapse = ", ") else "none", "\n")
cat("Known TDP-43 cryptic-exon genes among all ALS-only junctions (before the filters):",
    if (any(cand$gene %in% known)) paste(unique(cand$gene[cand$gene %in% known]), collapse = ", ") else "none", "\n\n")
print(head(hits[, c("chr", "start", "end", "gene", "gene_ctl_median_reads", "n_ALS", "total_ALS_reads"), with = FALSE], 30), row.names = FALSE)
fwrite(hits, file.path(out_dir, "ALS_only_cryptic_like_junctions.tsv"), sep = "\t")
fwrite(cand, file.path(out_dir, "ALS_only_unannotated_junctions_all.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
sink()
