#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
G=reference/annotation/gencode.v50.annotation.gtf
echo "size:"; ls -la "$G"
echo "total lines:"; wc -l < "$G"
echo "feature types:"
awk -F'\t' 'BEGIN{OFS="\t"} $3!="" && $0!~/^#/{print $3}' "$G" | sort | uniq -c | sort -rn | head -10
echo "header lines:"; head -3 "$G" | cut -c1-120
echo "gene lines:"; awk -F'\t' '$3=="gene"' "$G" | wc -l
echo "tx2gene current:"; wc -l < reference/annotation/tx2gene.tsv
echo "index log:"; tail -n 5 logs/10_kallisto_index.log
