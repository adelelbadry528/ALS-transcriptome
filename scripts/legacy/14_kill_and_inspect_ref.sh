#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1

echo "--- stopping index build (incomplete, memory-critical) ---"
pkill -f 'scripts/13_fast_setup.sh' 2>/dev/null
pkill -f 'kallisto index' 2>/dev/null
pkill -f 'time -v kallisto' 2>/dev/null
sleep 3
pgrep -af 'kallisto index' | cut -c1-100 || echo "(stopped)"
[ -s kallisto/gencode_v50.idx ] && mv -f kallisto/gencode_v50.idx kallisto/gencode_v50.idx.partial
free -g | head -2

echo
echo "--- reference sanity: chromosomes carrying transcripts ---"
awk -F'\t' '$3=="transcript"{print $1}' /home/adel/als_ref/gencode.v50.annotation.gtf \
  | sort | uniq -c | sort -rn | head -15

echo
echo "--- how many transcripts on primary chromosomes? ---"
awk -F'\t' '$3=="transcript" && ($1=="chr1"||$1=="chr2"||$1=="chr3"||$1=="chr4"||$1=="chr5"||$1=="chr6"||$1=="chr7"||$1=="chr8"||$1=="chr9"||$1=="chr10"||$1=="chr11"||$1=="chr12"||$1=="chr13"||$1=="chr14"||$1=="chr15"||$1=="chr16"||$1=="chr17"||$1=="chr18"||$1=="chr19"||$1=="chr20"||$1=="chr21"||$1=="chr22"||$1=="chrX"||$1=="chrY"||$1=="chrM"){n++} END{print n+0}' \
  /home/adel/als_ref/gencode.v50.annotation.gtf

echo
echo "--- gene_type distribution (transcripts) ---"
awk -F'\t' '$3=="transcript"{match($9,/gene_type "[^"]+"/); t=substr($9,RSTART+11,RLENGTH-12); print t}' \
  /home/adel/als_ref/gencode.v50.annotation.gtf | sort | uniq -c | sort -rn | head -10

echo
echo "--- duplicate transcript IDs in FASTA? ---"
zcat /home/adel/als_ref/gencode.v50.transcripts.fa.gz | grep '^>' | cut -d'|' -f1 | sort | uniq -d | wc -l
