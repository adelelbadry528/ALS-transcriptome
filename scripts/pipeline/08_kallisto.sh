#!/usr/bin/env bash
# kallisto index (k = 31) and quantification, reverse-stranded, no bootstraps.
set -euo pipefail
IDX=kallisto/reference/gencode.v50.idx
[ -s "$IDX" ] || kallisto index -i "$IDX" -k 31 kallisto/reference/gencode.v50.transcripts.fa
mkdir -p kallisto/quant kallisto/logs
for s in $(tail -n +2 metadata.csv | cut -d, -f1); do
  [ -s kallisto/quant/$s/abundance.h5 ] && { echo "done: $s"; continue; }
  kallisto quant -i "$IDX" -o kallisto/quant/$s -t 4 --rf-stranded \
    fastq/${s}_1.fastq.gz fastq/${s}_2.fastq.gz 2> kallisto/logs/${s}_quant.log
done
