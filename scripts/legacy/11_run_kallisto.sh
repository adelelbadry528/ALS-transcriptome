#!/usr/bin/env bash
# Phase C-2: kallisto quantification, 12 samples, reverse-stranded, 50 bootstraps
set -uo pipefail
source /home/adel/miniconda3/etc/profile.d/conda.sh
conda activate EGCB
cd /mnt/d/ALS_transcriptome_project || exit 1

IDX=kallisto/gencode_v50.idx
mkdir -p kallisto/quant logs

[ -s "$IDX" ] || { echo "ERROR: missing index $IDX"; exit 1; }

for r1 in fastq/*_1.fastq.gz; do
  s=$(basename "$r1" _1.fastq.gz)
  r2="fastq/${s}_2.fastq.gz"
  out="kallisto/quant/${s}"
  if [ -s "${out}/abundance.tsv" ]; then
    echo "### skip ${s} (already done)"
    continue
  fi
  echo "### $(date) kallisto quant ${s}"
  /usr/bin/time -v kallisto quant -i "$IDX" -o "$out" -t 4 -b 50 --rf-stranded "$r1" "$r2" 2>&1 | tail -20
  echo "### $(date) done ${s}"
done

echo "### $(date) summary"
for d in kallisto/quant/*/; do
  s=$(basename "$d")
  rate=$(grep -m1 'pseudoaligned' "${d}/run_info.json" 2>/dev/null | tr -d ' ')
  echo "$s $rate"
done
echo "KALLISTO_DONE $(date)"
