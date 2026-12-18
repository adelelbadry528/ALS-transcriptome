#!/usr/bin/env bash
# Phase B: BAM-based gene counting (featureCounts) for validation + SRR32032815 rescue
set -uo pipefail
source /home/adel/miniconda3/etc/profile.d/conda.sh
conda activate EGCB
cd /mnt/d/ALS_transcriptome_project || exit 1
mkdir -p counts logs

GTF=reference/annotation/gencode.v50.annotation.gtf

run_fc () {
  local s=$1 strand=$2 tag=$3
  local bam=aligned/${s}/${s}_Aligned.sortedByCoord.out.bam
  echo "### $(date) START ${s} -s ${strand} -> counts/fc_${s}_${tag}.txt"
  /usr/bin/time -v featureCounts -T 4 -p --countReadPairs -s "${strand}" \
      -t exon -g gene_id -a "${GTF}" \
      -o "counts/fc_${s}_${tag}.txt" "${bam}" 2>&1 | tail -25
  echo "### $(date) DONE ${s} ${tag}"
}

# validation sample: has STAR ReadsPerGene already
run_fc SRR32032813 2 reverse

# rescue sample: missing STAR ReadsPerGene
run_fc SRR32032815 2 reverse

echo "ALL_DONE $(date)"
