#!/usr/bin/env bash
# featureCounts on the two needed samples, using the fast ext4 exon-only GTF.
set -uo pipefail
source /home/adel/miniconda3/etc/profile.d/conda.sh
conda activate EGCB
cd /mnt/d/ALS_transcriptome_project || exit 1

EXON=/home/adel/als_ref/gencode.v50.exon.gtf
mkdir -p counts logs

for s in SRR32032813 SRR32032815; do
  bam=aligned/${s}/${s}_Aligned.sortedByCoord.out.bam
  echo "--- START $s $(date)"
  /usr/bin/time -f "ELAPSED %E  MAXRSS %MkB" featureCounts -T 4 -p --countReadPairs -s 2 \
      -t exon -g gene_id -a "$EXON" \
      -o "counts/fc_${s}_reverse.txt" "$bam" 2>&1 | tail -20
  echo "--- DONE $s $(date)"
done
echo "FC_DONE $(date)"
