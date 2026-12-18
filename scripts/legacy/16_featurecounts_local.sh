#!/usr/bin/env bash
# Re-run featureCounts with ALL temp/output on ext4; copy only the final table back.
set -uo pipefail
source /home/adel/miniconda3/etc/profile.d/conda.sh
conda activate EGCB
cd /mnt/d/ALS_transcriptome_project || exit 1

echo "--- stopping current run ---"
pkill -f 'featureCounts -T 4' 2>/dev/null
pkill -f '15_featurecounts_fast.sh' 2>/dev/null
sleep 3
echo "--- removing featureCounts temp files it created (not project data) ---"
rm -f counts/temp-core-*.tmp
ls counts/

EXON=/home/adel/als_ref/gencode.v50.exon.gtf
WORK=/home/adel/work
mkdir -p "$WORK/counts" "$WORK/tmp"

for s in SRR32032813 SRR32032815; do
  bam=aligned/${s}/${s}_Aligned.sortedByCoord.out.bam
  echo "--- START $s $(date)"
  TMPDIR="$WORK/tmp" /usr/bin/time -f "ELAPSED %E  MAXRSS %MkB" \
    featureCounts -T 4 -p --countReadPairs -s 2 \
      -t exon -g gene_id -a "$EXON" \
      -o "$WORK/counts/fc_${s}_reverse.txt" "$bam" 2>&1 | tail -20
  cp "$WORK/counts/fc_${s}_reverse.txt" "counts/fc_${s}_reverse.txt"
  cp "$WORK/counts/fc_${s}_reverse.txt.summary" "counts/fc_${s}_reverse.txt.summary" 2>/dev/null
  echo "--- DONE $s $(date)"
done
echo "FC_DONE $(date)"
ls -la counts/
