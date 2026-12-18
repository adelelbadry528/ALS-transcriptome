#!/usr/bin/env bash
# Fast path: stage references on ext4 (fast), then run tx2gene, kallisto index, featureCounts.
set -uo pipefail
source /home/adel/miniconda3/etc/profile.d/conda.sh
conda activate EGCB
cd /mnt/d/ALS_transcriptome_project || exit 1

REF=/home/adel/als_ref
mkdir -p "$REF" kallisto counts logs

GTF_SRC=reference/annotation/gencode.v50.annotation.gtf
TX_SRC=reference/transcriptome/gencode.v50.transcripts.fa.gz
GTF=$REF/gencode.v50.annotation.gtf
EXON=$REF/gencode.v50.exon.gtf

echo "### $(date) STEP 1 copy reference to ext4"
[ -s "$GTF" ] || cp "$GTF_SRC" "$GTF"
[ -s "$REF/gencode.v50.transcripts.fa.gz" ] || cp "$TX_SRC" "$REF/"
ls -la "$REF"

echo "### $(date) STEP 2 exon-only GTF"
if [ ! -s "$EXON" ]; then
  awk -F'\t' '$3=="exon"' "$GTF" > "$EXON"
fi
ls -la "$EXON"

echo "### $(date) STEP 3 tx2gene"
/home/adel/miniconda3/envs/EGCB/bin/python - "$GTF" > reference/annotation/tx2gene.tsv <<'PY'
import re, sys
gtf = sys.argv[1]
seen = set()
with open(gtf) as fh:
    for line in fh:
        if "\ttranscript\t" not in line:
            continue
        p = line.rstrip("\n").split("\t")
        attrs = p[8]
        g = re.search(r'gene_id "([^"]+)"', attrs)
        t = re.search(r'transcript_id "([^"]+)"', attrs)
        gt = re.search(r'gene_type "([^"]+)"', attrs)
        if not (g and t) or t.group(1) in seen:
            continue
        seen.add(t.group(1))
        print(f"{t.group(1)}\t{g.group(1)}\t{gt.group(1) if gt else 'NA'}")
PY
echo "tx2gene transcripts: $(wc -l < reference/annotation/tx2gene.tsv)"
echo "tx2gene genes: $(cut -f2 reference/annotation/tx2gene.tsv | sort -u | wc -l)"

echo "### $(date) STEP 4 kallisto index"
if [ -s kallisto/gencode_v50.idx ]; then
  echo "index exists"
else
  /usr/bin/time -v kallisto index -i kallisto/gencode_v50.idx -k 31 "$REF/gencode.v50.transcripts.fa.gz" 2>&1 | tail -15
fi
ls -la kallisto/gencode_v50.idx

echo "### $(date) STEP 5 featureCounts (samples 13, 15)"
for s in SRR32032813 SRR32032815; do
  bam=aligned/${s}/${s}_Aligned.sortedByCoord.out.bam
  echo "--- START $s $(date)"
  /usr/bin/time -f "ELAPSED %E  MAXRSS %MkB" featureCounts -T 4 -p --countReadPairs -s 2 \
      -t exon -g gene_id -a "$EXON" \
      -o "counts/fc_${s}_reverse.txt" "$bam" 2>&1 | tail -18
  echo "--- DONE $s $(date)"
done

echo "ALL_FAST_DONE $(date)"
