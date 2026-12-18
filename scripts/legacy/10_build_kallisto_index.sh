#!/usr/bin/env bash
# Phase C-1: tx2gene table + kallisto index (GENCODE v50)
set -uo pipefail
source /home/adel/miniconda3/etc/profile.d/conda.sh
conda activate EGCB
cd /mnt/d/ALS_transcriptome_project || exit 1

GTF=reference/annotation/gencode.v50.annotation.gtf
TXFA=reference/transcriptome/gencode.v50.transcripts.fa.gz
IDX=kallisto/gencode_v50.idx

mkdir -p kallisto logs reference/annotation

# --- 1. tx2gene (transcript_id -> gene_id), transcript-level records only
echo "### $(date) building tx2gene"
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
        if not (g and t):
            continue
        key = t.group(1)
        if key in seen:
            continue
        seen.add(key)
        print(f"{t.group(1)}\t{g.group(1)}\t{gt.group(1) if gt else 'NA'}")
PY
echo "tx2gene rows: $(wc -l < reference/annotation/tx2gene.tsv)"

# --- 2. kallisto index
if [ -s "$IDX" ]; then
  echo "index already exists: $(du -h "$IDX")"
else
  echo "### $(date) building index"
  /usr/bin/time -v kallisto index -i "$IDX" -k 31 "$TXFA" 2>&1 | tail -20
fi

echo "### $(date) index status"
ls -la "$IDX"
echo "INDEX_DONE $(date)"
