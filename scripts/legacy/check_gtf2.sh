#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
G=reference/annotation/gencode.v50.annotation.gtf
echo "--- file type ---"
file "$G"
echo "--- first 5 lines (truncated) ---"
head -5 "$G" | cut -c1-160
echo "--- line 100000 (truncated) ---"
sed -n '100000p' "$G" | cut -c1-160
echo "--- does it contain \ttranscript\t ? (first 200k lines) ---"
head -200000 "$G" | grep -c $'\ttranscript\t'
echo "--- CRLF? (count \\r in first 5 lines) ---"
head -5 "$G" | grep -c $'\r'
echo "--- index build log ---"
tail -n 5 logs/10_kallisto_index.log
echo "--- jobs ---"
pgrep -af 'featureCounts|kallisto' | cut -c1-120
