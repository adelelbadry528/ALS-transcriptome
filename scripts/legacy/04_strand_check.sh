#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
f=aligned/SRR32032813/SRR32032813_ReadsPerGene.out.tab
echo "--- head ---"; head -6 "$f"
echo "--- rows where col2!=col3 or col3!=col4 ---"
awk '$1!~/^N_/ && ($2!=$3 || $3!=$4){c++} END{print c+0}' "$f"
echo "--- first 5 genes with >1000 counts ---"
awk '$1!~/^N_/ && $2>1000{print; n++} n==5{exit}' "$f"
echo "--- totals (unstranded, fwd, rev) ---"
awk '$1!~/^N_/{a+=$2;b+=$3;c+=$4} END{print a,b,c}' "$f"
echo "--- same check on a control (SRR32032821) ---"
g=aligned/SRR32032821/SRR32032821_ReadsPerGene.out.tab
awk '$1!~/^N_/ && ($2!=$3 || $3!=$4){c++} END{print "differing rows:", c+0}' "$g"
awk '$1!~/^N_/{a+=$2;b+=$3;c+=$4} END{print a,b,c}' "$g"
echo "--- STAR version + quantMode used per sample ---"
for d in aligned/SRR*; do
  s=$(basename "$d")
  q=$(grep -o 'quantMode [A-Za-z]*' "$d/${s}_Log.out" 2>/dev/null | head -1)
  echo "$s : ${q:-NO_QUANTMODE}"
done
