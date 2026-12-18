#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
B=$(pgrep -f 'featureCounts -T 4' | head -1)
echo "pid=$B"
if [ -n "$B" ]; then
  echo "--- sample 1 ---"
  ps -o pid,etime,time,%cpu,%mem,stat -p "$B"
  sleep 20
  echo "--- sample 2 (after 20s) ---"
  ps -o pid,etime,time,%cpu,%mem,stat -p "$B"
  echo "--- io counters ---"
  cat /proc/$B/io 2>/dev/null | head -6
fi
echo
echo "--- python tx2gene ---"
P=$(pgrep -f 'python - reference/annotation' | head -1)
ps -o pid,etime,time,%cpu,stat -p "$P" 2>/dev/null
echo "tx2gene lines: $(wc -l < reference/annotation/tx2gene.tsv)"
echo
echo "--- kallisto index log ---"
cat logs/10_kallisto_index.log
echo
echo "--- memory / io wait ---"
vmstat 1 3
