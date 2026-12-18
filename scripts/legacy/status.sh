#!/usr/bin/env bash
# Project status dashboard — run any time, read-only.
P=/mnt/d/ALS_transcriptome_project
cd "$P" 2>/dev/null || { echo "project dir not found"; exit 1; }

echo "================ $(date) ================"
echo
echo "--- Running jobs ---"
if pgrep -af 'featureCounts|kallisto|STAR|wget' | grep -v pgrep > /tmp/_jobs.txt; then
  sed 's/ -[a-zA-Z-]* [^ ]*//g' /tmp/_jobs.txt | cut -c1-150
else
  echo "(nothing running)"
fi

echo
echo "--- featureCounts log (last 8) ---"
tail -n 8 logs/07_featurecounts.log 2>/dev/null || echo "(no log)"

echo
echo "--- counts/ ---"
ls -la counts/ 2>/dev/null | tail -5

echo
echo "--- Kallisto ---"
echo -n "index: "; ls -la kallisto/gencode_v50.idx 2>/dev/null | awk '{print $5" bytes  "$6" "$7" "$8}' || echo "not built yet"
echo -n "samples quantified: "; ls -d kallisto/quant/*/ 2>/dev/null | wc -l; echo " / 12"
ls -d kallisto/quant/*/ 2>/dev/null | xargs -n1 basename 2>/dev/null | tr '\n' ' '; echo

echo
echo "--- Transcriptome download ---"
tail -n 2 logs/09_download.log 2>/dev/null || echo "(no log)"
ls -la reference/transcriptome/ 2>/dev/null | tail -3

echo
echo "--- Machine ---"
uptime
free -g | head -2
df -h /mnt/d | tail -1
