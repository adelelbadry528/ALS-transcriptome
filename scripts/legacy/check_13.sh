#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
echo "--- job alive? ---"
pgrep -af '13_fast_setup|kallisto index|featureCounts' | cut -c1-140
echo
echo "--- tail log ---"
tail -n 12 logs/13_fast_setup.log
echo
echo "--- index file ---"
ls -la kallisto/ 2>/dev/null
echo
echo "--- process stats ---"
for p in $(pgrep -f 'kallisto index'); do ps -o pid,etime,time,%cpu,%mem,stat,rss -p $p; done
echo
echo "--- memory ---"
free -g | head -2
