#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
nohup setsid bash scripts/10_build_kallisto_index.sh > logs/10_kallisto_index.log 2>&1 < /dev/null &
echo "launched pid $!"
sleep 5
tail -n 10 logs/10_kallisto_index.log 2>/dev/null
