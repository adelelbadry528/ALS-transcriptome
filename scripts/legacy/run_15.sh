#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
nohup setsid bash scripts/15_featurecounts_fast.sh > logs/15_featurecounts.log 2>&1 < /dev/null &
echo "launched pid $!"
sleep 6
tail -n 5 logs/15_featurecounts.log
