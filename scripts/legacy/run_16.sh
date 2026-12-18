#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
nohup setsid bash scripts/16_featurecounts_local.sh > logs/16_featurecounts.log 2>&1 < /dev/null &
echo "launched pid $!"
sleep 8
tail -n 8 logs/16_featurecounts.log
