#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
nohup setsid bash scripts/07_featurecounts.sh > logs/07_featurecounts.log 2>&1 < /dev/null &
echo "launched pid $!"
sleep 3
pgrep -af featureCounts | head -3
