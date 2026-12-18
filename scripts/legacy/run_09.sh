#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
nohup setsid bash scripts/09_download_transcriptome.sh > logs/09_download.log 2>&1 < /dev/null &
echo "launched pid $!"
sleep 2
tail -n 5 logs/09_download.log 2>/dev/null
