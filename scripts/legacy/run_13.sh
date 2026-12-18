#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
nohup setsid bash scripts/13_fast_setup.sh > logs/13_fast_setup.log 2>&1 < /dev/null &
echo "launched pid $!"
sleep 8
tail -n 12 logs/13_fast_setup.log
