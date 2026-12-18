#!/usr/bin/env bash
# Wait for the featureCounts job to finish, then show log tail and outputs.
for i in $(seq 1 110); do
  pgrep -f 07_featurecounts > /dev/null || break
  sleep 15
done
tail -n 40 /mnt/d/ALS_transcriptome_project/logs/07_featurecounts.log
echo '--- counts dir ---'
ls -la /mnt/d/ALS_transcriptome_project/counts/
