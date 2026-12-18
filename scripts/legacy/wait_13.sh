#!/usr/bin/env bash
# Wait for the fast-setup job, showing progress periodically.
cd /mnt/d/ALS_transcriptome_project || exit 1
for i in $(seq 1 80); do
  pgrep -f '13_fast_setup.sh' > /dev/null || break
  if [ $((i % 4)) -eq 0 ]; then
    echo "--- $(date +%H:%M:%S) ---"
    grep -E '^###|^--- |tx2gene|ELAPSED|ALL_FAST_DONE' logs/13_fast_setup.log | tail -6
  fi
  sleep 30
done
echo "================ FINAL LOG ================"
cat logs/13_fast_setup.log
echo "================ counts ================"
ls -la counts/
