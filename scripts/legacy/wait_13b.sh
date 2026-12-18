#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
for i in $(seq 1 120); do
  grep -q 'ALL_FAST_DONE' logs/13_fast_setup.log && break
  pgrep -f '13_fast_setup.sh' > /dev/null || break
  if [ $((i % 6)) -eq 0 ]; then
    echo "--- $(date +%H:%M:%S) ---"
    grep -E '^###|^--- |ELAPSED|status|ALL_FAST_DONE' logs/13_fast_setup.log | tail -5
    pgrep -af 'kallisto index|featureCounts' | head -2 | cut -c1-100
  fi
  sleep 30
done
echo "================ FINAL ================"
tail -n 45 logs/13_fast_setup.log
echo "================ counts ================"
ls -la counts/
