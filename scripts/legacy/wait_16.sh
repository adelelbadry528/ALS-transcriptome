#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
for i in $(seq 1 90); do
  grep -q 'FC_DONE' logs/16_featurecounts.log && break
  pgrep -f '16_featurecounts_local.sh' > /dev/null || break
  sleep 20
done
echo "================ log ================"
cat logs/16_featurecounts.log
echo
echo "================ counts ================"
ls -la counts/
echo
echo "================ concordance: SRR32032813 vs STAR col4 ================"
if [ -s counts/fc_SRR32032813_reverse.txt ]; then
  /home/adel/miniconda3/envs/EGCB/bin/python scripts/08_compare_fc_star.py SRR32032813 counts/fc_SRR32032813_reverse.txt
else
  echo "output not ready"
fi
