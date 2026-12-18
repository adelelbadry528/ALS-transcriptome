#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
for i in $(seq 1 80); do
  grep -q 'FC_DONE' logs/15_featurecounts.log && break
  pgrep -f '15_featurecounts_fast.sh' > /dev/null || break
  sleep 20
done
echo "================ featureCounts log ================"
cat logs/15_featurecounts.log
echo "================ counts ================"
ls -la counts/
echo
echo "================ concordance: SRR32032813 ================"
/home/adel/miniconda3/envs/EGCB/bin/python scripts/08_compare_fc_star.py SRR32032813 counts/fc_SRR32032813_reverse.txt
