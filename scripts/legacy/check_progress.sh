#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
echo "--- jobs ---"
pgrep -af 'featureCounts|kallisto|10_build|python' | cut -c1-140
echo
echo "--- kallisto index log ---"
cat logs/10_kallisto_index.log
echo
echo "--- tx2gene size now ---"
wc -l < reference/annotation/tx2gene.tsv 2>/dev/null
ls -la reference/annotation/tx2gene.tsv
echo
echo "--- featureCounts log ---"
cat logs/07_featurecounts.log
echo
echo "--- counts dir ---"
ls -la counts/
echo
echo "--- disk read speed on /mnt/d (500MB sequential) ---"
dd if=reference/annotation/gencode.v50.annotation.gtf of=/dev/null bs=1M count=500 2>&1 | tail -1
echo
echo "--- elapsed since start ---"
ps -o etime= -p "$(pgrep -f 'featureCounts' | head -1)" 2>/dev/null
