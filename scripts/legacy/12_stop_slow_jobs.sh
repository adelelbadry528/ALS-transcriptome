#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1

echo "--- before ---"
pgrep -af 'featureCounts|10_build_kallisto|gencode.v50.annotation' | cut -c1-110

pkill -f 'scripts/07_featurecounts.sh'   2>/dev/null
pkill -f 'featureCounts -T 4'            2>/dev/null
pkill -f 'scripts/10_build_kallisto_index.sh' 2>/dev/null
pkill -f 'python - reference/annotation/gencode.v50.annotation.gtf' 2>/dev/null
sleep 3

echo "--- after ---"
pgrep -af 'featureCounts|10_build_kallisto|gencode.v50.annotation' | cut -c1-110 || echo "(all stopped)"

echo "--- /mnt/d speed without contention (1GB) ---"
dd if=reference/annotation/gencode.v50.annotation.gtf of=/dev/null bs=1M count=1024 2>&1 | tail -1
