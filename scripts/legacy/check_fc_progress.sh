#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
P=$(pgrep -x featureCounts | head -1)
echo "featureCounts pid=$P"
ps -o pid,etime,time,%cpu,stat -p "$P"
echo "--- io ---"; grep -E 'read_bytes|rchar' /proc/$P/io
sleep 30
ps -o pid,etime,time,%cpu,stat -p "$P"
echo "--- io after 30s ---"; grep -E 'read_bytes|rchar' /proc/$P/io
echo
echo "--- open files (working on?) ---"
ls -l /proc/$P/fd 2>/dev/null | grep -E 'gtf|bam' | sed 's/.*-> //'
echo
echo "--- python tx2gene progress ---"
echo "lines: $(wc -l < reference/annotation/tx2gene.tsv)  size: $(stat -c%s reference/annotation/tx2gene.tsv)"
ps -o pid,etime,time,%cpu,stat -p "$(pgrep -f 'python - reference' | head -1)" 2>/dev/null
