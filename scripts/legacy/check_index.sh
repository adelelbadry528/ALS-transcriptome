#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
echo "--- kallisto index process ---"
P=$(pgrep -x kallisto | head -1)
echo "pid=$P"
ps -o pid,etime,time,%cpu,%mem,stat -p "$P"
sleep 30
ps -o pid,etime,time,%cpu,%mem,stat -p "$P"
echo
echo "--- index file size ---"
ls -la kallisto/gencode_v50.idx
echo
echo "--- reference composition (ext4) ---"
echo -n "transcripts in FASTA: "; zcat /home/adel/als_ref/gencode.v50.transcripts.fa.gz | grep -c '^>'
echo -n "gene feature lines in GTF: "; awk -F'\t' '$3=="gene"' /home/adel/als_ref/gencode.v50.annotation.gtf | wc -l
echo -n "transcript feature lines in GTF: "; awk -F'\t' '$3=="transcript"' /home/adel/als_ref/gencode.v50.annotation.gtf | wc -l
echo -n "unique gene_id: "; cut -f2 reference/annotation/tx2gene.tsv | sort -u | wc -l
echo
echo "--- CPU load ---"
uptime
