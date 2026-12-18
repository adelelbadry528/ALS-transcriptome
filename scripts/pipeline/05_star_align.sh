#!/usr/bin/env bash
# STAR alignment + gene counting for every sample in metadata.csv.
set -euo pipefail
for s in $(tail -n +2 metadata.csv | cut -d, -f1); do
  out=aligned/$s; mkdir -p "$out"
  [ -s "$out/${s}_ReadsPerGene.out.tab" ] && { echo "done: $s"; continue; }
  STAR --genomeDir star_index \
       --sjdbGTFfile reference/annotation/gencode.v50.annotation.gtf \
       --readFilesIn fastq/${s}_1.fastq.gz fastq/${s}_2.fastq.gz \
       --readFilesCommand zcat --runThreadN 4 \
       --outFileNamePrefix "$out/${s}_" \
       --outSAMtype BAM SortedByCoordinate \
       --outSAMattributes NH HI AS nM \
       --quantMode GeneCounts
  samtools index "$out/${s}_Aligned.sortedByCoord.out.bam"
  samtools quickcheck "$out/${s}_Aligned.sortedByCoord.out.bam"
  samtools flagstat "$out/${s}_Aligned.sortedByCoord.out.bam" > "$out/${s}.flagstat.txt"
done
