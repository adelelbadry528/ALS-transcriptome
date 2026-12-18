#!/usr/bin/env bash
# GRCh38 primary assembly + GENCODE v50 annotation; transcript FASTA and tx2gene.
set -euo pipefail
G=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50
mkdir -p reference/genome reference/annotation kallisto/reference kallisto/tx2gene
wget -c -q -O reference/genome/GRCh38.primary_assembly.genome.fa.gz $G/GRCh38.primary_assembly.genome.fa.gz
wget -c -q -O reference/annotation/gencode.v50.annotation.gtf.gz   $G/gencode.v50.annotation.gtf.gz
gunzip -kf reference/genome/GRCh38.primary_assembly.genome.fa.gz
gunzip -kf reference/annotation/gencode.v50.annotation.gtf.gz

# Transcript sequences from the same genome + GTF (644,292 transcripts)
gffread -w kallisto/reference/gencode.v50.transcripts.fa \
        -g reference/genome/GRCh38.primary_assembly.genome.fa \
        reference/annotation/gencode.v50.annotation.gtf

# tx2gene: transcript_id, gene_id, gene_name
awk -F'\t' 'BEGIN{OFS="\t"; print "transcript_id","gene_id","gene_name"}
  $3=="transcript"{
    match($9,/transcript_id "[^"]+"/); t=substr($9,RSTART+15,RLENGTH-16)
    match($9,/gene_id "[^"]+"/);       g=substr($9,RSTART+9, RLENGTH-10)
    match($9,/gene_name "[^"]+"/);     n=substr($9,RSTART+11,RLENGTH-12)
    print t,g,n }' reference/annotation/gencode.v50.annotation.gtf \
  > kallisto/tx2gene/gencode.v50.tx2gene.tsv
