#!/usr/bin/env bash
# STAR genome index. Settings reduce memory use (about 10 GB RAM limit);
# the GENCODE v50 GTF is supplied at the mapping step (--sjdbGTFfile).
set -euo pipefail
mkdir -p star_index
STAR --runMode genomeGenerate --genomeDir star_index \
     --genomeFastaFiles reference/genome/GRCh38.primary_assembly.genome.fa \
     --genomeSAindexNbases 10 --genomeSAsparseD 3 \
     --limitGenomeGenerateRAM 10000000000 --runThreadN 2
