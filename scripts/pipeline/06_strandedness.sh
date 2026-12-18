#!/usr/bin/env bash
# Library strandedness with RSeQC. Result here: "1+-,1-+,2++,2--" dominates
# (reverse-stranded, dUTP), so STAR ReadsPerGene column 4 and kallisto --rf-stranded are used.
set -euo pipefail
mkdir -p qc/strandedness
[ -s reference/annotation/gencode.v50.annotation.bed12 ] || {
  gtfToGenePred reference/annotation/gencode.v50.annotation.gtf reference/annotation/gencode.v50.annotation.genePred
  genePredToBed reference/annotation/gencode.v50.annotation.genePred reference/annotation/gencode.v50.annotation.bed12; }
for s in $(tail -n +2 metadata.csv | cut -d, -f1); do
  infer_experiment.py -r reference/annotation/gencode.v50.annotation.bed12 \
    -i aligned/$s/${s}_Aligned.sortedByCoord.out.bam > qc/strandedness/${s}_infer_experiment.txt
done
