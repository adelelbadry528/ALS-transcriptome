#!/usr/bin/env bash
# Raw-read QC. Note: NovaSeq poly-G tails are visible; no trimming was applied
# (STAR soft-clips read ends and kallisto is robust to them).
set -euo pipefail
mkdir -p qc/raw_fastqc qc/raw_multiqc
fastqc -t 4 -o qc/raw_fastqc fastq/*.fastq.gz
multiqc -f -o qc/raw_multiqc qc/raw_fastqc
