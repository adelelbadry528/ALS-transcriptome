#!/usr/bin/env bash
# Combine STAR ReadsPerGene column 4 (reverse-stranded) into one matrix.
set -euo pipefail
mkdir -p counts
python scripts/build_star_matrix.py counts/STAR_gene_counts_matrix.tsv
