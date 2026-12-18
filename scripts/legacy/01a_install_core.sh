#!/usr/bin/env bash
# Phase 1a: core tools (fast install)
set -uo pipefail
source /home/adel/miniconda3/etc/profile.d/conda.sh
conda activate EGCB
echo "=== START $(date) ==="
conda install -y --override-channels -c conda-forge -c bioconda \
  salmon subread 2>&1
echo "=== EXIT=$? $(date) ==="
echo "--- versions ---"
salmon --version 2>&1 | head -2
featureCounts -v 2>&1 | head -3
