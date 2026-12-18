#!/usr/bin/env bash
# Download the 24 FASTQ files (12 paired-end samples, PRJNA1211982) from ENA.
set -euo pipefail
mkdir -p fastq
while read -r url; do
  [ -z "$url" ] && continue
  f="fastq/$(basename "$url")"
  [ -s "$f" ] && { echo "present: $f"; continue; }
  wget -c -q --show-progress -O "$f.part" "$url" && mv "$f.part" "$f"
  gzip -t "$f"
done < scripts/pipeline/fastq_links.txt
