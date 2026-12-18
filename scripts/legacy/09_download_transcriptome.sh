#!/usr/bin/env bash
set -uo pipefail
cd /mnt/d/ALS_transcriptome_project || exit 1
mkdir -p reference/transcriptome kallisto logs
cd reference/transcriptome

URL=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.transcripts.fa.gz

echo "### $(date) HEAD check"
curl -sIL "$URL" | grep -Ei 'HTTP/|content-length' | tail -4

if [ -s gencode.v50.transcripts.fa.gz ]; then
  echo "already present: $(du -h gencode.v50.transcripts.fa.gz)"
else
  echo "### $(date) downloading"
  wget -c -q --show-progress -O gencode.v50.transcripts.fa.gz.part "$URL" \
    && mv gencode.v50.transcripts.fa.gz.part gencode.v50.transcripts.fa.gz
fi

echo "### $(date) verify gzip"
gzip -t gencode.v50.transcripts.fa.gz && echo "gzip OK"
ls -la
echo "DOWNLOAD_DONE $(date)"
