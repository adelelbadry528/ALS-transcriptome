#!/usr/bin/env python3
"""Build a raw-count gene matrix from STAR ReadsPerGene.out.tab files.

Uses column 4 (reverse-stranded counts, validated library strandedness).
Skips the first 4 STAR summary rows (N_unmapped, N_multimapping,
N_noFeature, N_ambiguous). Refuses to overwrite an existing output.
"""
import csv
import sys
from pathlib import Path

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("counts/STAR_gene_counts_matrix.tsv")
EXPECTED_SUMMARY = ["N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous"]
EXPECTED_GENES = 78733

if OUT.exists():
    sys.exit(f"ERROR: {OUT} already exists; refusing to overwrite")

# Sample order follows metadata.csv (8 ALS, then 4 Control)
with open("metadata.csv", newline="") as f:
    samples = [r["sample"] for r in csv.DictReader(f)]
assert len(samples) == 12, f"expected 12 samples, got {len(samples)}"

gene_ids = None
columns = {}

for s in samples:
    path = Path(f"aligned/{s}/{s}_ReadsPerGene.out.tab")
    if not path.is_file():
        sys.exit(f"ERROR: missing file {path}")

    with path.open() as f:
        rows = [line.rstrip("\n").split("\t") for line in f]

    assert all(len(r) == 4 for r in rows), f"{s}: not all rows have 4 columns"
    assert [r[0] for r in rows[:4]] == EXPECTED_SUMMARY, f"{s}: unexpected summary rows"

    body = rows[4:]
    ids = [r[0] for r in body]
    assert len(ids) == EXPECTED_GENES, f"{s}: {len(ids)} genes, expected {EXPECTED_GENES}"

    if gene_ids is None:
        gene_ids = ids
    elif ids != gene_ids:
        sys.exit(f"ERROR: {s} gene IDs/order differ from the first sample")

    columns[s] = [int(r[3]) for r in body]  # column 4 = reverse-stranded
    print(f"read {s}: {len(ids)} genes, column-4 sum = {sum(columns[s]):,}")

with OUT.open("w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["gene_id"] + samples)
    for i, g in enumerate(gene_ids):
        w.writerow([g] + [columns[s][i] for s in samples])

print(f"\nWrote {OUT}: {len(gene_ids)} genes x {len(samples)} samples")
