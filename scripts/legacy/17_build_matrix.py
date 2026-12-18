#!/usr/bin/env python
"""Build the STAR-branch gene count matrix: STAR GeneCounts col4 for 11 samples,
featureCounts (reverse, from the same BAM) for SRR32032815."""
import csv, os, sys

PROJ = "/mnt/d/ALS_transcriptome_project"
os.chdir(PROJ)

# sample order from metadata.csv
samples, cond = [], {}
with open("metadata.csv") as fh:
    for r in csv.DictReader(fh):
        samples.append(r["sample"])
        cond[r["sample"]] = r["condition"]

GENES = None
counts = {}
provenance = {}

for s in samples:
    star = f"aligned/{s}/{s}_ReadsPerGene.out.tab"
    fc = f"counts/fc_{s}_reverse.txt"
    col = {}
    if os.path.exists(star):
        with open(star) as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if p[0].startswith("N_"):
                    continue
                col[p[0]] = int(p[3])
        provenance[s] = "STAR ReadsPerGene col4 (reverse)"
    elif os.path.exists(fc):
        with open(fc) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                if p[0] == "Geneid":
                    continue
                col[p[0]] = int(p[6])
        provenance[s] = "featureCounts -s 2 (from STAR BAM; STAR GeneCounts missing)"
    else:
        sys.exit(f"no source for {s}")
    counts[s] = col
    if GENES is None:
        GENES = list(col.keys())
    else:
        assert list(col.keys()) == GENES, f"gene order differs in {s}"

# write matrix
out = "counts/STAR_gene_counts_matrix.tsv"
with open(out, "w") as fh:
    fh.write("gene_id\t" + "\t".join(samples) + "\n")
    for g in GENES:
        fh.write(g + "\t" + "\t".join(str(counts[s][g]) for s in samples) + "\n")

# provenance file
with open("counts/STAR_gene_counts_matrix.provenance.tsv", "w") as fh:
    fh.write("sample\tcondition\tsource\tlibrary_size\n")
    for s in samples:
        fh.write(f"{s}\t{cond[s]}\t{provenance[s]}\t{sum(counts[s].values())}\n")

print(f"matrix: {out}")
print(f"genes: {len(GENES)}   samples: {len(samples)}")
print()
print(f"{'sample':<13}{'group':<9}{'library_size':>14}{'genes>0':>10}{'genes>=10':>11}{'source'}")
for s in samples:
    v = counts[s].values()
    print(f"{s:<13}{cond[s]:<9}{sum(v):>14,}{sum(1 for x in v if x>0):>10}"
          f"{sum(1 for x in v if x>=10):>11}  {provenance[s][:40]}")
