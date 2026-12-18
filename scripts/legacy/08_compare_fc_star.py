#!/usr/bin/env python
"""Compare featureCounts output (from STAR BAM) with STAR ReadsPerGene column 4."""
import sys, os

def read_star(path, col=4):
    d = {}
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[0].startswith("N_"):
                continue
            d[p[0]] = int(p[col - 1])
    return d

def read_fc(path):
    d = {}
    with open(path) as fh:
        for i, line in enumerate(fh):
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if p[0] == "Geneid":
                continue
            d[p[0]] = int(p[6])
    return d

def ranks(v):
    order = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1
        for k in range(i, j + 1):
            r[order[k]] = avg
        i = j + 1
    return r

def pearson(a, b):
    n = len(a)
    ma = sum(a) / n
    mb = sum(b) / n
    sa = sum((x - ma) ** 2 for x in a) ** 0.5
    sb = sum((x - mb) ** 2 for x in b) ** 0.5
    if sa == 0 or sb == 0:
        return 0.0
    return sum((x - ma) * (y - mb) for x, y in zip(a, b)) / (sa * sb)

def main(sample, fcfile):
    star = read_star(f"aligned/{sample}/{sample}_ReadsPerGene.out.tab", 4)
    fc = read_fc(fcfile)

    shared = sorted(set(star) & set(fc))
    print(f"sample: {sample}")
    print(f"  genes STAR={len(star)}  featureCounts={len(fc)}  shared={len(shared)}")
    print(f"  STAR-only={len(set(star)-set(fc))}  FC-only={len(set(fc)-set(star))}")
    print(f"  library size STAR(col4) = {sum(star.values()):,}")
    print(f"  library size featureCounts = {sum(fc.values()):,}")
    print(f"  ratio FC/STAR = {sum(fc[g] for g in shared)/max(1,sum(star[g] for g in shared)):.4f}")

    a = [star[g] for g in shared]
    b = [fc[g] for g in shared]
    print(f"  Spearman (all shared)        = {pearson(ranks(a), ranks(b)):.5f}")

    nz = [g for g in shared if star[g] > 0 or fc[g] > 0]
    a2 = [star[g] for g in nz]
    b2 = [fc[g] for g in nz]
    print(f"  Spearman (expressed either)  = {pearson(ranks(a2), ranks(b2)):.5f}")
    print(f"  genes expressed in either    = {len(nz)}")

    # top-1000 agreement
    top_star = set(sorted(shared, key=lambda g: -star[g])[:1000])
    top_fc = set(sorted(shared, key=lambda g: -fc[g])[:1000])
    print(f"  top-1000 overlap             = {len(top_star & top_fc)}/1000")

    # concordance of zero calls
    zz = sum(1 for g in shared if star[g] == 0 and fc[g] == 0)
    z1 = sum(1 for g in shared if star[g] > 0 and fc[g] == 0)
    z2 = sum(1 for g in shared if star[g] == 0 and fc[g] > 0)
    print(f"  both zero={zz}  STAR>0&FC=0={z1}  STAR=0&FC>0={z2}")

    # correlation restricted to genes with >=10 in both
    hi = [g for g in shared if star[g] >= 10 and fc[g] >= 10]
    print(f"  genes >=10 in both           = {len(hi)}")
    print(f"  Spearman (>=10 both)         = "
          f"{pearson(ranks([star[g] for g in hi]), ranks([fc[g] for g in hi])):.5f}")

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
