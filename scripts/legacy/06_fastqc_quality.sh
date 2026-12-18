#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
/home/adel/miniconda3/envs/EGCB/bin/python - <<'PY'
import os, re
d = "/mnt/d/ALS_transcriptome_project/qc/raw_multiqc/multiqc_data"
os.chdir(d)

def pairs(cells):
    out = []
    for c in cells:
        for m in re.finditer(r"\((-?[0-9.]+), ([0-9.eE+-]+)\)", c):
            out.append((float(m.group(1)), float(m.group(2))))
    return out

def wmean(v):
    tot = sum(y for _, y in v)
    return sum(x*y for x, y in v)/tot if tot else 0.0

def load(fn, fnc=wmean):
    out = {}
    with open(fn) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) > 1 and p[0] and not p[0].lower().startswith("sample"):
                out[p[0]] = fnc(pairs(p[1:]))
    return out

q  = load("fastqc_per_sequence_quality_scores_plot.txt")
gc = load("fastqc_per_sequence_gc_content_plot_Percentages.txt")

stats = {}
with open("multiqc_general_stats.txt") as fh:
    rows = [r for r in fh.read().splitlines() if r.strip()]
hdr = rows[0].split("\t")
idx = {h: i for i, h in enumerate(hdr)}
for r in rows[1:]:
    p = r.split("\t")
    stats[p[0]] = (float(p[idx["fastqc-total_sequences"]]),
                   float(p[idx["fastqc-percent_duplicates"]]))

print(f"{'file':<18}{'reads_M':>9}{'meanQ':>7}{'GC%':>7}{'dup%':>7}")
for s in sorted(q):
    n, du = stats.get(s, (0, 0))
    print(f"{s:<18}{n:>9.1f}{q[s]:>7.1f}{gc.get(s,0):>7.1f}{du:>7.1f}")
PY
