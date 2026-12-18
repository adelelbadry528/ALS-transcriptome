#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
/home/adel/miniconda3/envs/EGCB/bin/python - <<'PY'
import os, re
os.chdir("/mnt/d/ALS_transcriptome_project/qc/raw_multiqc/multiqc_data")

print("### multiqc_general_stats.txt (header + first 2 rows)")
with open("multiqc_general_stats.txt") as fh:
    lines = fh.read().splitlines()
print(lines[0])
for l in lines[1:3]: print(l)

print("\n### Adapter content — max % across read positions")
with open("fastqc_adapter_content_plot.txt") as fh:
    rows = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
header = rows[0]
adapters = [h.split(" - ")[1] if " - " in h else h for h in header[1:]]
print("adapters detected:", adapters)
print(f"{'sample':<18}" + "".join(f"{a[:18]:>20}" for a in adapters))
for r in rows[1:]:
    vals = []
    for cell in r[1:]:
        nums = [float(x) for x in re.findall(r"\([0-9.]+, ([0-9.eE+-]+)\)", cell)]
        vals.append(max(nums)*100 if nums else 0.0)
    print(f"{r[0]:<18}" + "".join(f"{v:>20.2f}" for v in vals))

print("\n### Per-sample summary (GC, dup, avg qual)")
def load(fn, parser):
    out = {}
    with open(fn) as fh:
        for l in fh:
            p = l.rstrip("\n").split("\t")
            if len(p) > 1 and not p[0].lower().startswith("sample"):
                out[p[0]] = parser(p[1:])
    return out

def nums(cells):
    return [(float(a), float(b)) for c, b in
            [(m.group(1), m.group(2)) for cell in cells
             for m in re.finditer(r"\(([0-9.]+), ([0-9.eE+-]+)\)", cell)]]

gc = load("fastqc_per_sequence_gc_content_plot_Percentages.txt",
          lambda c: sum(x*y for x, y in nums(c))/max(1e-9, sum(y for _, y in nums(c))))
q  = load("fastqc_per_sequence_quality_scores_plot.txt",
          lambda c: sum(x*y for x, y in nums(c))/max(1e-9, sum(y for _, y in nums(c))))
dup = load("fastqc_sequence_duplication_levels_plot.txt",
           lambda c: sum(y for _, y in nums(c)))

print(f"{'sample':<18}{'meanGC%':>9}{'meanQ':>8}{'dup%':>8}")
for s in sorted(gc):
    print(f"{s:<18}{gc[s]:>9.2f}{q.get(s,0):>8.2f}{dup.get(s,0):>8.2f}")
PY
