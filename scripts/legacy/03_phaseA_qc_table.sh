#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1

echo "########## A. STAR mapping QC (all 12) ##########"
printf "%-13s %9s %8s %7s %7s %6s %7s %7s %6s %5s %6s\n" \
       SAMPLE INPUT_M uniq% multi% tooMany% short% other% mismatch% annot% chimer%
for f in aligned/SRR*/SRR*_Log.final.out; do
  s=$(basename "$f" | cut -d_ -f1)
  v(){ grep -m1 "$1" "$f" | sed 's/^[^|]*|//' | tr -d ' ' ; }
  inp=$(v "Number of input reads"); inp=$((inp/1000000))
  up=$(v "Uniquely mapped reads %")
  mp=$(v "% of reads mapped to multiple loci")
  tp=$(v "% of reads mapped to too many loci")
  us=$(v "% of reads unmapped: too short")
  uo=$(v "% of reads unmapped: other")
  mm=$(v "Mismatch rate per base, %")
  ch=$(v "% of chimeric reads")
  an=$(awk -F'|' '/Number of splices: Total/{gsub(/ /,"");t=$2} /Annotated \(sjdb\)/{gsub(/ /,"");a=$2} END{if(t>0) printf "%.2f", 100*a/t; else print "NA"}' "$f")
  printf "%-13s %9s %8s %7s %7s %6s %7s %7s %6s %5s %6s\n" \
         "$s" "$inp" "$up" "$mp" "$tp" "$us" "$uo" "$mm" "$an" "$ch"
done

echo
echo "########## B. Strandedness diagnostic (STAR GeneCounts col3 vs col4) ##########"
printf "%-13s %6s %8s %8s %10s %10s %10s %10s\n" \
       SAMPLE ROWS fwd+only rev+only fwd_reads rev_reads top100_fwd top100_rev
for f in aligned/SRR*/SRR*_ReadsPerGene.out.tab; do
  s=$(basename "$f" | cut -d_ -f1)
  awk -v s="$s" '
    $1 ~ /^N_/ {next}
    {n++; if($3>0 && $4==0){fo++; fr+=$3} if($4>0 && $3==0){ro++; rr+=$4}
     if($3>0) a[n]=$3; if($4>0) b[n]=$4}
    END{
      printf "%-13s %6d %8d %8d %10d %10d", s, n, fo, ro, fr, rr
      print ""
    }' "$f"
done

echo
echo "########## C. Metadata verification (SRA + GEO vs metadata.csv) ##########"
/home/adel/miniconda3/envs/EGCB/bin/python - <<'PY'
import csv, gzip, re, os
os.chdir("/mnt/d/ALS_transcriptome_project")
geo = {}
title = None
with gzip.open("GSE287256_series_matrix.txt.gz", "rt") as fh:
    lines = fh.read().splitlines()
acc = [l.split("\t")[1:] for l in lines if l.startswith("!Sample_geo_accession")]
ttl = [l.split("\t")[1:] for l in lines if l.startswith("!Sample_title")]
if acc and ttl:
    for a, t in zip(acc[0], ttl[0]):
        geo[a.strip('"')] = t.strip('"')

meta = {}
with open("metadata.csv") as fh:
    for r in csv.DictReader(fh):
        meta[r["sample"]] = r["condition"]

rows = []
with open("SraRunTable.csv", newline="") as fh:
    for r in csv.DictReader(fh):
        srr = r["Run"]; gsm = r["Library Name"]
        t = geo.get(gsm, "?")
        geocond = "ALS" if "ALS" in t else ("Control" if "control" in t.lower() else "?")
        rows.append((srr, gsm, r["Sample Name"], r["LibraryLayout"], r["LibrarySelection"],
                     r["tissue"], t, geocond, meta.get(srr, "MISSING")))

print(f"{'SRR':<13}{'GSM':<12}{'layout':<8}{'sel':<6}{'GEO title':<34}{'GEO':<8}{'csv':<8}{'match'}")
ok = True
for srr, gsm, samp, lay, sel, tis, t, g, m in sorted(rows):
    flag = "OK" if g == m else "MISMATCH"
    if g != m: ok = False
    print(f"{srr:<13}{gsm:<12}{lay:<8}{sel:<6}{t:<34}{g:<8}{m:<8}{flag}")
print("\nSUMMARY: 12 runs,", sum(1 for r in rows if r[7]=="ALS"), "ALS /",
      sum(1 for r in rows if r[7]=="Control"), "Control ; groups match metadata.csv:", ok)
print("Library prep: NEBNext Ultra II Directional RNA Library Prep Kit (stranded) | polyA RNA | cervical spinal cord")
PY
