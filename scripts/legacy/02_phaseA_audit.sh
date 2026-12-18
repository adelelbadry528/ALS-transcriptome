#!/usr/bin/env bash
cd /mnt/d/ALS_transcriptome_project || exit 1
SB=/home/adel/miniconda3/envs/EGCB/bin/samtools

echo "########## GSE287256 series matrix (raw) ##########"
zcat GSE287256_series_matrix.txt.gz
echo
echo "########## FULL QC TABLE ##########"
printf "sample\tinput\tuniq_n\tuniq_pct\tmulti_n\tmulti_pct\ttoomany_pct\tunmap_short_pct\tunmap_other_pct\tmismatch_pct\tchimeric_pct\tannot_splices_pct\tbam_ok\tbai\tSortedByCoord\n"
for f in aligned/SRR*/SRR*_Log.final.out; do
  s=$(basename "$f" | cut -d_ -f1)
  d=$(dirname "$f")
  get(){ grep -m1 "^$1" "$f" | sed 's/^[^|]*|//' | tr -d ' \t'; }
  inp=$(get "Number of input reads")
  un=$(get "Uniquely mapped reads number")
  up=$(get "Uniquely mapped reads %")
  mn=$(get "Number of reads mapped to multiple loci")
  mp=$(get "% of reads mapped to multiple loci")
  tp=$(get "% of reads mapped to too many loci")
  us=$(get "% of reads unmapped: too short")
  uo=$(get "% of reads unmapped: other")
  mm=$(get "Mismatch rate per base, %")
  ch=$(get "% of chimeric reads")
  an=$(awk -F'|' '/Number of splices: Total/{t=$2} /Annotated \(sjdb\)/{a=$2} END{if(t>0) printf "%.2f", 100*a/t; else print "NA"}' "$f")
  bam="$d/${s}_Aligned.sortedByCoord.out.bam"
  if [ -f "$bam" ]; then
    $SB quickcheck "$bam" 2>/dev/null && ok=OK || ok=FAIL
    so=$($SB view -H "$bam" 2>/dev/null | grep -m1 '^@HD' | grep -q 'SO:coordinate' && echo yes || echo NO)
  else ok=MISSING; so=NA; fi
  bai=$([ -f "${bam}.bai" ] && echo yes || echo NO)
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
    "$s" "$inp" "$un" "$up" "$mn" "$mp" "$tp" "$us" "$uo" "$mm" "$ch" "$an" "$ok" "$bai" "$so"
done | column -t -s$'\t'

echo
echo "########## ReadsPerGene: completeness + strandedness signal ##########"
printf "sample\tfile\tlines\tunstranded_sum\tforward_sum\treverse_sum\treverse/unstranded\n"
for f in aligned/SRR*/SRR*_ReadsPerGene.out.tab; do
  s=$(basename "$f" | cut -d_ -f1)
  awk -v s="$s" -v f="$(basename "$f")" '
    $1=="N_unmapped"{next}
    {l++; u+=$2; fw+=$3; rv+=$4}
    END{printf "%s\t%s\t%d\t%d\t%d\t%d\t%.3f\n", s, f, l, u, fw, rv, (u>0? rv/u : 0)}' "$f"
done | column -t -s$'\t'
echo "(sample missing from list above = no ReadsPerGene file)"

echo
echo "########## Kallisto reference inputs present? ##########"
ls -la reference/transcriptome 2>/dev/null || echo "NO reference/transcriptome directory"
ls reference/genome reference/annotation | sed 's/^/  /'
echo
echo "########## QC report timestamps vs FASTQ ##########"
stat -c '%y  %n' qc/raw_multiqc/multiqc_report.html 2>/dev/null
ls -la --time-style=long-iso fastq/*.gz | awk '{print $6, $7, $8}' | sort | head -2
ls -la --time-style=long-iso fastq/*.gz | awk '{print $6, $7, $8}' | sort | tail -2
echo
echo "########## Disk ##########"; df -h /mnt/d | tail -1
