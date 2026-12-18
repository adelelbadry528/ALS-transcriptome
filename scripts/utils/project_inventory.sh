#!/usr/bin/env bash
# Read-only inventory of the ALS RNA-seq project. Prints a map of what exists where.
# Changes nothing. Run from anywhere; output goes to stdout.
export LC_ALL=C
cd /mnt/d/ALS_transcriptome_project || exit 1

hr() { printf '\n%s\n## %s\n%s\n' "================================================================" "$1" "================================================================"; }

hr "0. Context"
date -Is; pwd; df -h . | tail -n 2

hr "1. Top level (type, size, name, modified)"
for p in * .[!.]*; do
[ -e "$p" ] || continue
t=file; [ -d "$p" ] && t=dir; [ -L "$p" ] && t=link
printf "%-5s %-7s %-42s %s\n" "$t" "$(du -sh -- "$p" 2>/dev/null | cut -f1)" "$p" "$(stat -c %y -- "$p" | cut -d. -f1)"
done

hr "2. Per top-level folder: files, subfolders, size, oldest/newest file date"
for d in */; do
d=${d%/}
nf=$(find "$d" -type f 2>/dev/null | wc -l)
nd=$(find "$d" -mindepth 1 -type d 2>/dev/null | wc -l)
sz=$(du -sh -- "$d" 2>/dev/null | cut -f1)
old=$(find "$d" -type f -printf '%TY-%Tm-%Td\n' 2>/dev/null | sort | head -n 1)
new=$(find "$d" -type f -printf '%TY-%Tm-%Td\n' 2>/dev/null | sort | tail -n 1)
printf "%-24s files=%-6s dirs=%-5s size=%-6s oldest=%s newest=%s\n" "$d" "$nf" "$nd" "$sz" "$old" "$new"
done

hr "3. File extensions per folder (top 8)"
for d in */; do
d=${d%/}
echo "--- $d"
find "$d" -type f -printf '%f\n' 2>/dev/null | awk -F. '{print (NF>1)?$NF:"(none)"}' | sort | uniq -c | sort -nr | head -n 8
done

hr "4. Full file lists of the small folders (size, date, path)"
for d in counts reports scripts results docs logs qc; do
[ -d "$d" ] || continue
echo "--- $d"
find "$d" -type f -printf '%s\t%TY-%Tm-%Td\t%p\n' 2>/dev/null | sort -t$'\t' -k3 | head -n 300
done

hr "5. Loose files in the project root: first lines"
for f in PROJECT_STATUS.md README.md retry.txt SRR_Acc_List.txt make_bed12.py; do
[ -f "$f" ] || continue
echo "--- $f ($(wc -l < "$f") lines)"
head -n 80 "$f"
done
for f in star_index.log star_index_error.log; do
[ -f "$f" ] || continue
echo "--- tail of $f"
tail -n 5 "$f"
done
ls -l GSE287256_series_matrix.txt.gz 2>/dev/null

hr "6. docs/ files: first 25 lines each"
for f in docs/*; do
[ -f "$f" ] || continue
echo "--- $f"
head -n 25 "$f"
done

hr "7. scripts/: first 3 lines of each"
for f in scripts/*; do
[ -f "$f" ] || continue
echo "--- $f"
head -n 3 "$f"
done

hr "8. kallisto/ structure"
find kallisto -maxdepth 2 | sort
echo "--- kallisto/reference"
ls -l kallisto/reference 2>/dev/null
echo "--- kallisto/quant sample folders and their files"
for d in kallisto/quant/*/; do echo "$d: $(ls "$d" | tr '\n' ' ')"; done
echo "--- kallisto/quant_test"
find kallisto/quant_test -type f -printf '%s\t%p\n' 2>/dev/null
echo "--- kallisto/logs and kallisto/qc"
ls -l kallisto/logs kallisto/qc 2>/dev/null

hr "9. aligned/ summary"
for d in aligned/*/; do echo "$d: $(ls "$d" | wc -l) files, $(du -sh "$d" | cut -f1)"; done
echo "--- files in aligned/SRR32032813"
ls -l aligned/SRR32032813
echo "--- files in aligned/SRR32032815_rerun"
ls -l aligned/SRR32032815_rerun 2>/dev/null
echo "--- non-standard items directly in aligned/"
find aligned -maxdepth 1 -type f

hr "10. fastq/ summary"
echo "fastq.gz files: $(ls fastq/*.fastq.gz 2>/dev/null | wc -l) (expect 24)"
echo "total size: $(du -sh fastq | cut -f1)"
echo "--- other files in fastq/"
find fastq -maxdepth 1 -type f ! -name '*.fastq.gz'
echo "--- missing expected FASTQ files"
for n in $(seq 32032813 32032824); do
for r in 1 2; do [ -f "fastq/SRR${n}_${r}.fastq.gz" ] || echo "MISSING fastq/SRR${n}_${r}.fastq.gz"; done
done

hr "11. reference/ and STAR index folders"
find reference -maxdepth 3 -type f -printf '%s\t%p\n' 2>/dev/null
for d in star_index star_index_gencode50 _STARtmp sra; do
[ -d "$d" ] || continue
echo "--- $d: $(ls "$d" | wc -l) items, $(du -sh "$d" | cut -f1)"
ls "$d" | head -n 25
done

hr "12. Largest 25 files in the project"
find . -type f -printf '%s\t%p\n' 2>/dev/null | sort -nr | head -n 25 | awk -F'\t' '{printf "%10.1f MB  %s\n", $1/1048576, $2}'

hr "13. Empty folders, empty files, symlinks"
echo "--- empty folders"; find . -type d -empty 2>/dev/null
echo "--- zero-byte files"; find . -type f -size 0 2>/dev/null
echo "--- symlinks"; find . -type l 2>/dev/null

hr "14. Checksum check of reports/deliverables.sha256"
if [ -f reports/deliverables.sha256 ]; then
sha256sum -c reports/deliverables.sha256 > /tmp/sha_check.txt 2>&1
echo "OK lines: $(grep -c ': OK$' /tmp/sha_check.txt)"
echo "non-OK lines:"; grep -v ': OK$' /tmp/sha_check.txt || echo "(none)"
fi

hr "15. Key deliverables present?"
for f in metadata.csv SraRunTable.csv counts/STAR_gene_counts_matrix.tsv counts/STAR_gene_counts_matrix.provenance.tsv \
kallisto/tx2gene/gencode.v50.tx2gene.tsv results/kallisto_tximport/kallisto_txi_gene.rds \
reports/star_mapping_QC.tsv kallisto/qc/kallisto_quantification_QC_from_run_info.tsv \
results/01_exploratory/STAR/pca_PC1_PC2.png scripts/R/01_exploratory_QC_STAR.R README.md; do
[ -e "$f" ] && echo "YES  $f" || echo "NO   $f"
done

echo
echo "END OF INVENTORY"
