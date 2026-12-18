#!/usr/bin/env bash
# Tidy-up: MOVES only, never deletes. Default = dry run. Pass --do to actually move.
cd /mnt/d/ALS_transcriptome_project || exit 1
DO=0; [[ "${1:-}" == "--do" ]] && DO=1

mv_safe() {   # usage: mv_safe <source> <destination folder>
  local src="$1" dst="$2"
  [[ -e "$src" ]] || { echo "SKIP (not found): $src"; return; }
  if [[ -e "$dst/$(basename "$src")" ]]; then echo "SKIP (target exists): $dst/$(basename "$src")"; return; fi
  if [[ $DO -eq 1 ]]; then
    mkdir -p "$dst" && mv -n "$src" "$dst/" && echo "MOVED: $src -> $dst/"
  else
    echo "WOULD MOVE: $src -> $dst/"
  fi
}

echo "== 1) old scripts -> scripts/legacy/"
for f in scripts/*; do
  [[ -f "$f" ]] || continue
  [[ "$(basename "$f")" == "build_star_matrix.py" ]] && continue
  mv_safe "$f" scripts/legacy
done
mv_safe make_bed12.py scripts/legacy

echo "== 2) superseded status docs -> docs/archive/"
mv_safe PROJECT_STATUS.md docs/archive
mv_safe docs/01_QC_audit.md docs/archive

echo "== 3) featureCounts test files -> qc/featurecounts_validation/"
for f in counts/fc_SRR*; do mv_safe "$f" qc/featurecounts_validation; done

echo "== 4) loose logs -> logs/"
for f in counts/build_star_matrix.log counts/build_star_matrix_rebuild.log star_index.log star_index_error.log retry.txt; do
  mv_safe "$f" logs
done

if [[ $DO -eq 1 ]]; then
  [[ -e docs/archive/README_ARCHIVE.txt ]] || cat > docs/archive/README_ARCHIVE.txt <<'TXT'
Historical files from the Oct 2026 audit sessions. SUPERSEDED: several statements are outdated
(R missing, kallisto not started, SRR32032815 counts missing). Current state: see ../../README.md and the latest handoff.
TXT
  [[ -e scripts/legacy/README_LEGACY.txt ]] || cat > scripts/legacy/README_LEGACY.txt <<'TXT'
Old phase A-C helper scripts (QC audit, featureCounts, kallisto index/quant, status/wait/check helpers).
Kept as a record only. Paths inside them point to the old locations, so they will not run unchanged.
For kallisto settings the authoritative record is kallisto/quant/*/run_info.json (script 11 mentions bootstraps that were not used).
TXT
  echo; echo "Done. Review: ls scripts scripts/legacy docs/archive logs"
else
  echo; echo "DRY RUN only. Nothing was moved. Re-run with --do to apply."
fi
