#!/bin/bash
# =============================================================================
# collect_final_results.sh
# Copy the existing results produced by Jacque's R 4.4.1 runs (scripts/jacque/)
# into results/project/, so the final directory holds them without rerunning.
# The scripts in scripts/project/ are the same code with paths updated, so
# rerunning them would write the same files to the same places.
#
# Run from the repo root AFTER no97-test is merged into main:
#   bash scripts/project/collect_final_results.sh
# =============================================================================
set -euo pipefail

SRC_DESEQ=results/deseq2/jacque/r441
SRC_COMP=results/comparisons/jacque/r441
SRC_FGSEA=results/fgsea/jacque/r441
SRC_TXI=results/jacque/tximport
DEST=results/project

mkdir -p "$DEST"/{tximport,sva,deseq2,comparisons,fgsea}

copy_dir() {   # copy_dir <source dir> <destination dir>
  if [ -d "$1" ]; then cp -r "$1" "$2/"; echo "copied $1"; else echo "MISSING: $1" >&2; fi
}

# tximport summary and SVA tables (sample tables with SVs, SV1 diagnostics)
[ -d "$SRC_TXI" ] && cp "$SRC_TXI"/* "$DEST/tximport/" && echo "copied $SRC_TXI" || echo "MISSING: $SRC_TXI" >&2
[ -d "$SRC_DESEQ/sva" ] && cp "$SRC_DESEQ/sva"/* "$DEST/sva/" && echo "copied $SRC_DESEQ/sva" || echo "MISSING: $SRC_DESEQ/sva" >&2

# One folder per DESeq2 run: DE tables, DEG summary, low-count audit
for d in "$SRC_DESEQ"/DE_*; do copy_dir "$d" "$DEST/deseq2"; done
# Comparisons with Table S2
for d in "$SRC_COMP"/DE_*; do copy_dir "$d" "$DEST/comparisons"; done
# fgsea results and comparisons with Table S1, plus fgsea on the authors' Table S2
for d in "$SRC_FGSEA"/DE_* "$SRC_FGSEA"/paperS2; do copy_dir "$d" "$DEST/fgsea"; done

# Warn if the no97 sensitivity runs are not present yet (they arrive with the merge)
ls -d "$DEST"/deseq2/DE_allGEO_no97_* >/dev/null 2>&1 \
  || echo "NOTE: no allGEO_no97 runs found; merge no97-test, then rerun this script." >&2

# Provenance: where these files came from and at which commit
{
  echo "Collected:      $(date -Is)"
  echo "Repo commit:    $(git rev-parse --verify -q HEAD || echo unknown)"
  echo "Produced by:    scripts/jacque/ (R 4.4.1 / Bioconductor 3.20 runs), copied without rerunning"
  echo "Source folders: $SRC_TXI, $SRC_DESEQ, $SRC_COMP, $SRC_FGSEA"
  echo "Job logs:       logs/jacque/"
  echo
  echo "DESeq2 runs:";      ls "$DEST/deseq2"      | sed 's/^/  /'
  echo "fgsea runs:";       ls "$DEST/fgsea"       | sed 's/^/  /'
} > "$DEST/PROVENANCE.txt"
echo "wrote $DEST/PROVENANCE.txt"
