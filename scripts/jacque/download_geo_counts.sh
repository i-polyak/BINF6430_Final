#!/bin/bash
# Download the authors' GEO supplementary counts file (Marcus item 9: an independent
# check on which samples the authors' counts include). Run from the repo root.
set -euo pipefail

DATA_ROOT="${DATA_ROOT:-/scratch/caldwell.ja/final_project}"
URL=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE288nnn/GSE288245/suppl/GSE288245_Navarro_counts.txt.gz
DEST="$DATA_ROOT/geo"
FILE="$DEST/GSE288245_Navarro_counts.txt.gz"

mkdir -p "$DEST"
echo "date: $(date)"
echo "url:  $URL"
wget -N -P "$DEST" "$URL"
ls -l "$FILE"
md5sum "$FILE"
echo "columns in header: $(zcat "$FILE" | sed -n '1p' | tr '\t' '\n' | wc -l)"
echo "header:"
zcat "$FILE" | sed -n '1p' | tr '\t' '\n'
echo "data rows: $(zcat "$FILE" | tail -n +2 | wc -l)"
