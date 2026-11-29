#!/bin/bash
# =============================================================================
# 02b_collect_kallisto_records.sh
# Copy the small records of the existing kallisto run (job 11115023) into the
# repo, without re-quantifying: each sample's run_info.json, a one-table
# pseudoalignment summary, and the original job logs if they still exist.
#
# Lightweight (file copies only); safe to run on the login node from the repo root:
#   bash scripts/anaita/02b_collect_kallisto_records.sh
# =============================================================================
set -euo pipefail
source scripts/anaita/config.sh

QUANT="$DATA_ROOT/quant/GSE288245"
RECORDS="$PROJECT_ROOT/results/anaita/kallisto"
mkdir -p "$RECORDS" "$LOG_DIR"

summary="$RECORDS/pseudoalignment_summary.tsv"
printf "SRR\tn_processed\tn_pseudoaligned\tp_pseudoaligned\tkallisto_version\n" > "$summary"

# Pull one numeric/string field out of a run_info.json without needing jq.
field() { grep -o "\"$1\": *[^,}]*" "$2" | sed 's/.*: *//; s/"//g'; }

n=0
for dir in "$QUANT"/SRR*/; do
  sample=$(basename "$dir")
  info="$dir/run_info.json"
  [ -f "$info" ] || { echo "missing: $info" >&2; continue; }
  mkdir -p "$RECORDS/$sample"
  cp "$info" "$RECORDS/$sample/"
  printf "%s\t%s\t%s\t%s\t%s\n" "$sample" \
    "$(field n_processed "$info")" "$(field n_pseudoaligned "$info")" \
    "$(field p_pseudoaligned "$info")" "$(field kallisto_version "$info")" >> "$summary"
  n=$((n + 1))
done
echo "Copied run_info.json for $n samples; summary written to $summary"

# Original job logs were written to scratch, which is purged after 30 days.
OLD_LOGS=/scratch/lashley.an/final_project/logs
for f in "$OLD_LOGS"/index_*.out "$OLD_LOGS"/quant_11115023.out "$OLD_LOGS"/quant_11115023.err; do
  [ -f "$f" ] && cp "$f" "$LOG_DIR/" && echo "copied log: $(basename "$f")"
done
echo "If no logs were copied, they were purged; note that in docs/anaita/notebook.md."
