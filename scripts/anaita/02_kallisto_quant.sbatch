#!/bin/bash
# =============================================================================
# 02_kallisto_quant.sbatch
# Quantify all 33 GSE288245 samples (paired-end) with kallisto 0.48.0.
#
# Submit from the repo root:
#   mkdir -p logs/anaita && sbatch scripts/anaita/02_kallisto_quant.sbatch
#
# Status: ran 2026-10-15 as job 11115023 (COMPLETED, 1 h 30 min); not rerun for
# the final analysis. To add records for that existing run to the repo without
# re-quantifying, use 02b_collect_kallisto_records.sh.
# =============================================================================
#SBATCH --job-name=an02_kallisto_quant
#SBATCH --partition=courses
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --output=logs/anaita/%x_%j.out
#SBATCH --error=logs/anaita/%x_%j.err

set -euo pipefail
source scripts/anaita/config.sh
print_run_header

eval "$(conda shell.bash hook)"
conda activate "$CONDA_ENV_QUANT"

echo "kallisto: $(kallisto version)"
conda list --explicit > "$LOG_DIR/conda_${CONDA_ENV_QUANT}_${SLURM_JOB_ID}.txt"

IDX="$DATA_ROOT/reference/gencode.vM30.kallisto.idx"
OUT="$DATA_ROOT/quant/GSE288245"
RECORDS="$PROJECT_ROOT/results/anaita/kallisto"
mkdir -p "$OUT" "$RECORDS"

echo "samples found: $(ls "$READS_DIR"/*_1.fastq.gz | wc -l)"

for r1 in "$READS_DIR"/*_1.fastq.gz; do
  sample=$(basename "$r1" _1.fastq.gz)
  echo "=== $sample ==="

  # Unstranded (no strand flag): the paper reports no kallisto settings, so
  # the default is used as a documented assumption. A one-sample test showed
  # the libraries are reverse-stranded (89.8% unstranded, 88.3% --rf, 3.6% --fr).
  # No bootstraps: tximport + DESeq2 use only the point estimates.
  kallisto quant -i "$IDX" -o "$OUT/$sample" -t "$SLURM_CPUS_PER_TASK" \
    "$r1" "$READS_DIR/${sample}_2.fastq.gz"

  # Keep the small per-sample run record in the repo; abundance files stay out.
  mkdir -p "$RECORDS/$sample"
  cp "$OUT/$sample/run_info.json" "$RECORDS/$sample/"
done

echo "DONE"
