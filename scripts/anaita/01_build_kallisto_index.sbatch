#!/bin/bash
# =============================================================================
# 01_build_kallisto_index.sbatch
# Build the kallisto index from GENCODE vM30 (GRCm39/mm39) transcripts.
#
# Submit from the repo root:
#   mkdir -p logs/anaita && sbatch scripts/anaita/01_build_kallisto_index.sbatch
#
# Status: ran 2026-10-15; not rerun for the final analysis (index fingerprint
# matched Ildiko's: 897,905 contigs / 123,081,114 k-mers).
# =============================================================================
#SBATCH --job-name=an01_kallisto_index
#SBATCH --partition=courses
#SBATCH --time=01:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=logs/anaita/%x_%j.out
#SBATCH --error=logs/anaita/%x_%j.err

set -euo pipefail
source scripts/anaita/config.sh
print_run_header

eval "$(conda shell.bash hook)"
conda activate "$CONDA_ENV_QUANT"

# Record exactly what ran: tool version and every package + build in the env.
echo "kallisto: $(kallisto version)"
conda list --explicit > "$LOG_DIR/conda_${CONDA_ENV_QUANT}_${SLURM_JOB_ID}.txt"

REF_DIR="$DATA_ROOT/reference"
FASTA="$REF_DIR/gencode.vM30.transcripts.fa.gz"
IDX="$REF_DIR/gencode.vM30.kallisto.idx"

# Full transcriptome (all biotypes): the paper pseudoaligned to the entire
# annotation and restricted to protein-coding genes only downstream.
# k-mer length left at the default (31): the paper states no index settings.
echo "Building index from: $FASTA"
kallisto index -i "$IDX" "$FASTA"

echo "Index written to: $IDX"
echo "DONE"
