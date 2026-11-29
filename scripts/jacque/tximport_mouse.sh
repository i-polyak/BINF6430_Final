#!/bin/bash
#SBATCH --job-name=tximport
#SBATCH --partition=courses
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=logs/jacque/tximport_%j.out

# Submit from the repo root: sbatch scripts/jacque/tximport_mouse.sh
# Override any path by exporting it before sbatach is run

conda deactivate 2>/dev/null || true

source "$SLURM_SUBMIT_DIR/scripts/jacque/env_r441.sh"

mkdir -p results/jacque/tximport

Rscript scripts/jacque/tximport_mouse.R

