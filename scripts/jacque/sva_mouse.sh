#!/bin/bash
#SBATCH --job-name=sva_mouse
#SBATCH --partition=courses
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=logs/jacque/sva_mouse_%j.out

conda deactivate 2>/dev/null || true

source "$SLURM_SUBMIT_DIR/scripts/jacque/env_r441.sh"

Rscript scripts/jacque/sva_mouse.R matched
Rscript scripts/jacque/sva_mouse.R allGEO
