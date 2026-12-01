#!/bin/bash
#SBATCH --job-name=fig2_volcano
#SBATCH --partition=courses
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=logs/project/fig2_volcano_%j.out

# Draws the figure from existing results in results/project/ (no analysis rerun).
# Submit from the repo root: sbatch scripts/project/11_fig2_volcano.sh [set] [design]
# Default: allGEO sv1 (the primary run).

conda deactivate 2>/dev/null || true

source "$SLURM_SUBMIT_DIR/scripts/project/00_env_r441.sh"


Rscript scripts/project/11_fig2_volcano.R "$@"
