#!/bin/bash
#SBATCH --job-name=authors_sv1
#SBATCH --partition=courses
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=logs/project/authors_sv1_%j.out

source "$SLURM_SUBMIT_DIR/scripts/project/00_env_r441.sh"

AUTHORS_REPO="${AUTHORS_REPO:-$DATA_ROOT/src/hypo_menopauseNavarro}"
export AUTHORS_REPO
echo "AUTHORS_REPO=$AUTHORS_REPO"
echo "authors' repo commit: $(git -C "$AUTHORS_REPO" rev-parse HEAD)"

Rscript scripts/project/07b_authors_sv1.R
