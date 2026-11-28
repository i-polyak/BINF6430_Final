#!/bin/bash
#SBATCH --job-name=compare_paper
#SBATCH --partition=courses
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/jacque/compare_paper_%j.out

source "$SLURM_SUBMIT_DIR/scripts/jacque/env_r441.sh"

for set in matched allGEO; do
  for design in sv1 none batch; do
    Rscript scripts/jacque/compare_to_paper.R "$set" "$design"
  done
done

Rscript scripts/jacque/compare_to_paper.R authorsSV1 sv1
