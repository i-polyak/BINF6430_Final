#!/bin/bash
#SBATCH --job-name=deseq2_mouse
#SBATCH --partition=courses
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=logs/jacque/deseq2_mouse_%j.out

source "$SLURM_SUBMIT_DIR/scripts/jacque/env_r441.sh"

Rscript scripts/jacque/deseq2_mouse.R matched sv1
Rscript scripts/jacque/deseq2_mouse.R matched none
Rscript scripts/jacque/deseq2_mouse.R matched batch
Rscript scripts/jacque/deseq2_mouse.R allGEO sv1
Rscript scripts/jacque/deseq2_mouse.R allGEO none
Rscript scripts/jacque/deseq2_mouse.R allGEO batch
Rscript scripts/jacque/deseq2_mouse.R authorsSV1 sv1
