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

# Sample sets come from the sbatch command line; default is the original two.
SETS=("$@")
if [ ${#SETS[@]} -eq 0 ]; then
  SETS=(matched allGEO)
fi

for s in "${SETS[@]}"; do
  Rscript scripts/jacque/sva_mouse.R "$s"
done

