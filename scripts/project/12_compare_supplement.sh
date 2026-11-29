#!/bin/bash
#SBATCH --job-name=compare_paper
#SBATCH --partition=courses
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/project/compare_paper_%j.out

source "$SLURM_SUBMIT_DIR/scripts/project/00_env_r441.sh"

# Runs come from the sbatch command line as set:design pairs
# (e.g. allGEO_no97:sv1); default is the original seven.
if [ $# -eq 0 ]; then
  RUNS=(matched:sv1 matched:none matched:batch
        allGEO:sv1 allGEO:none allGEO:batch
        authorsSV1:sv1)
else
  RUNS=("$@")
fi

for r in "${RUNS[@]}"; do
  Rscript scripts/project/12_compare_supplement.R "${r%%:*}" "${r##*:}"
done


