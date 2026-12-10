#!/bin/bash
#SBATCH --job-name=star_idx_chr1
#SBATCH --partition=courses
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=logs/jacque/gm28040_star_index_%j.out

# Gm28040/Kiss1 junction check, step 2: STAR genome index for chr1 (GRCm39, GENCODE vM30).
# --sjdbOverhang 50 = read length (51) - 1.
# --genomeSAindexNbases 12: STAR's recommended value for a ~195 Mb genome
#   (min(14, log2(genome length)/2 - 1)).
# Submit from the repo root: sbatch scripts/jacque/gm28040_star/02_star_index_chr1.sh
set -euo pipefail
conda deactivate 2>/dev/null || true
module load star/2.7.11b

REF_DIR="${REF_DIR:-/scratch/caldwell.ja/final_project/star_chr1/ref}"
IDX_DIR="${IDX_DIR:-/scratch/caldwell.ja/final_project/star_chr1/index}"
mkdir -p "$IDX_DIR"

echo "== Run record"
date
echo "host: $(hostname)   job: ${SLURM_JOB_ID:-none}"
echo "git commit: $(git rev-parse HEAD)"
echo "uncommitted changes in scripts/jacque (blank = none):"
git status --porcelain -- scripts/jacque
STAR --version
echo "== End run record"

STAR --runMode genomeGenerate \
     --runThreadN 8 \
     --genomeDir "$IDX_DIR" \
     --genomeFastaFiles "$REF_DIR/chr1.fa" \
     --sjdbGTFfile "$REF_DIR/chr1.gtf" \
     --sjdbOverhang 50 \
     --genomeSAindexNbases 12

echo "== Index files"
ls -lh "$IDX_DIR"

