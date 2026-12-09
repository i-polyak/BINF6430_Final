#!/bin/bash
#SBATCH --job-name=star_idx_genome
#SBATCH --partition=courses
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=40G
#SBATCH --time=03:00:00
#SBATCH --output=logs/jacque/gm28040_star_index_genome_%j.out

# Gm28040/Kiss1 junction check, step 2b: STAR whole-genome index
# (GRCm39 primary assembly + GENCODE vM30 annotation).
# --sjdbOverhang 50 = read length (51) - 1. Default --genomeSAindexNbases (14) for a full genome.
# --limitGenomeGenerateRAM set below the job's 40 GB so STAR stays within the allocation.
# Submit from the repo root: sbatch scripts/jacque/gm28040_star/02b_star_index_genome.sh
set -euo pipefail
conda deactivate 2>/dev/null || true
module load star/2.7.11b

REF_DIR="${REF_DIR:-/scratch/caldwell.ja/final_project/star_genome/ref}"
IDX_DIR="${IDX_DIR:-/scratch/caldwell.ja/final_project/star_genome/index}"
GTF="${GTF:-/scratch/caldwell.ja/final_project/refs/gencode.vM30.annotation.gtf.gz}"
mkdir -p "$IDX_DIR"

echo "== Run record"
date
echo "host: $(hostname)   job: ${SLURM_JOB_ID:-none}"
echo "git commit: $(git rev-parse HEAD)"
echo "uncommitted changes in scripts/jacque (blank = none):"
git status --porcelain -- scripts/jacque
STAR --version
echo "== End run record"

# STAR needs an uncompressed GTF
zcat "$GTF" > "$IDX_DIR/gencode.vM30.annotation.gtf"

STAR --runMode genomeGenerate \
     --runThreadN 16 \
     --genomeDir "$IDX_DIR" \
     --genomeFastaFiles "$REF_DIR/GRCm39.primary_assembly.genome.fa" \
     --sjdbGTFfile "$IDX_DIR/gencode.vM30.annotation.gtf" \
     --sjdbOverhang 50 \
     --limitGenomeGenerateRAM 36000000000

echo "== Index files"
ls -lh "$IDX_DIR"


