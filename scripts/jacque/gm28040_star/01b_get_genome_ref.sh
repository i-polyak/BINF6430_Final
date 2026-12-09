#!/bin/bash
# Gm28040/Kiss1 junction check, step 1b: whole-genome reference for STAR.
# Replaces the chr1-only approach: with chr1 alone, STAR mapped ~10M reads/hour,
# because reads from other chromosomes had nowhere to go (~78% unmapped).
# GENCODE M30 primary assembly (GRCm39); chromosome names match the GENCODE vM30 GTF.
# Run from the repo root: bash scripts/jacque/gm28040_star/01b_get_genome_ref.sh
set -euo pipefail

REF_DIR="${REF_DIR:-/scratch/caldwell.ja/final_project/star_genome/ref}"
URL="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M30/GRCm39.primary_assembly.genome.fa.gz"

mkdir -p "$REF_DIR"
cd "$REF_DIR"

if [ ! -s GRCm39.primary_assembly.genome.fa.gz ]; then
  wget "$URL"
fi
zcat GRCm39.primary_assembly.genome.fa.gz > GRCm39.primary_assembly.genome.fa

echo "== check"
grep ">" GRCm39.primary_assembly.genome.fa | head -3
grep -c ">" GRCm39.primary_assembly.genome.fa
md5sum GRCm39.primary_assembly.genome.fa.gz


