#!/bin/bash
# =============================================================================
# record_environment.sh
# Write the environment records for Anaita's pipeline into environment/anaita/:
#   container.txt            image path, sha256 checksum, image labels
#   renv.lock                current lockfile copied from the renv project
#   BINF6430-ovx-quant.yml   conda export with build strings, no prefix line,
#                            channels set to conda-forge then bioconda
#   BINF6430-ovx-quant.explicit.txt   exact package URLs (conda list --explicit)
#
# Run from the repo root on Explorer (login node is fine):
#   bash environment/anaita/record_environment.sh
# =============================================================================
set -euo pipefail
source scripts/anaita/config.sh
OUT="$PROJECT_ROOT/environment/anaita"

# ---- Container -------------------------------------------------------------
{
  echo "image:     $SIF"
  echo "sha256:    $(sha256sum "$SIF" | cut -d' ' -f1)"
  echo "size:      $(du -h "$SIF" | cut -f1)"
  echo "recorded:  $(date -Is)"
  echo "source:    Bioconductor Docker image, tag RELEASE_3_15 (R 4.2.1, Bioconductor 3.15)"
  echo
  echo "--- apptainer inspect ---"
  apptainer inspect "$SIF" 2>/dev/null || echo "(apptainer inspect unavailable)"
} > "$OUT/container.txt"
echo "wrote $OUT/container.txt"

# ---- renv lockfile -----------------------------------------------------------
cp "$RENV_PROJECT/renv.lock" "$OUT/renv.lock"
echo "copied renv.lock from $RENV_PROJECT"
echo "renv repositories recorded in the lockfile:"
grep -A2 '"Name"' "$OUT/renv.lock" | grep -E '"(Name|URL)"' | head -6

# ---- Conda environment (kallisto) ------------------------------------------
eval "$(conda shell.bash hook)"
conda env export -n "$CONDA_ENV_QUANT" \
  | grep -v '^prefix:' \
  | awk 'BEGIN{skip=0}
         /^channels:/ {print; print "  - conda-forge"; print "  - bioconda"; skip=1; next}
         skip && /^  - / {next}
         {skip=0; print}' \
  > "$OUT/$CONDA_ENV_QUANT.yml"
conda list -n "$CONDA_ENV_QUANT" --explicit > "$OUT/$CONDA_ENV_QUANT.explicit.txt"
echo "wrote $OUT/$CONDA_ENV_QUANT.yml and .explicit.txt"
