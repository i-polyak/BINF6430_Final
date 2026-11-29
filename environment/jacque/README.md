# Environment (Jacque)

## Current: R stages under R 4.4.1
- Explorer module R/4.4.1, Bioconductor 3.20, CRAN from the Posit Package Manager snapshot
  2025-04-01 (RHEL9), so reinstalls give the same versions.
- Library: /courses/BINF6430.202710/students/caldwell.ja/6430/final_proj/lib/Rlib_r4.4.1_bioc3.20,
  installed by scripts/jacque/install_r441.R (log: logs/jacque/install_r441_20261127.log).
- `r441_bioc320_packages.tsv`: every installed package and version.
- scripts/jacque/env_r441.sh sets these for each job; each job log ends with sessionInfo(),
  which is the record of what actually ran.

## Notes on the files below
- The conda yml files are exports, not run records: for QC, trust the MultiQC report
  (FastQC 0.12.1, MultiQC 1.26), not fastqc_env.yml / multiqc.yml. kallisto 0.48.0,
  build h15996b6_2.
- `R_pkg_versions`, `session_info.txt`: from the R 4.2.1 container setup (baseline).
- The R 4.2.1 container setup described below is retired (decision log); its scripts are
  available at tag pre-marcus-review.

## Upstream (QC and quantification): conda environments
- `fastqc_env.yml`: FastQC
- `kallisto_48.yml`: kallisto 0.48.0
- `multiqc.yml`: MultiQC

Created by exporting each environment, for example:

    conda activate multiqc
    conda export -n multiqc --file multiqc.yml --format yaml

Recreate with `conda env create -f <file>.yml`.

## Downstream (tximport, SVA, DESeq2, fgsea): container
- R 4.2.1, Bioconductor 3.15, matching the versions reported in the paper:
  DESeq2 1.36.0, tximport 1.24.0, fgsea 1.22.0
- Container image: `final_project/sif/bioc315.sif`, pulled with `pull_down_r421.sh` (scripts/jacque)
- R library: `final_project/Rlib_bioc315/`
- `run_R421.sh` (scripts/jacque) sets both and defines `rscript_r421`.
  Run `conda deactivate` before sourcing it.
