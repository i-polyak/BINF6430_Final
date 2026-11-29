# environment/anaita

Software environments for Anaita's pipeline (`scripts/anaita/`). Owner: Anaita Lashley.

These records describe Anaita's independent run. The environment for the group's
shared final pipeline is recorded separately in `environment/project/`.

## Files

| File | Describes | Produced |
|---|---|---|
| `BINF6430-ovx-quant.yml` | conda env with kallisto 0.48.0 (steps 01–02) | `record_environment.sh` |
| `BINF6430-ovx-quant.explicit.txt` | same env, exact package URLs and builds | `record_environment.sh` |
| `renv.lock` | R package versions for steps 03–08 | copied from `~/binf6430_repro_env` |
| `container.txt` | container image path, sha256 checksum, labels | `record_environment.sh` |
| `record_environment.sh` | regenerates all of the above | — |

Regenerate the records from the repo root on Explorer:

```bash
bash environment/anaita/record_environment.sh
```

## kallisto (steps 01–02)

- kallisto 0.48.0. The paper reports no kallisto version; 0.48.0 was current
  during the Bioconductor 3.15 cycle that the paper's R package versions belong
  to, and it predates the index-format change in 0.50.0.
- Built with channels conda-forge then bioconda, strict priority, no `defaults`.
  The export lists channels in that order and keeps build strings; the
  `.explicit.txt` file is the exact record of what was installed.
- Each kallisto job also writes `conda list --explicit` into `logs/anaita/`,
  recording the environment as it was when the job ran.

## R (steps 03–08)

- Container: Bioconductor Docker image `RELEASE_3_15` (R 4.2.1, Bioconductor 3.15),
  run with Apptainer from `~/bioc315.sif`. The image is too large for git;
  `container.txt` records its checksum so the same image can be confirmed.
  Each R job also prints the checksum into its log.
- Packages: renv project at `~/binf6430_repro_env`. `renv.lock` here is a copy;
  `record_environment.sh` refreshes it.
- Key versions match the paper: DESeq2 1.36.0, tximport 1.24.0, fgsea 1.22.0,
  SmartSVA 0.1.3. The full list is in `renv.lock` and in each job's
  `sessionInfo()` output.

### Known limitation: CRAN snapshot

`renv.lock` records its CRAN repository as `cran/latest`. Bioconductor 3.15
packages (2022) therefore sit on top of current CRAN packages, a combination
that was never released together. This is the likely cause of two problems met
while building the environment: BiocManager pulling Bioconductor 3.16 versions
of `sva`, and a current `GlobalOptions` that failed to load.

This is documented rather than fixed. Re-solving against a dated CRAN snapshot
would change package versions and require rerunning every R step. Jacque's
R 4.4.1 / Bioconductor 3.20 setup, which uses a dated CRAN snapshot
(2025-04-01), is the proposed environment for the group's final pipeline
(see `docs/decision_log.md`).

## QC tools

FastQC and MultiQC were run by Jacque, not in this folder's environments. The
committed MultiQC report records FastQC 0.12.1 and MultiQC 1.26. The former
`qc_env.yml` (FastQC 0.12.1, MultiQC 1.19) produced no committed result and
was removed to avoid confusion with the environment behind the QC report.
