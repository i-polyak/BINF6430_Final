# scripts/anaita

Anaita Lashley's independent reproduction of the mouse RNA-seq analysis in
Bloom et al. (2026), *JCI Insight* 11(17):e207270 (GEO GSE288245). This is one
of the group's three independent runs; the shared final pipeline is in
`scripts/project/`. Decisions behind each choice are in `docs/decision_log.md`,
and a dated record of what was run is in `docs/anaita/notebook.md`.

## Pipeline

| Step | Script | What it does | Runs in |
|---|---|---|---|
| 01 | `01_build_kallisto_index.sbatch` | kallisto 0.48.0 index from GENCODE vM30 transcripts (k = 31) | conda `BINF6430-ovx-quant` |
| 02 | `02_kallisto_quant.sbatch` | Quantify 33 paired-end samples (unstranded, no bootstraps) | conda `BINF6430-ovx-quant` |
| 02b | `02b_collect_kallisto_records.sh` | Copy `run_info.json` files and a pseudoalignment summary of the existing run into the repo | login node |
| 03 | `03_import.R` | tx2gene (FASTA headers), gene annotation (GTF gene rows), tximport | container + renv |
| 04 | `04_sv1.R` | Recompute SV1 with SmartSVA; compare with the authors' SV1 | container + renv |
| 05 | `05_deseq2.R` | DESeq2 `~ SV1 + condition`, 4 contrasts, DEG summary, low-count audit | container + renv |
| 06 | `06_fgsea.R` | fgsea on 50 Hallmark sets, log2FC and Wald-statistic rankings | container + renv |
| 07a | `07a_inspect_supplement.R` | List sheets and columns of Tables S1–S3 | container + renv |
| 07b | `07b_compare_supplement.R` | Compare GSEA with Table S1 and DESeq2 with Table S2 | container + renv |
| 08 | `08_heatmap.R` | Fig. 1D-style NES heatmap (stat ranking) | container + renv |

Supporting files: `config.sh` and `config.R` (all paths and shared settings),
`run_r_step.sbatch` (runs any R step in the container), and
`submit_r_steps.sh` (submits 03 → 08 as a dependency chain).

Steps 01–02 ran on 2026-10-15 and are not rerun for the final analysis. The
index fingerprint matches Ildiko's, and the group's counts agree with the
authors' Table S2 baseMean (Spearman 0.999 in Ildiko's and Jacque's runs).

## How to run

All commands are run from the repo root on Explorer.

```bash
mkdir -p logs/anaita

# Records of the existing kallisto run (no re-quantification)
bash scripts/anaita/02b_collect_kallisto_records.sh

# R steps 03 -> 08, each starting only if the previous one succeeded
bash scripts/anaita/submit_r_steps.sh
# ...or one step at a time
sbatch -J an_05_deseq2 scripts/anaita/run_r_step.sbatch 05_deseq2.R
```

Each job writes `logs/anaita/<job-name>_<jobid>.out`, which records the git
commit, the container's sha256 checksum, and R's `sessionInfo()`. A failed R
step makes the Slurm job FAILED, and the chain stops.

## Inputs outside the repo

Large files live under `DATA_ROOT` (default `~/binf6430_backup/final_project`;
override with `export DATA_ROOT=...`):

```
DATA_ROOT/
├── reference/gencode.vM30.transcripts.fa.gz
├── reference/gencode.vM30.annotation.gtf.gz
├── reference/gencode.vM30.kallisto.idx
├── quant/GSE288245/SRR*/abundance.h5        (kallisto output, 33 samples)
├── paper/mh.all.v2023.1.Mm.symbols.gmt      (authors' repo: jcbloom/hypo_menopauseNavarro)
├── paper/jci.insight.207270.sdt1.xlsx        (Table S1, GSEA)
├── paper/jci.insight.207270.sdt2.xlsx        (Table S2, DESeq2)
├── paper/jci.insight.207270.sdt3.xlsx        (Table S3, expression values)
└── r_work_anaita/                            (R objects written by 03–06)
```

The GTF is downloaded once on the login node:

```bash
wget -P "$DATA_ROOT/reference" \
  https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M30/gencode.vM30.annotation.gtf.gz
```

Small inputs tracked in git: `metadata/anaita/samples_33.tsv` (sample → condition)
and `metadata/anaita/authors_sv1_30.tsv` (authors' published SV1 values).

## Environment

R steps run in Bioconductor's `RELEASE_3_15` container (R 4.2.1) with the
renv library in `~/binf6430_repro_env`. See `environment/anaita/README.md`.

## Outputs

| Folder | Contents |
|---|---|
| `results/anaita/kallisto/` | per-sample `run_info.json`, `pseudoalignment_summary.tsv` |
| `results/deseq2/anaita/` | import summary, SV1 table, DE tables, DEG summary, low-count audit |
| `results/fgsea/anaita/` | fgsea tables per ranking and contrast, summary, heatmap PDF |
| `results/comparisons/anaita/` | comparisons with Tables S1 and S2 |
| `logs/anaita/` | job logs (`.out` / `.err`) and conda package lists |
