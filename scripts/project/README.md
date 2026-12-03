# scripts/project — final pipeline

Group 1's agreed pipeline for the mouse arm of Bloom et al. (2026),
*JCI Insight* 11(17):e207270 (GEO GSE288245). It produces the results and
figures used in the final report and presentation.

The analysis code is Jacque's R 4.4.1 / Bioconductor 3.20 pipeline
(`scripts/jacque/`), chosen as the baseline because it is the most fully
documented of the three runs. Files were renamed and their paths changed to
`scripts/project/` and `results/project/`; no analysis code was changed, so the
results are unchanged. Every choice behind the pipeline is recorded in
`docs/decision_log.md`.

## Steps

| Step | File | Source in `scripts/jacque/` | Status |
|---|---|---|---|
| 00 | `00_env_r441.sh` | `env_r441.sh` | paths updated |
| 00 | `00_install_r441.R` | `install_r441.R` | as run (writes `environment/jacque/r441_bioc320_packages.tsv`) |
| 00c | `00c_install_figure_deps.R` | new | one-time per account: installs `ggplot2` for the figure scripts |
| 01 | `01_download_fqdump.sbatch` | `fqdump.sbatch` | as run, not rerun |
| 02 | `02_fastqc.sh` | `jc_fastqc_dir.sh` | as run, not rerun |
| 03 | `03_multiqc_setup.sh` | `m_qc.sh` | as run, not rerun |
| 04 | `04_build_kallisto_index.sbatch` | `index.sbatch` | as run, not rerun |
| 05 | `05_kallisto_quant.sbatch` | `quant.sbatch` | as run, not rerun |
| 05b | `05b_mapping_rate.sh` | `mapping_rate.sh` | as run, not rerun |
| 06 | `06_import.R` / `.sh` | `tximport_mouse.R` / `.sh` | paths updated |
| 07 | `07_sv1.R` / `.sh` | `sva_mouse.R` / `.sh` | paths updated |
| 07b | `07b_authors_sv1.R` / `.sh` | `authors_sv1.R` / `.sh` | paths updated |
| 08 | `08_deseq2.R` / `.sh` | `deseq2_mouse.R` / `.sh` | paths updated |
| 09 | `09_fgsea.R` / `.sh` | `fgsea_mouse.R` / `.sh` | paths updated |
| 10 | `10_fig1D_heatmap.R` / `.sh` | new | draws Fig. 1D from existing fgsea tables |
| 11 | `11_fig2_volcano.R` / `.sh` | new | draws Fig. 2 from existing DE tables |
| 12 | `12_compare_supplement.R` / `.sh` | `compare_to_paper.R` / `.sh` | paths updated |
| — | `checks/download_geo_counts.sh`, `checks/check_geo_counts.R` | same names | as run (GEO counts file check) |
| — | `collect_final_results.sh` | new | copies Jacque's existing results into `results/project/` |
| — | `run_all.sbatch` | new | runs steps 06–12 in order as one job |

Steps 01–05 are kept exactly as they ran and are not rerun: the group's
kallisto indexes and pseudoalignment rates agree, and the counts match the
authors' Table S2 baseMean (Spearman 0.999 in Ildiko's and Jacque's runs).

## What changed from scripts/jacque/

Only locations, names, and comments:

- `scripts/jacque/` → `scripts/project/` (wrapper calls, `env_r441.sh` source line, git status check)
- `scripts/jacque/samplekey.txt` → `metadata/sample_sheet.tsv` (identical content)
- `results/deseq2/jacque/r441/sva` → `results/project/sva`
- `results/deseq2/jacque/r441/<run>` → `results/project/deseq2/<run>`
- `results/comparisons/jacque/r441/<run>` → `results/project/comparisons/<run>`
- `results/fgsea/jacque/r441` → `results/project/fgsea`
- `results/jacque/tximport` → `results/project/tximport`
- `logs/jacque/` → `logs/project/`
- Comments: usage lines updated to the new file names; `allGEOno_97` corrected to
  `allGEO_no97` in the DESeq2 usage note; a duplicated comment line removed in `07_sv1.R`.

Large intermediates (`txi.rds`, `dds.rds`) stay in `OUT_DIR`
(default `/scratch/caldwell.ja/final_project/results_r441`), as before.

## Using it

From the repo root on Explorer, after `no97-test` is merged into main:

```bash
mkdir -p logs/project

# 1. Bring the existing results into results/project/ (no rerun)
bash scripts/project/collect_final_results.sh

# 2. First time only: install the figure scripts' one extra dependency
#    (see "First-time setup" below)

# 3. Draw the figures from those results
sbatch scripts/project/10_fig1D_heatmap.sh          # default: allGEO sv1
sbatch scripts/project/11_fig2_volcano.sh           # default: allGEO sv1

# Optional: reproduce every R step from the kallisto output in one job
sbatch scripts/project/run_all.sbatch
```

Arguments, as in Jacque's wrappers: `<set>` is `matched` (30 samples),
`allGEO` (33), `authorsSV1` (30, authors' SV1), or `allGEO_no97` (32);
`<design>` is `sv1`, `none`, or `batch`; `<rank>` is `stat` or `lfc`
(`paperS2` runs also use `lfc_bm10` and `signp`). With no arguments, each
wrapper runs Jacque's original set of runs.

### Optional inputs for the figures

- `metadata/fig1D_pathways.txt`: the 26 `HALLMARK_` names in the published 
  Fig. 1D, in figure order (read off the figure: 
 `metadata/jacque/read_off_table_fig1d_pathways.txt`;
  verified as the Table S7 human-significant pathways, padj < 0.05, 
  minus Bile Acid Metabolism; see docs/jacque/notebook.md, 2026-12-03). 
  When present, the heatmap shows only these rows. The output keeps the 
  name `Fig1D_NES_heatmap_<set>_<design>.pdf`, so rename it after each 
  run (`_paper26` or `_all`). To draw all pathways, temporarily move this 
  file aside.
- `metadata/fig2_labelled_genes.tsv`: a column `ensembl_id` (no version) of the
  genes labelled in the published Fig. 2. If absent, the 10 most significant
  protein-coding DEGs (baseMean ≥ 5) per contrast are labelled. Gm28040 is always
  labelled by its Ensembl ID, ENSMUSG00000115958, because GENCODE vM30 has a
  second gene with that name.

## Environment

R 4.4.1 (Explorer module `R/4.4.1`) with Bioconductor 3.20 and a Posit Package
Manager CRAN snapshot dated 2025-04-01, installed by `00_install_r441.R` into
`R_LIBS_USER` (set in `00_env_r441.sh`). The full package list is
`environment/jacque/r441_bioc320_packages.tsv`, and every job log ends with
`sessionInfo()`. kallisto 0.48.0 ran from the conda environment `kallisto_48`;
MultiQC 1.26 from Explorer's shared container.

## First-time setup (per account)

Jacque's R 4.4.1 environment (`00_install_r441.R`) covers every package her
original analysis scripts need. The two new figure scripts (`10_fig1D_heatmap.R`,
`11_fig2_volcano.R`) added one dependency she never needed: `ggplot2`.

Jacque's installed library lives in her own `/courses/` space and is not
readable by other accounts, so anyone else running the figure scripts needs
their own copy of `ggplot2`. This is a one-time step per account:

```bash
module load R/4.4.1
mkdir -p $HOME/binf6430_r441_lib
Rscript -e 'install.packages("ggplot2", lib = Sys.getenv("HOME") |> file.path("binf6430_r441_lib"),
             repos = "https://packagemanager.posit.co/cran/__linux__/rhel9/2025-04-01")'
# or: Rscript scripts/project/00c_install_figure_deps.R   (same install, as a script)
```

`10_fig1D_heatmap.R` and `11_fig2_volcano.R` each add `$HOME/binf6430_r441_lib`
to `.libPaths()` ahead of the shared library, so ggplot2 is found there without
changing `R_LIBS_USER` for the original analysis scripts (06–09, 12), which
still default to Jacque's `/courses/` library as before. Set `FIGURE_LIB`
before running either figure script to use a different personal library path.

After this one-time install, `10_fig1D_heatmap.sh` and `11_fig2_volcano.sh`
run normally.

## Notes on the as-run upstream scripts

These are kept unedited as the record of what ran:

- `01_download_fqdump.sbatch` converts already-downloaded `.sra` files; the
  `prefetch` step that downloaded them is not in the repo.
- `03_multiqc_setup.sh` defines the MultiQC alias only; the MultiQC command
  itself is not recorded. The report's own Software Versions section records
  FastQC 0.12.1 and MultiQC 1.26.
- `05_kallisto_quant.sbatch` used 100 bootstraps; these do not affect the counts
  tximport passes to DESeq2.
