# Scripts (Jacque)

Reproduction of the Bloom et al. 2026 (JCI Insight) mouse OVX hypothalamus analysis
(GSE288245): FASTQ download, QC, kallisto, then tximport -> SVA -> DESeq2 ->
comparison to Table S2 -> Hallmark GSEA compared to Table S1.

Decisions are recorded in docs/decision_log.md; dated work notes in docs/jacque/notebook.md.

## R stages (R 4.4.1, rerun from the repo clone)

Environment: Explorer module R/4.4.1, Bioconductor 3.20, CRAN snapshot 2025-04-01.
Package list: environment/jacque/r441_bioc320_packages.tsv (installed with install_r441.R).
Every wrapper sources env_r441.sh, which deactivates conda, loads R, sets paths, and writes
a run record (date, host, job ID, git commit, uncommitted changes, R and library paths)
to the top of the job log. Every R script ends with sessionInfo(). Seed: set.seed(6430).

Submit wrappers from the repo root: `sbatch scripts/jacque/<wrapper>.sh [runs]`.
With no arguments a wrapper runs its original set of runs; with arguments it runs only
those (format below).

| Step | Script | Wrapper | Arguments | Output |
|---|---|---|---|---|
| tximport | tximport_mouse.R | tximport_mouse.sh | none | $OUT_DIR/txi.rds, gene_annot_M30.rds (not in git) |
| SVA (SmartSVA) | sva_mouse.R | sva_mouse.sh | set names | results/deseq2/jacque/r441/sva/sampleTable_SVs_<set>.txt, SV1_diagnostics_<set>.txt |
| Authors' SV1 | authors_sv1.R | authors_sv1.sh | none | sampleTable_SVs_authorsSV1.txt (same folder) |
| DESeq2 + low-count audit | deseq2_mouse.R | deseq2_mouse.sh | set:design | results/deseq2/jacque/r441/DE_<set>_<design>/ (DEtable_<contrast>.txt, DEG_summary.txt, lowcount_audit.txt); dds.rds in $OUT_DIR |
| Comparison to Table S2 | compare_to_paper.R | compare_to_paper.sh | set:design | results/comparisons/jacque/r441/DE_<set>_<design>/comparison_to_paper.txt |
| Hallmark GSEA vs Table S1 | fgsea_mouse.R | fgsea_mouse.sh | set:design:rank | results/fgsea/jacque/r441/DE_<set>_<design>/GSEA_<rank>/; authors' S2: results/fgsea/jacque/r441/paperS2/<rank>/ |

Each step reads the previous step's output: after an upstream change, rerun everything downstream.

Examples:
    sbatch scripts/jacque/sva_mouse.sh allGEO_no97
    sbatch scripts/jacque/deseq2_mouse.sh allGEO_no97:sv1 allGEO_no97:none
    sbatch scripts/jacque/fgsea_mouse.sh allGEO_no97:sv1:stat

### Arguments
- set: `matched` (30 samples: GEO samples in the authors' GitHub sample list), `allGEO` (33),
  `allGEO_no97` (32: allGEO without SRR32153997 / L534_5_S5; Table S1 sensitivity test),
  `authorsSV1` (30 matched samples with the authors' own SV1)
- design: `sv1` (~ SV1 + condition), `none` (~ condition), `batch` (~ batch + condition)
- rank: `stat` (Wald statistic), `lfc` (log2FoldChange); paperS2 runs also `lfc_bm10`, `signp`

### Inputs
- samplekey.txt: one row per SRR (sample, condition, region, batch, animal, in_authors_analysis).
  Not the authors' Mouse/samplekey.txt, which uses library names.
- $DATA_ROOT/paper/: Tables S1 and S2 (jci.insight.207270.sdt1/sdt2.xlsx), Hallmark GMT
  (mh.all.v2023.1.Mm.symbols.gmt)
- Paths are set in env_r441.sh (PROJECT_ROOT, DATA_ROOT, QUANT_DIR, OUT_DIR, R_LIBS_USER);
  any can be overridden by exporting it before sbatch.

## Upstream stages (as run; not rerun from the clone)

| Step | Script | Notes |
|---|---|---|
| FASTQ download | fqdump.sbatch | SRA Toolkit; reads samples.txt |
| FastQC | jc_fastqc_dir.sh | versions that ran: FastQC 0.12.1 (from the MultiQC report) |
| MultiQC | m_qc.sh | sourced, not submitted; MultiQC 1.26 per its report |
| kallisto index | index.sbatch | kallisto 0.48.0; GENCODE vM30 transcripts, headers cut to transcript IDs; k = 31 |
| kallisto quant | quant.sbatch | paired-end, unstranded, 100 bootstraps, 4 threads; reads quant_dirs.txt |
| Mapping rates | mapping_rate.sh | writes qc_mapping.tsv from kallisto run_info.json |

samples.txt and quant_dirs.txt: lists of the 33 SRR accessions used by the download and quant jobs.

## One-off checks and utilities
- check_geo_counts.R: compares the authors' GEO counts file with Table S2 and our txi counts
  (run directly; log in logs/jacque/)
- download_geo_counts.sh: downloads GSE288245_Navarro_counts.txt.gz to $DATA_ROOT/geo/
- check_basemean.R: early test of whether the authors' samples match the GEO 33
  (hard-coded paths; written for the R 4.2.1 setup)
- check_versions.R: records package versions (written for the R 4.2.1 setup; superseded by
  sessionInfo() in each job log)
- collect_gsea.R, nes_heatmap.R: combined GSEA table and NES heatmaps
  (still use pre-r441 result paths; not yet updated)
- install_r441.R: installs the R 4.4.1 library (see Environment)

## Retired
R 4.2.1 container helpers (run_R421.sh, pull_down_r421.sh), install_r421, and
copy_to_repo.sh were removed (decision log entries 2 and 4). They are available at tag
pre-marcus-review.
