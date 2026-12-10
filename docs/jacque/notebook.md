# Jacque -- lab notebook, BINF6430 Final Project
# Bloom et al. 2026 reanalysis
#
#

## 2026-11-27

Context: working through comments from Marcus' 11/16 review ("What I'd do before the final report).

- synced fork with upstream (i-polyak/BINF6430_Final); fast-foraward to 379e549

- Disabled push to upstraem (git remote set-url --push upstream no_phs).

- Deleted untracked scripts/jacque/Rstudio_version/ (Never committed).

- Tagged 78bc39, not 379e549: Marcus' review quotes reports/09_findings_summary.md which 379e549 (11/16) removed.  Confirmed the file is present in the tag.

- History:  my scripts were built and run outside the repo, then copied in later; not all were rerun from the clone.  Originals are scattered:
	/scratch/caldwell.ja/final_project/my_scripts/
	/scratch/caldwell.ja/final_project/kallisto/       (quant.sbatch)
	/scratch/caldwell.ja/final_project/samplekey.txt   (mine: SRR accessions)
  Wrappers tximport_mouse.sh and run_gsea.sh source
  	/scratch/caldwell.ja/final_project/scripts/, which no longer exists.


- Author's repo used for comparison:
	https://github.com/jcbloom/hypo_menopausNavarro.git
	commit commit c220d3566603e50cc9fb91304766115874bd16e7 (2026-06-22)
    local clone: /scratch/caldwell.ja/final_project/src/hypo_menopauseNavarro/
  Their Mouse/samplekey.txt (library names) is not the same file as mine.

- Found in my_scripts/ but not in rep: qdump.sbatch, jc_fastqc_dir.sh,
  m_qc.sh, session_info.txt, R_pkg_versions, install_in_R, start_R421.sh,
  tximport_*.out, earlier sva/deseq2/compare logs (11868xxx).

- Still to locate: samples.txt, index.sbatch, mapping_rate.sh originals.

- diff of kallisto/ originals vs repo:
  index.sbatch, quant.sbatch, fastqc_env.yml, multiqc.yml, kallisto_48.yml identical.
  mapping_rate.sh: repo copy has two lines broken by wrapping during copy-in
  (comment wrapped onto ")l"; jq "@tsv" split). Original parses; it is what
  produced qc_mapping.tsv. Repo copy to be replaced with original.
  => QC version mismatch (yml vs MultiQC report) predates the copy-in.

- found some old notes from building kallisto the first time in the kallisto
  directory, and copied them to docs/jacque/early_notes {log.txt, learning.txt}

- Chose at the time of copying scripts into the repo, not to copy some files 
  from my_Scripts; reasons not recorded

- Renamed original scripts/ folder (now my_scripts/) deliverately, so that
  any wrapper still reference the old location with fail rather than silently
  use an out-of-repo copy.  Stages rerun after the rename (sva, deseq2, compare,
  fgsea) therefore ran from within the repo.  kallisto, tximport and run_gsea
  were not rerun after the rename and still reference the old path.

- File mtimes vs sacct submit times: sva_mouse.R/.sh, authors_sv1.R, fgsea_mouse.sh,
  compare_to_paper.sh, deseq2_mouse.sh all modified before the job that used them
  => committed versions (097c102) are what ran. deseq2_mouse.R mtime is
  2026-11-15 12:25 (after the run) but content unchanged since 097c102 (git status clean).

- 097c102 change to deseq2_mouse.R: input file renamed from
  sampleTable_SVs_<set>_standard.txt to sampleTable_SVs_<set>.txt, following
  removal of the as-written SVA variant (sva_mouse.R, same commit). sva ran
  19:34 and wrote the new names before deseq2 ran at 19:51.

- results/sampleTable_SVs_{matched,allGEO,authorsSV1}.txt written 2026-11-14
  19:35–19:43; no _standard files remain => deseq2 (19:51) read these.
  Provenance of seed-6430 results confirmed: repo scripts at 097c102 are what ran
  for sva, deseq2, compare, fgsea; tximport ran from old folder with scripts
  identical to the repo copies.

- Committed as-ran-recods (16d509f, 89 files) and pushed; opened PR to i-polyak/BINF6430_Final.  mapping_rate.sh mode now 755, and broken copy corrected, matching the orginal run. 

- Merged PR; and notified team that it is there.

### Summary: If you don't document something, it didn't happen. So I have copied all of the log files into the github directory. Addtionally - fixed a bug in a copied script that had an error in it: mapping_rate.sh ; Confirmed provenance of seed-6430 R stages (SVA, DESeq2, comparsion, fgsea), runs with scripts (scripts creation dates were all before runs were done.  for kallisto runs, quant and index files were present, and identical to what is in repo copies, all logs are present and do not report an error.  Tximport; ran from older folder (pre copy into the repo) Confirmed that final run (all items after tximport) were done after the other.   Files involved pushed to github; PR merged; team notified.

## 2026-11-27 (cont.)  Phase B: decision log

- PR #5 (as-ran-records) merged as 482cf4f; started branch decision-log.

- Session timed out while writing decision_log.md; no swap file recovered; rewrote it inside tmux.

- Wrote 4 decision-log entries: docs locations; runs from clone (retire
  copy_to_repo.sh); PROJECT_ROOT/DATA_ROOT; switch to Explorer's standard R.

- Plan: rerun everything from QC onward from the clone; download not rerun.

- tximport 11840148 produced txi.rds (2026-11-12 16:50). Wrapper has a typo'd
  path (final_proect) yet ran; how is unresolved and will be superseded by the rerun.

- fgsea_mouse.sh has the same typo in its --output line; fix in Phase C.

- QC version mismatch (Marcus): multiqc.yml says MultiQC 1.35, fastqc_env.yml says
  FastQC 0.13.0; MultiQC report says 1.26 / 0.12.1. yml files identical to the
  kallisto/ originals, so the mismatch predates the copy-in. m_qc.sh references a
  container — likely QC did not run from these conda envs (not yet confirmed).
  QC rerun from the clone will record versions in the job log.

### Summary: This section created the directory docs/ in our repo, and the file decision_log.md file within that, it also allows creation of subdirectories of that directory with <name> to allow a place for notebooks to exist, and I created mine there.   Lastly it helped me prepare for the next section, which will be to edit all the R scripts, Bash scrips of their hardcoded pathnames, as well as changing my environment to a updated and currrent environment running the installed R on Explorer.

## 2026-11-27

- Decision to use R 4.4.1 which is installed on the system.

- Created list of tools that I will need to get in order to get this going:
	DESeq2 fgsea ggplot2 isva readxl SmartSVA tximport BiocManager:: scales::

- Will install each of these packages into my coureses directory on Explorer, 
as they are less transient than /scratch:  
	/courses/BINF6430.202710/students/caldwell.ja/6430
linked  /home/caldwell.ja/courses/6430

- created script script/jacque/install_r441.R ; then:
1. module load R/4.4.1
2. export R_LIBS_USER=/courses/BINF6430.202710/students/caldwell.ja/6430/final_proj
3. cd to repo root
4. Rscript scripts/jacque/install_r441.R 2>&1 | tee logs/jacque/install_r441_$(date +%Y%m%d).log

- R library installed at /courses/BINF6430.202710/students/caldwell.ja/6430/final_proj/lib/Rlib_r4.4.1_bioc3.20: Bioconductor 3.20, CRAN snapshot 2025-04-01; versions in environment/jacque/r441_bioc320_packages.tsv; log logs/jacque/install_r441_<date>.log.

- BiocManager::valid() returned TRUE (install log line 5040).

- tximport rerun 12199835 COMPLETED run R4.4.1 / tximport 1.34.0; samples tx2gene, genes and matrix dimensions identical to baseline 11840148.  Total counds 1,667,349,112.  Failed attempts 12199171 (old wrapper), 12199621 (wrong path to env file), 12199754 (R library path incorrect).

- sva rerun 12204566 (R 4.4.1, sva 3.54.0, SmartSVA 0.1.3): genes used 42,672 (matched)
  and 43,092 (allGEO), identical to baseline. SV1 vs baseline: matched cor 0.99994,
  max |diff| 0.0065; allGEO cor 1.0000, max |diff| 3.2e-5. Possibly BLAS difference
  (OpenBLAS vs reference BLAS in container).

- authors_sv1.sh was run and our new SV1 agrees to 0.99994.

- DESeq2 -- added check for low counts while we were here -- in each of the
DESeq2 script check, saves a second rerun.  It will record how many p-values
were set to NA (the outlier check), how many DEGs have baseMean below 5 and 
below 1, and how much of DEG's reads sit in a single sample.  will be placed
in a small lowcount_audit.txt next to the DEG summary.
	outputs go:	dds.rds (large) -> OUT_DIR/DE_<run>/	#outside of git
	DE tables:, DEG summary, audit -> results/deseq2/jacque/r441/DE_<run>
							# in repo; next to prior

- deseq2 rerun (R 4.4.1, DESeq2 1.46.0), 7 runs. Genes after filter identical to
  baseline (42,165 for 30-sample sets; 42,559 for 33).

- Protein-coding DEGs identical to baseline for allGEO_none, allGEO_batch,
  authorsSV1_sv1. Differ by 1–2 genes only for runs using recomputed SV1
  (matched_sv1: 17/58/24/42 vs 17/57/24/44; allGEO_sv1: 23/78/37/57 vs 22/78/37/57).

- Low-count audit: SV1 designs have 0 NA p-values (Cook's outlier check inactive)
  and most DEGs have baseMean < 5; factor designs have 31–88 NA p-values and
  0–2 low-count DEGs. Supports Marcus's explanation of fragile DEG counts. 

- compare_to_paper rerun 12205250: comparison tables identical to baseline for
  matched_none, matched_batch, allGEO_non, allGEO_batch, authorsSV1_sv1.
  matched_sv1 and allGEO_sv1 differ only in 3rd decimal of correlations
  (max 0.004) and by 1-2 DEGs, consistent with SV1 recomputation.

- fgsea rerun 12206417 (fgsea 1.32.4, dedup 18 entries/contrast), 18 runs.
  Stat ranking: NES Spearman vs Table S1 within ~0.01 of baseline; sig counts ±1–2
  (largest: allGEO_sv1 POA_14d 5 -> 9).
  paperS2 (identical input) isolates version+dedup effect: NES Spearman shifts
  <= 0.015 for stat/signp/lfc_bm10; borderline sig calls moved (lfc_bm10
  PH_4m_vs_intact 2 -> 11).
  LFC ranking: larger shifts in a few comparisons (allGEO_sv1 PH_4m_vs_14d
  0.688 -> 0.593; POA_14d 0.362 -> 0.263); still ~0 significant pathways.
  PH 14d split between GitHub-set runs (0.86–0.90) and GEO-set runs/Table S2
  (0.47–0.60) unchanged.

- Evidence: results/comparisons/jacque/r441/comparison_diff_vs_baseline.txt
	results/fgsea/jacque/r441/gsea_summary_diff_vs_baseline.txt

### Summary: 
#### What was done
* Full R pipeline was rerun from the repo clone under R 4.41/Bioconductor 3.20
(Explorer module plus a dated CRAN snapshot): tximport -> SVA -> authors'SV1->DESeq2 (7 runs) -> comparison to Table 2 -> fgsea (18 runs).
* See Rerun environment for version numbers and parameters below.
* Every job logs its commit hash, enviornment and sessionInfo().
* Download, QC and kallisto where not rerun (decision_log entry). The R stages used the existing kallisto output.

#### Rerun environment and parameters (R 4.4.1)

##### Environment (R stages)

| Item | Version |
|---|---|
| R | 4.4.1 (Explorer module `R/4.4.1`, Rocky Linux 9.3) |
| Bioconductor | 3.20 (BiocManager 1.30.25) |
| CRAN | Posit Package Manager snapshot, 2025-04-01 (RHEL9) |
| tximport | 1.34.0 (with rhdf5 2.50.2) |
| SmartSVA / isva / sva | 0.1.3 / 1.9 / 3.54.0 (RSpectra 0.16-2) |
| DESeq2 | 1.46.0 |
| fgsea | 1.32.4 (data.table 1.17.0) |
| readxl | 1.4.5 |

Full list: `environment/jacque/r441_bioc320_packages.tsv`; `sessionInfo()` at the end of each job log.

##### Parameters, by tool

| Tool | Input | Parameters |
|---|---|---|
| tximport | kallisto `abundance.h5`, 33 samples | `type = "kallisto"`, `ignoreAfterBar = TRUE`, other arguments default (`countsFromAbundance = "no"`); tx2gene from GENCODE vM30 GTF transcript lines, versioned IDs (149,419 transcripts, 56,691 genes) |
| SVA (SmartSVA) | `txi$counts` (unrounded), `rowSums > 1`, `log2(counts + 1)` | full model `~ condition`, null `~ 1`; n.sv = `EstDimRMT(residuals)$dim + 1` (= 19); `smartsva.cpp(B = 1000, alpha = 1)`; `set.seed(6430)`; sets: matched (30), allGEO (33) |
| Authors' SV1 | authors' GitHub `sampleTable_SVs.txt` (repo commit `c220d35`) | mapped library name to SRR via `metadata/sample_mapping_GSE288245.tsv`; 30 shared samples |
| DESeq2 | `DESeqDataSetFromTximport()` | designs `~ SV1 + condition`, `~ condition`, `~ batch + condition`; prefilter `rowSums(counts(dds)) > 1`; `DESeq()` defaults (Wald, parametric fit, default Cook's and independent filtering); `results(alpha = 0.05)`, 6 contrasts; DEG = `padj < 0.05` |
| Comparison to paper | Table S2 (`jci.insight.207270.sdt2.xlsx`), version-stripped Ensembl IDs | Spearman and Pearson for baseMean, log2FC, Wald stat; LFC Pearson also at paper baseMean ≥ 10; protein-coding DEG overlap vs `padj < 0.05` and vs `significant = "yes"` |
| fgsea | `mh.all.v2023.1.Mm.symbols.gmt` (50 Hallmark sets) | protein-coding genes with a symbol; rankings `stat`, `lfc` (paperS2 also `lfc_bm10`, `signp`); one entry per symbol, largest \|score\| (18 dropped per contrast); `fgsea(eps = 0, minSize = 15, maxSize = 500)`; `set.seed(6430)` before each call; compared to Table S1 (`sdt1.xlsx`), names matched by `adist()` (`pathway_name_map.txt`) |

##### Upstream (not rerun; R 4.4.1 stages used these outputs)

#### Upstream (not rerun; R 4.4.1 stages used these outputs)

| Tool | Version / setting | Source |
|---|---|---|
| kallisto | 0.48.0, build h15996b6_2 | Marcus's review; `environment/jacque/kallisto_48.yml`; `run_info.json` ("kallisto_version") |
| Index | `kallisto index -i gencode.vM30.k31.idx gencode.vM30.transcripts.clean.fa.gz` (default k = 31; headers cut to transcript IDs); 897,905 contigs / 123,081,114 k-mers | `scripts/jacque/index.sbatch`; `logs/jacque/kallisto/kal_index_*.out` |
| Quantification | `kallisto quant -i gencode.vM30.k31.idx -b 100 -t 4 <R1> <R2>`: paired-end, unstranded (no strand option), 100 bootstraps, 4 threads | `results/jacque/kallisto/<SRR>/run_info.json` ("call") |
| FastQC / MultiQC | 0.12.1 / 1.26 | MultiQC report (not the yml files) |

#### What matched the R 4.2.1 baseline exactly
* tximport: samples, transcripts, genes, matrix dimentions
* Genes used for SVA (42,672/43,092), and genes after the DESeq2 filter (42,165/42,559).
* Authors' SV1 correlations, to the third decimal.
* DESeq2 DEG counts and every comparison-to-paper number, for all runs whose
inputs didn't change: matched_none, matched_batch, allGEO_none, allGEO_batch, authorsSV1_sv1

#### What differed, and why
* Recomputed SV1: correlation 0.99994 (matched) and 1.00000 (allGEO) with the
baseline.   Cause of the tiny different unconfirmed.
* Runs using recomputed SV1:DEG counts differ by 1-2 genes, and correlations with Table S2 move in the third decimal.
* fgsea: version 1.22 -> 1.32 required deduplicating gene symbols (18 per
contrast).  Stat-ranking NES Separman stays within about 0.01. The LFC ranking
moved more in a few comparisons, and borderline significance calls shifted.  The paperS2 runs (identical input) isolate this version effect.

#### What it shows
* Change the software enivonment changed nothing that didn't trace back to a
specific identifiable cuase (SV1 recomputation, fgsea's duplicate rule).  This
is Marcus's "cake" point demonstrated.
* The low-count audit confirms Marcus's explanation of fragile DEG counts.  
SV1 designs have 0 NA p-values (Cook's check off), and most DEGs have 
baseMean below 5.  Factor designs have 31-88 NA p-values and almost no-low
count DEGs.
* The findings about the authors' materials hold under the new environment: the
GEO sample set matches Table S2 better than the GitHub set does, the LFC 
ranking still find about 0 significant pathways, anmd the PH14d split between
sample sets is unchanged.

#### Evidence files
* results/comparisons/jacque/r441/comparison_diff_vs_baseline.txt
* results/fgsea/jacque/r441/gsea_summary_diff_vs_baseline.txt
* The lowcount_audit.txt in each results/deseq2/jacque/r441/DE_*/ folder
* Job logs in logs/jacque/ (tximport12199835, sva12204566, authors_sv1 12204808, deseq2 12205025 (corrected 2026-11-29; originally recorded as 12220525), compare 12205250, fgsea 12206417)

#### Open items (stated not conculuted)
* allGEO_none agrees with Table S2 slightly better than allGEO_sv1 on stat Spearman.
* The PH 14d hypothesis, which is the test that is still to run (removing SRR32153997 from the list).

## 2026-11-27 Sensitivity test: Table S1 PH 14d hypothesis (Marcus item 9)

### Before running
- **Hypothesis:**  (Marcus's prediction). Table S1's PH 14-day results came
from the GitHub (30 sample files) sample set, which doesn't inlcude L534_5_s5.  Table 2 came from the 33 GEO samples.  If so, removing SRR32153997 should move the two PH14-day comparisons (PH14d vs intact, PH 4 mo vs 14d) twoard Table S1, while the other four comparisons stay put. 
- **My extension of this**: stated as testable (add).  SR32153997 is distorting SV1. We can test this by comparing the new SV1's R^2 with region, condition and batch against allGEO's (0.698/0.754/0.003).
- **The baseline table** (stat ranking, NES Spearman with Table S1)
| Run | PH 14d vs intact | PH 4mo vs 14d |
|---|---|---|
| matched (GitHub set): sv1 / none / batch | 0.900 / 0.869 / 0.859 | 0.960 / 0.980 / 0.969 |
| allGEO (33): sv1 / none / batch | 0.600 / 0.492 / 0.467 | 0.815 / 0.823 / 0.766 |
| authors' Table S2 (paperS2) | 0.46 | 0.789 |
- **Why:** SR32153997; the SV1 of this particular sample is 0.415 which is different from the ranges of the others. It also has the lowest pseudoalignment rate and a GC warning.
- **Test Design:**  Remove the dataset from the test design and rerun the
the data set.  
- **Related Check:** Download GSE288245_Navarro_counts.txt.gz
- **What counts as a result** For the first part (Marcus's hypothesis) -- as stated above, a movement towards the results in Table S1 in the PH 14d vs intact, PH4 mo vs 14d), while all comparisons stay the same.  Threshold for moving twoards the GiHub-set range (0.86-0.90) and (0.95-0.98), my threshold would be a conservative 0.2 increase from prior, and the others staying the same would be less than 0.05. 

### Download Related Check
- script/jacque/download_geo_counts.sh # for downloading
- logs/jacque/download_geo_counts_20261127.log
- stored locally on /scratch/caldwell.ja/final_project/geo (path corrected 11-29; orginially recorded as /scratch/caldwell.ja/6430/final_project/geo)
- Observations:  files is txt.gz file; data rows 42823 (genes); 34 columns in header; with header being gene_id.
columns in header: 34
header:
gene_id
L16_5444_S2 L16_5445_S3 L16_5446_S4 L16_5447_S5 L16_5448_S6 L16_5449_S7 L16_5450_S8
L16_5451_S9 L16_5453_S11 L16_5454_S12 L16_5455_S13 L16_5456_S14 L16_5457_S15 L16_5458_S16 L16_5459_S17 L16_5460_S18 L534_10_S10 L534_11_S11 L534_12_S12 L534_13_S13 L534_14_S14 L534_15_S15 L534_16_S16 L534_17_S17 L534_18_S18 L534_1_S1 L534_2_S2 L534_4_S4 L534_5_S5 L534_6_S6 L534_7_S7 L534_8_S8 L534_9_S9 L534_8_S8 L534_9_S9 data rows: 42823

### Sensitivity Check
- First make sure everything is in github, and merge branch, so we can created sensitivity test on a branch.
- Upstream main moved from 482cf4f to 1b9966b (this is the merge commit for the PR)
- I am now working on the no97-test branch. (Fork main syned to 1b9966b, and no97-test fast-forwarded onto it.
- Pre-run commit f9848f7 contains the plan, thresholds, decision-log entry, and the GEO download script and log.  It was pushed to origin/no97-test before any no97 run.

- Changed sva_mouse.sh and sva_mouse.R to use a new set allGEO_no97; committed as 37db458
- Ran SVA via sbatch on Explorer via job-id 12225914

### SVA run: allGEO_no97

- Job 12225914 (2026-11-28), commit 37db458, no uncommitted changes in scripts/jacque
- Ran allGEO_no97 only; matched and allGEO not rerun (no regression diff)
- R 4.4.1; sva 3.54.0, SmartSVA 0.1.3, isva 1.9, RSpectra 0.16-2
- BLAS: reference (libRblas.so); LAPACK: FlexiBLAS OpenBLAS-OpenMP, LAPACK 3.9.0
- Outputs: results/deseq2/jacque/r441/sva/sampleTable_SVs_allGEO_no97.txt,
  SV1_diagnostics_allGEO_no97.txt

| | matched (30) | allGEO (33) | allGEO_no97 (32) |
|---|---|---|---|
| Genes used for SVA | 42,672 | 43,092 | 42,907 |
| n.sv | 19 | 19 | 19 |
| SV1 R²: batch | 0.003 | 0.003 | 0.003 |
| SV1 R²: region | 0.751 | 0.698 | 0.768 |
| SV1 R²: condition | 0.811 | 0.754 | 0.813 |

matched/allGEO R² from earlier diagnostics; R 4.4.1 rerun reproduced allGEO SV1 at r = 1.0000.

SV1 mean by condition (allGEO_no97):

| PH_14dOVX | PH_4mOVX | PH_intact | POA_14dOVX | POA_4mOVX | POA_intact |
|---|---|---|---|---|---|
| 0.152 | 0.183 | 0.154 | -0.183 | -0.078 | -0.181 |

- Caveat: removing SRR32153997 (SV1 = 0.415 in allGEO) lowers within-group
  spread, which raises R² by itself.
- Interpretation: SV1 for allGEO_no97 is the same kind of variable as before, it still mostly reflects region and condition (R^2 0.868 and 0.813), and batch is still near zero (0.003).   The R^2 values went up slkightly compared with allGEO.  Part of that rise is expected simply because an extreme sample was removed.  So, removing SR32153997 didn't change what SV1 represents.  These numbers don't show in the sample distorting SV1.  What is still open: the main test, whether the PH 14-day comparisons move toward Table S1.  Pending DESeq2/fgsea.

- Scripts for changes needed for DESeq2 committed as 3fbc5f3; ran fal3b50 plus uncommitted edits; committed afterward as 3fbc5ff3

### DESeq2 run: allGEO_no97

- Job 12226424 (2026-11-28), COMPLETED, 5 min, exit 0
- Ran from fa13b50 plus uncommitted edits to deseq2_mouse.R (comment only) and
  deseq2_mouse.sh (set:design loop); committed afterward as 3fbc5f3
- R 4.4.1, DESeq2 1.46.0
- BLAS: reference (libRblas.so); LAPACK: reference (libRlapack.so), 3.12.0
- 32 samples; genes after rowSums > 1 filter: 42,383 (allGEO: 42,559)
- Outputs: results/deseq2/jacque/r441/DE_allGEO_no97_{sv1,none,batch}/

Protein-coding DEGs (padj < 0.05), PH 14d / PH 4mo / POA 14d / POA 4mo vs intact:

| Design | allGEO (33) | allGEO_no97 (32) |
|---|---|---|
| sv1 | 23 / 78 / 37 / 57 | 15 / 80 / 26 / 60 |
| none | 2 / 30 / 7 / 31 | 1 / 41 / 5 / 40 |
| batch | 4 / 47 / 8 / 43 | 2 / 94 / 9 / 62 |

Reference counts: Figure 2 (significant column) 13 / 82 / 14 / 70;
Table S2 at padj < 0.05: 26 / 101 / 27 / 77.

Low-count audit (allGEO_no97):

| Design | NA p-values | DEGs with baseMean < 5 |
|---|---|---|
| sv1 | 0 | most (28–92 per contrast, all types) |
| none | 31 | 0–1 |
| batch | 39 | 0–1 |

- PH 4mo vs intact changed most (batch 47 -> 94; none 30 -> 41), though the
  removed sample is PH 14d.
- Possible explanation (untested): one unusual sample inflates dispersion
  estimates across all genes; removing it raises power everywhere. Check:
  compare dispersions() between allGEO and allGEO_no97 dds.rds.
- Interpretation: Changes possibly significant between PH 4mo vs intact, batch and none.  Will need to check dispersion rates.

- github: pushed as d92824a  DE tables added about 38 MB, which is in line with how the other r441 runes are stored and well under GitHubs per-file limits.

- next up compare_to_paper.sh and compare_to_paper.R.


### compare_to_paper run: allGEO_no97

- Changes to compare_to_paper.sh were committed and pushed as 465e842

- Job 12226843 (2026-11-28), COMPLETED, 35 s, exit 0; commit 465e842
- Job 12226841 cancelled: typo in submit command (allGEO_no97:sv instead of sv1)
- Compared against Table S2 (jci.insight.207270.sdt2.xlsx); 42,328 genes shared;
  baseMean Spearman 0.999 for every contrast
- Outputs: results/comparisons/jacque/r441/DE_allGEO_no97_{sv1,none,batch}/comparison_to_paper.txt

Agreement with Table S2 (sv1 / none / batch):

| Contrast | stat Spearman | LFC Spearman | LFC Pearson (paper baseMean ≥ 10) |
|---|---|---|---|
| PH 14d vs intact | 0.752 / 0.754 / 0.700 | 0.761 / 0.761 / 0.739 | 0.769 / 0.614 / 0.627 |
| PH 4mo vs intact | 0.886 / 0.903 / 0.901 | 0.856 / 0.860 / 0.855 | 0.751 / 0.644 / 0.729 |
| POA 14d vs intact | 0.912 / 0.917 / 0.882 | 0.906 / 0.909 / 0.890 | 0.590 / 0.583 / 0.602 |
| POA 4mo vs intact | 0.906 / 0.879 / 0.829 | 0.890 / 0.894 / 0.870 | 0.647 / 0.644 / 0.699 |
| PH 4mo vs 14d
Protein-coding DEG overlap (ours / shared with Table S2 padj < 0.05 / shared with significant = yes):

| Contrast | sv1 | none | batch |
|---|---|---|---|
| PH 14d vs intact | 15 / 6 / 5 | 1 / 1 / 1 | 2 / 1 / 1 |
| PH 4mo vs intact | 80 / 49 / 46 | 41 / 34 / 34 | 94 / 51 / 51 |
| POA 14d vs intact | 26 / 16 / 13 | 5 / 5 / 5 | 9 / 8 / 8 |
| POA 4mo vs intact | 60 / 33 / 32 | 40 / 33 / 32 | 62 / 43 / 43 |
| PH 4mo vs 14d | 22 / 14 / 13 | 9 / 7 / 7 | 25 / 19 / 19 |
| POA 4mo vs 14d | 28 / 10 / 8 | 11 / 8 / 8 | 20 / 12 / 12 |

Table S2 reference counts (padj < 0.05 / significant = yes): 26/13, 101/82, 27/14, 77/70, 43/35, 26/15.

- Comparison with allGEO r441 values: not yet lined up
- Interpretation: pending comparison with prior comparisons

### Comparison to Table S2: allGEO (33) vs allGEO_no97 (32)

Source: results/comparisons/jacque/r441/DE_allGEO_{sv1,none,batch}/ and
DE_allGEO_no97_{sv1,none,batch}/comparison_to_paper.txt.
Genes shared with Table S2: allGEO 42,500; allGEO_no97 42,328. baseMean Spearman 0.999 for all.

Wald stat Spearman with Table S2 (allGEO → allGEO_no97):

| Contrast | sv1 | none | batch |
|---|---|---|---|
| PH 14d vs intact | 0.876 → 0.752 | 0.909 → 0.754 | 0.904 → 0.700 |
| PH 4mo vs intact | 0.896 → 0.886 | 0.902 → 0.903 | 0.901 → 0.901 |
| POA 14d vs intact | 0.909 → 0.912 | 0.917 → 0.917 | 0.891 → 0.882 |
| POA 4mo vs intact | 0.813 → 0.906 | 0.879 → 0.879 | 0.841 → 0.829 |
| PH 4mo vs 14d | 0.973 → 0.802 | 0.985 → 0.846 | 0.980 → 0.803 |
| POA 4mo vs 14d | 0.764 → 0.794 | 0.948 → 0.948 | 0.940 → 0.936 |

LFC Spearman with Table S2 (allGEO → allGEO_no97):

| Contrast | sv1 | none | batch |
|---|---|---|---|
| PH 14d vs intact | 0.839 → 0.761 | 0.869 → 0.761 | 0.863 → 0.739 |
| PH 4mo vs intact | 0.855 → 0.856 | 0.859 → 0.860 | 0.854 → 0.855 |
| POA 14d vs intact | 0.900 → 0.906 | 0.908 → 0.909 | 0.891 → 0.890 |
| POA 4mo vs intact | 0.838 → 0.890 | 0.894 → 0.894 | 0.873 → 0.870 |
| PH 4mo vs 14d | 0.965 → 0.859 | 0.981 → 0.874 | 0.973 → 0.852 |
| POA 4mo vs 14d | 0.824 → 0.846 | 0.949 → 0.949 | 0.939 → 0.938 |

Protein-coding DEGs (allGEO → allGEO_no97); Table S2 padj < 0.05 in brackets:

| Contrast | sv1 | none | batch |
|---|---|---|---|
| PH 14d vs intact [26] | 23 → 15 | 2 → 1 | 4 → 2 |
| PH 4mo vs intact [101] | 78 → 80 | 30 → 41 | 47 → 94 |
| POA 14d vs intact [27] | 37 → 26 | 7 → 5 | 8 → 9 |
| POA 4mo vs intact [77] | 57 → 60 | 31 → 40 | 43 → 62 |
| PH 4mo vs 14d [43] | 41 → 22 | 21 → 9 | 47 → 25 |
| POA 4mo vs 14d [26] | 30 → 28 | 6 → 11 | 14 → 20 |

Observations:
- Removing SRR32153997 lowers agreement with Table S2 for the two contrasts that
  include the PH 14d group (stat Spearman about 0.88–0.99 → 0.70–0.85, all designs).
- The four contrasts without the PH 14d group are essentially unchanged under the
  none and batch designs (within 0.012). Under sv1, POA 4mo vs intact (0.813 → 0.906)
  and POA 4mo vs 14d (0.764 → 0.794) also moved, which tracks the recomputed SV1.
- Caveat: dropping a sample from a group changes the contrasts that use that group
  by itself, so some drop is expected; the size of the drop is the informative part.
- Independent fact: the GEO counts file (GSE288245_Navarro_counts.txt.gz) includes
  L534_5_S5 (SRR32153997).
- Expected direction: Table S2 includes SRR32153997, so removing it should lower
  agreement with S2 for the PH 14d contrasts and leave the others unchanged.
  Observed: yes. The hypothesis itself (improved agreement with Table S1) is
  tested at the fgsea step.

- Interpretation: this run was consisten with our expectations of this run, but we are still waiting to see what the comparison to the 30sample test (github samples).


### fgsea run: allGEO_no97 (Table S1 test)

- Job 12227045 (2026-11-28), COMPLETED, 57 s, exit 0; commit 0aae92a
- Runs: allGEO_no97 × {sv1, none, batch} × {stat, lfc}
- Outputs: results/fgsea/jacque/r441/DE_allGEO_no97_{sv1,none,batch}/GSEA_{stat,lfc}/

NES Spearman with Table S1, stat ranking (allGEO → allGEO_no97):

| Contrast | sv1 | none | batch | matched (GitHub set) sv1 / none / batch |
|---|---|---|---|---|
| PH 14d vs intact | 0.600 → 0.823 | 0.492 → 0.844 | 0.467 → 0.825 | 0.900 / 0.869 / 0.859 |
| PH 4mo vs 14d | 0.815 → 0.962 | 0.823 → 0.981 | 0.766 → 0.965 | 0.960 / 0.980 / 0.969 |
| PH 4mo vs intact | 0.958 → 0.963 | 0.953 → 0.955 | 0.959 → 0.959 | |
| POA 14d vs intact | 0.653 → 0.673 | 0.681 → 0.689 | 0.693 → 0.678 | |
| POA 4mo vs intact | 0.847 → 0.845 | 0.762 → 0.750 | 0.743 → 0.740 | |
| POA 4mo vs 14d | 0.696 → 0.497 | 0.872 → 0.872 | 0.858 → 0.827 | |

Significant pathways (padj < 0.05), stat ranking, allGEO_no97 sv1 / none / batch
(ours / paper / both):

| Contrast | sv1 | none | batch |
|---|---|---|---|
| PH 14d vs intact | 9 / 4 / 4 | 7 / 4 / 4 | 12 / 4 / 3 |
| PH 4mo vs 14d | 24 / 19 / 16 | 23 / 19 / 16 | 25 / 19 / 17 |

NES Spearman with Table S1, lfc ranking (allGEO → allGEO_no97):

| Contrast | sv1 | none | batch |
|---|---|---|---|
| PH 14d vs intact | 0.474 → 0.674 | 0.546 → 0.645 | 0.547 → 0.670 |
| PH 4mo vs 14d | 0.593 → 0.852 | 0.766 → 0.873 | 0.796 → 0.855 |

- lfc ranking: still 0–2 significant pathways per contrast.

Observations:
- Both PH 14d contrasts rose in all three designs. PH 4mo vs 14d (0.962–0.981)
  falls within the matched range (0.960–0.980). PH 14d vs intact (0.823–0.844)
  rose by 0.22–0.36 but stays below the matched range (0.859–0.900).
- The other four contrasts: none design within 0.012; batch within 0.031;
  sv1 within 0.02 except POA 4mo vs 14d (0.696 → 0.497), which tracks the
  recomputed SV1. The none design has no SV1, so it isolates the effect of
  the sample alone.
- Matched still differs from allGEO_no97 in its PH/POA intact controls, so an
  exact match was not expected.
- Against pre-run thresholds: I expeded the PH increases to be 0.2; and that the others would stay within 0.05 of the prior.
- Interpretation:  One of the two PH 14-day comparisons cleared the bar, and the other fell just short. The others stayed put except for under the SV1 design.
The +0.20 threshold didn't account for a ceiling on PH 4mo vs 14d, but this is
an observation made after the run.

### no97 sensitivity test: complete

- Branch no97-test; final commit 9447f4b (pushed to fork; not yet merged upstream)
- Pre-run plan and thresholds committed first (f9848f7)
- Stages and jobs: SVA 12225914, DESeq2 12226424, compare_to_paper 12226843
  (12226841 cancelled, typo), fgsea 12227045
- Result against pre-run thresholds:
  - PH 14d vs intact: met in all three designs (+0.22 to +0.36)
  - PH 4mo vs 14d: not met in any design (+0.15 to +0.20); ceiling noted after the run
  - Other four contrasts within 0.05: met under none and batch; sv1 exception
    (POA 4mo vs 14d) tracks the recomputed SV1
- Still to do: PR to upstream; notify team; write interpretation

### Interpretation from results done 11/28/2026
#### Interpretation

- Removing SRR32153997 (L534_5_S5) moved our results toward Table S1 for both
  contrasts that use the PH 14d group, in all three designs (stat ranking:
  PH 14d vs intact +0.22 to +0.36; PH 4mo vs 14d +0.15 to +0.20). The same removal
  moved the same two contrasts away from Table S2. The four contrasts that don't use
  the PH 14d group were essentially unchanged against both tables (none and batch
  designs).
- That opposite movement is the key observation. It is what we'd expect if Table S2
  came from an analysis that included L534_5_S5 (the authors' GEO counts file does
  include it) and Table S1's PH 14d results came from an analysis that did not, as
  in the authors' GitHub sample set.
- Status: the hypothesis that two supplementary tables from the same paper were built
  on different sample sets moves from "untested" to "supported". It is not proven:
  without the authors' GSEA code or sample list for Table S1, other explanations
  can't be ruled out.
- Against the pre-run thresholds the result is partial: PH 14d vs intact cleared
  +0.20 in every design; PH 4mo vs 14d did not (ceiling noted after the run);
  stability held for none and batch but not sv1, where the change tracks the
  recomputed SV1.
- PH 14d vs intact (0.82–0.84) still falls short of the GitHub-set runs (0.86–0.90).
  The GitHub set also differs in its PH intact controls, which this test did not
  change; that may account for the gap (untested).
- SV1 without the sample kept the same character (region/condition, not batch), so
  the sample's effect on Table S1 agreement does not run through SV1.


### Gm28040 / Kiss1 strand check (Marcus item 9)

Source: /scratch/caldwell.ja/final_project/refs/gencode.vM30.annotation.gtf.gz (gene rows)

| Gene | Chr | Start | End | Strand |
|---|---|---|---|---|
| Gm28040 (entry 1) | chr1 | 133,237,565 | 133,257,460 | + |
| Gm28040 (entry 2) | chr1 | 133,237,565 | 133,257,639 | + |
| Kiss1 | chr1 | 133,249,613 | 133,257,639 | + |

- Same strand: Kiss1 lies within the Gm28040 span; Kiss1's end matches Gm28040
  entry 2's end (133,257,639).
- Strand information cannot separate reads between these two genes, so
  stranded vs unstranded quantification should not change how reads are split
  between Gm28040 and Kiss1. Their split depends on transcript structure (kallisto's EM),
  not strand.
- So for the paper's headline gene, the --rf-stranded run is not expected to
  matter. It could still matter for antisense-overlapping genes elsewhere.
- Two gene rows named Gm28040: gene IDs not yet checked.

- ran the command: `zcat /scratch/caldwell.ja/final_project/refs/gencode.vM30.annotation.gtf.gz | awk -F'\t' '$3=="gene" && $9 ~ /gene_name "Gm28040";/' | grep -o 'gene_id "[^"]*"\|gene_type "[^"]*"'
gene_id "ENSMUSG00000115958.2"
gene_type "protein_coding"
gene_id "ENSMUSG00000098306.10"
gene_type "protein_coding"`

| Gene ID | Type | Chr | Start | End | Strand |
|---|---|---|---|---|---|
| ENSMUSG00000115958.2 | protein_coding | chr1 | 133,237,565 | 133,257,460 | + |
| ENSMUSG00000098306.10 | protein_coding | chr1 | 133,237,565 | 133,257,639 | + |
| Kiss1 (ID not printed) | | chr1 | 133,249,613 | 133,257,639 | + |

- Two distinct GENCODE vM30 genes are both named Gm28040; both overlap Kiss1 on the same strand.
- ENSMUSG00000098306 shares its end coordinate with Kiss1.

- Now we need to check to see which of the two IDs the paper's headline gene.
- Ran the `grep -E "ENSMUSG00000115958|ENSMUSG00000098306|Kiss1" results/deseq2/jacque/r441/DE_allGEO_sv1/DEtable_PH_4mOVX_vs_intact.txt | cut -f1-3,6-8
ENSMUSG00000035773.7	241.501308007968	-0.0414857017667057	0.857441680120607	Kiss1r
ENSMUSG00000098306.10	1.81476729682783	0.600532921549831	0.763744129489665	Gm28040
ENSMUSG00000115958.2	67.7703204216394	3.3387828900549	9.75245911057282e-12	7.98182514013209e-09	Gm28040
ENSMUSG00000116158.2	2.10567944706111	2.51765678378152	0.220642040730979	Kiss1
`
Gm28040 / Kiss1 in our allGEO_sv1 run, PH 4mo vs intact (R 4.4.1):

| Gene ID | Name | baseMean | log2FC | padj |
|---|---|---|---|---|
| ENSMUSG00000115958.2 | Gm28040 | 67.8 | 3.34 | 8.0e-09 |
| ENSMUSG00000098306.10 | Gm28040 | 1.8 | 0.60 | not significant |
| ENSMUSG00000116158.2 | Kiss1 | 2.1 | 2.52 | not significant |

- The significant Gm28040 is ENSMUSG00000115958, which overlaps Kiss1
  (chr1:133,249,613–133,257,460) on the same strand.
- Kiss1 itself has very few reads (baseMean 2.1).
- Same-strand overlap means strand can't separate reads between Gm28040 and
  Kiss1; their split rests on kallisto's EM over transcript structure.
- Still to confirm: the Gm28040 gene ID used in Table S2.
- NB:the grep also matched Kiss1r, but it's a different gene, so I ignored it.

Table S2 (PH4mOVXvsPHintact) vs our allGEO_sv1 run:

| Gene ID | Name | Paper baseMean / log2FC / padj / significant | Ours baseMean / log2FC / padj |
|---|---|---|---|
| ENSMUSG00000115958 | Gm28040 | 64.0 / 3.71 / 3.2e-16 / yes | 67.8 / 3.34 / 8.0e-09 |
| ENSMUSG00000098306 | Gm28040 | 1.8 / 1.12 / 1.0 / no | 1.8 / 0.60 / ns |
| ENSMUSG00000116158 | Kiss1 | 2.4 / 0.69 / 1.0 / no | 2.1 / 2.52 / ns |

- The paper's headline Gm28040 is ENSMUSG00000115958; our run finds the same gene
  significant, in the same direction.
- It overlaps Kiss1 on the same strand (+), so stranded vs unstranded
  quantification cannot change how reads are split between them.
- Kiss1 itself is barely expressed in both analyses (baseMean ~2).
- Conclusion for item 9: the strand check is done; the --rf-stranded run is not
  needed for the headline gene.


### 2026-11-29; GEO counts evaluation using the count matrix from the author's deposit with GEO.

Three steps will be to:
1. Row count.  Does the files 42,823 match Table S2's number of genes?
2. Values.  Are they whole numbers (counts) or fractional (kallisto estimates)?
3. Agreement. How closely do they match your txi$counts for the same smaples?

- File for GEO counts was not where it was supposed to be, we need to update that in the documentation.
- /scratch/caldwell.ja/final_project/geo/GSE288245_Navarro_counts.txt.gz

- Script: scripts/jacque/check_geo_counts.R, commit 3257110 (clean); log
  logs/jacque/check_geo_counts_20261129.log. First run (ac27957) matched on Ensembl
  IDs and found nothing: the file's gene_id column holds gene symbols.
- File: /scratch/caldwell.ja/final_project/geo/GSE288245_Navarro_counts.txt.gz
  (notebook path with /6430/ was wrong)

1. Rows and genes
- 42,824 rows, 33 samples. Table S2 also has 42,824 rows (earlier "42,823" was a miscount).
- Same gene set as Table S2: 1,368 duplicated names in both; the only mismatch is
  one row with a missing name (blank in GEO, NA in S2).

2. Values: not raw counts
- Not whole numbers; no zeros; minimum 9.94.
- Median-of-ratios size factors 0.975–1.000, so the columns are already normalized.
- Column totals 44.4M–72.9M (median 50.1M).

3a. vs Table S2 baseMean (41,456 uniquely named genes)
- Spearman 0.9991; GEO values are ~4.08× Table S2 baseMean (median ratio).

3b. vs our txi$counts (39,491 shared genes, all 33 samples matched)
- Spearman 0.978–0.990 per sample; essentially no genes within ±1 of our counts.
- Sum ratio GEO/ours 0.73–1.72 per sample; L534_5_S5 (SRR32153997) is the extreme:
  1.72 (lowest Spearman, 0.9783).

Observations:
- The file is the GEO 33-sample set, with the same gene universe as Table S2.
- Its values are normalized, not raw counts, so it can't serve as an independent
  raw-count check of our quantification.
- Not explained: the ~4× scale relative to Table S2 baseMean, and the absence of
  zeros (minimum 9.94). Not documented on GEO as far as checked.
- Interpretation:

### 2026-11-29 (cont.)  Merge, READMEs

- PR #8 (no97-test) approved and merged upstream as 18b4b8b; fork synced on GitHub; pulled
pulled to Explorer (main at 18b4b8b)
- Branch readme-updates from main:
 - scripts/jacque: one README.md for the R 4.4.1 pipeline (wrappers, set:design[:rank]
    arguments, outputs, upstream as-ran stages, one-off checks, retired scripts);
    readme.md removed (listed after_kallisto_backup.sh, not in repo). Usage comments
    fixed: deseq2_mouse.R (allGEOno_97 -> allGEO_no97), fgsea_mouse.R (added allGEO_no97). 315b69d
  - results/{deseq2,comparisons,fgsea}/jacque READMEs: "Current results: r441/" section
    added at top; existing text labeled baseline (R 4.2.1). d8576f8 replaced the
    baseline text by mistake; restored in 0b91b94 (diff vs original: insertions only).
  - Removed empty stray folder results/comparisons/jacque/r441/DE_allGEO_no97_sv
    (from cancelled job 12226841; untracked) and an empty file readme-updates.

### Status after PR #9 (main at 955188b)

Done:
- Marcus item 9: Table S1 test (no97), Gm28040/Kiss1 strand check, GEO counts file check
- READMEs: scripts/jacque (one file), results/{deseq2,comparisons,fgsea}/jacque,
  environment/jacque, logs/jacque, docs/ (new)
- Notebook: GEO path and deseq2 job ID corrected

Open:
- 33-sample --rf-stranded quantification (optional; not needed for the headline gene)
- SVA recipe (rounded/unrounded, single/doubled intercept): group decision; current
  scripts use unrounded counts with single matrices
- collect_gsea.R and nes_heatmap.R still point at baseline paths; GSEA_all_runs_stat.txt
  and the NES heatmaps not regenerated for r441
- Optional cleanup: delete merged branches (decision-log, phase-c-rerun, no97-test,
  readme-updates)


## 2025-12-03 Figure 1D pathway list; group questions (strandness, GEO counts)

**#2 Reverse-stranded run: yes, drop it and report it as a limitation.**
- The paper's Gm28040 (ENSMUSG00000115958) overlaps Kiss1 on the SAME strand (+),
  so stranded vs unstranded quantification cannot change how reads are split between them.
- Our unstranded counts already agree with Table S2 (baseMean Spearman 0.999).
- Limitation wording: library strandedness is not reported and we quantified unstranded;
  for the headline gene this cannot matter, but genes overlapping on opposite strands
  elsewhere could be affected (not tested).

**#3 GEO counts file: done.**
- GSE288245_Navarro_counts.txt.gz holds the 33 GEO samples (includes L534_5_S5) and the
  same 42,824 genes as Table S2 (gene symbols, not Ensembl IDs).
- Its values are normalized, not raw counts: non-integer, no zeros (min 9.94), ~4x Table S2
  baseMean. It correlates with our counts per sample (Spearman 0.978–0.990).
- So it confirms the sample set and gene universe but can't serve as an independent
  raw-count check. Script and log: scripts/project/checks/check_geo_counts.R,
  logs/jacque/check_geo_counts_20261129.log.


### Fig. 1D pathway list: checked against Table S7 (human GSEA)

Source: jci_insight_207270_sdt7.xlsx (sheet TableS7): 50 pathways × 3 comparisons
(46-50, 51-55, 56-60 vs <45); columns Pathway, NES, Comparison, adjusted_pvalue.

- 27 pathways have padj < 0.05 in at least one comparison (the same 27 are significant
  in 51-55 vs <45 alone).
- All 26 pathways read off Fig. 1D are among those 27.
- The one significant human pathway NOT in Fig. 1D: Bile Acid Metabolism
  (padj 0.050 in 46-50, 7.8e-4 in 51-55, 0.37 in 56-60).
- The paper's text says "26 Hallmark pathways significantly affected in the human
  dataset"; Table S7 gives 27 at padj < 0.05. Bile Acid Metabolism accounts for the
  difference; why it was dropped is not stated.
- Table S7 names TNF-α inconsistently ("TNF_alpha Signaling via NF_B" in two comparisons,
  "TNFalpha Signaling via NF_B" in the third; the κ character was lost).

Conclusion: Fig. 1D rows = the human-significant Hallmark pathways (padj < 0.05, Table S7)
minus Bile Acid Metabolism, in alphabetical order. The read-off list is confirmed.

### Fig. 1D row selection: checked against the mouse table (Table S1)

Check: paper's mouse padj (Table S1, via results/project/fgsea/DE_allGEO_sv1/GSEA_stat/
GSEA_vs_paper_all.txt), four vs-intact contrasts (the figure's columns), padj < 0.05.

- 29 Hallmark pathways are significant in at least one of those mouse contrasts.
- 11 of them are NOT shown in Fig. 1D: Apical Junction, DNA Repair, E2F Targets,
  G2M Checkpoint, Heme Metabolism, KRAS Signaling Dn, MYC Targets V1, MYC Targets V2,
  Oxidative Phosphorylation, Peroxisome, UV Response Dn.
- So 18 of the 26 rows are mouse-significant; the other 8 rows have no significant mouse
  enrichment (no asterisk in the figure).
- Bile Acid Metabolism is present in Table S1 (6 rows, one per contrast), so it was
  available for the figure and left out.

Conclusion: Fig. 1D's rows were not chosen from the mouse results. They match the
human-significant pathways in Table S7 (padj < 0.05) minus Bile Acid Metabolism.
Neither the selection rule nor the Bile Acid omission is stated in the paper; the legend
reads as if it shows the mouse Hallmark results generally.

- File metadata/jacque/read_data_off_fig1d_pathways.txt # created from figure
- file metadata/fig1D_pathways.txt # (verified copy of the one above.)


### Authors' heatmap code (GeneSetEnrichmentAnalysis.Rmd, last chunk) vs published Fig. 1D

- Selects no pathways: plots every row of its input table; padj thresholds set the
  asterisks only (`*** < 0.001, ** < 0.01, * < 0.05`). Missing NES filled with 0,
  missing padj with 0.99.
- Color scale: colorRamp2(c(0, 1.25, 2.5), blue/white/red): white at NES 1.25, all
  negative NES clamped to blue. Published Fig. 1D: color bar -4 to 4, white at 0.
- Input format: expects .txt with columns condition, pathway, NES, pval, padj, and selects
  columns by position (c(1,2,3), c(1,5,3)). Tables S1/S7 are .xlsx with 4 columns
  (Pathway, Normalized Enrichment Score, Comparison, adjusted_pvalue): names differ and
  column 5 does not exist.
- Conclusion: the posted code cannot have produced Fig. 1D from the published tables as
  written; the intermediate input file and the final plotting settings are not in the repo.

### Fig. 1D rerun (26 pathways): job 12370512

- Output: results/project/figures/Fig1D_NES_heatmap_allGEO_sv1_paper26.pdf
  (26 rows from metadata/fig1D_pathways.txt; NES range -1.66 to 2.49; scale -4 to 4,
  white at 0; no warnings)
- Earlier all-pathways version kept as Fig1D_NES_heatmap_allGEO_sv1_all.pdf. To regenerate
  it, temporarily remove metadata/fig1D_pathways.txt.

Comparison with published Fig. 1D (Wald-statistic panel):
- Same overall pattern: strongest changes at PH 4m; Interferon alpha/gamma strongly
  positive in all four columns; Cholesterol Homeostasis, Fatty Acid Metabolism and
  mTORC1 negative at PH 4m; inflammatory pathways (IL6/JAK/STAT3, TNFa, Inflammatory
  Response, Complement) positive at PH 4m and POA 4m.
- Differences in significance: ours has many `***` cells; the published figure has no `***`
  anywhere (max `**`). Several published * / `**` cells are unmarked in ours (e.g., PH 14d
  Adipogenesis/Allograft/Apoptosis; POA 4m Adipogenesis, Cholesterol Homeostasis,
  Estrogen Response Early). Some cells also differ in sign at POA 4m (e.g., Estrogen
  Response Early: published negative `**`, ours weakly positive).
- log2FC panel (the ranking in the authors' posted code): weak NES, no significant cells.
  The published figure has significant cells, so it was not made from an lfc ranking.
  This matches the earlier finding that Table S1 is reproduced by the Wald-statistic
  ranking.
- Open: why the published figure has no `***` at all. Check whether any padj < 0.001
  appears in Table S1.


### Table S1 p-value floor (explains the missing *** in Fig. 1D)

Source: jci_insight_207270_sdt1.xlsx: 300 rows = 50 pathways × 6 comparisons
(Pathway, Normalized Enrichment Score, Comparison, adjusted_pvalue).

- Minimum padj 0.00815; no padj < 0.001; 43 < 0.01; 78 < 0.05.
- 11 pathways tie at exactly 0.00815 (PH 4m vs intact). Minimum padj per comparison:
  PH 14d 0.042, PH 4m 0.008, POA 14d 0.017, POA 4m 0.009, PH 4m vs 14d 0.009,
  POA 4m vs 14d 0.035.
- A tied floor like this indicates permutation-limited p-values. The posted code sets
  eps = 0 (multilevel estimation of small p-values), which does not produce a floor, so
  Table S1 was not generated with the posted fgsea settings. Our runs use eps = 0,
  hence the `***` cells in our Fig. 1D.
- Consequence: differences in asterisks between our Fig. 1D and the published one are
  partly a p-value-method difference, not a biological one. Compare NES values, not
  significance marks.
- Naming in Table S1: "mTORC2 signaling" (= HALLMARK_MTORC1_SIGNALING),
  "TNF_alpha Signaling via NK_B" (κ lost), "POA 14d vs  intact" (double space).

### Where the authors' materials don't match what they published

A. Posted code ≠ published outputs (the code cannot produce what's in the paper)
1. Ranking: the posted GSEA code ranks genes by log2FC; Table S1 is reproduced only with
   the Wald statistic (with log2FC, ~0 pathways are significant).
2. P-values: the posted code uses eps = 0 (precise small p-values); Table S1 has a
   permutation floor (min padj 0.008, 11 tied), so it came from different settings.
3. Heatmap colors: the posted code puts white at NES 1.25 and clamps negatives to blue;
   the published Fig. 1D runs -4 to 4 with white at 0.
4. Heatmap input: the posted code expects .txt files with different column names and a
   5th column; Tables S1/S7 have 4 columns, so it can't read them as published.

B. Undisclosed analysis choices (done, but not stated)
5. Fig. 1D rows: the 26 human-significant pathways (Table S7) minus Bile Acid
   Metabolism, not the mouse results. 11 mouse-significant pathways are hidden and
   8 non-significant ones shown.
6. Fig. 2 DEG counts: based on the authors' "significant" column, not padj < 0.05.

C. Inconsistent sample sets
7. The GitHub sample files and the GEO deposit are different sets of 33 (3 libraries
   differ). Table S2 matches the GEO set; Table S1's PH 14d results match a set without
   L534_5_S5, as in the GitHub set (supported by the no97 test, not proven).


### Section 6: drawbacks not identified by the authors (facts)

A. The posted code does not produce the published results
1. Ranking: posted GSEA code ranks by log2FC; Table S1 is reproduced only by the
   Wald statistic (log2FC gives ~0 significant pathways).
2. P-values: posted code uses eps = 0; Table S1 has a permutation floor (min padj 0.008, 11 pathways tied). So no padj < 0.001 is possible, though the Fig. 1D legend defines `***`.
3. Heatmap code: color scale (white at NES 1.25, negatives clamped) ≠ published (-4 to 4, white at 0); expects columns that Tables S1/S7 don't have.

B. Undisclosed choices that shape what the reader sees
4. Fig. 1D rows = human-significant pathways (paragraph drafted above).
5. Fig. 2 DEG counts: the legend says FDR < 0.05 (13/82/14/70 protein-coding DEGs),
   but Table S2 at padj < 0.05 gives 26/101/27/77. The figure's counts match the
   authors' "significant" column, an extra filter not described in the paper.
6. The text says 26 human-significant Hallmark pathways; Table S7 has 27 at
   padj < 0.05 (Bile Acid Metabolism). Internal inconsistency.

C. Data and annotation issues
7. Sample sets: the GitHub sample files and the GEO deposit are different sets of 33
   (3 libraries differ). Table S2 matches GEO; Table S1's PH 14d results match a set
   without L534_5_S5 (our no97 test; supported, not proven).
8. Gm28040, the headline gene: GENCODE vM30 has TWO genes named Gm28040; the paper's is
   ENSMUSG00000115958. It overlaps Kiss1 on the same strand, so kallisto splits shared
   reads between them by its statistical model, not by strand. Kiss1 itself gets
   almost no reads (baseMean ~2 vs ~64). The "largest change" may partly reflect
   how overlapping transcripts were assigned, and the "kisspeptin isoform" claim is
   untested.
9. Unreported settings: kallisto version and options, and library strandedness.
10. SV1 largely tracks the biology being tested (R² with region ~0.70, condition
    ~0.75; batch ~0): adjusting for it may absorb part of the condition effect.
    Not discussed.
11. DEG counts are fragile: with the SV1 design, most DEGs have very low counts
    (baseMean < 5), and the outlier check is effectively off. Counts shift with
    design choices (the 14 d < 4 mo pattern holds, the numbers don't).

D. Translational points (your clinical voice; need outside citations)
12. Human cohort: surgical menopause status is unknown (an oophorectomized donor would
    be a different estrogen history). The authors list only menopausal status and
    hormone therapy.
13. Human reference group is small: <45 has n = 4, and every human GSEA and DEG
    comparison is against it. The authors mention overall n = 31, not this.
14. No symptom-level endpoint: mouse "VMS" rests on core temperature. Check the
    literature on what rodent hot-flash models usually measure; tail skin
    temperature is common, so verify and cite before using.

- Plan is to pick 4-6 of these, but not all 14; strongest are specific and backed by data: 4, 5, 1-2, 8 and 7 (Marcus's suggestion)



## 2026-12-05 Paper writing is in progress but there are questions about Gm28040
### Gm28040 / Kiss1 transcripts (GENCODE vM30)
Log: logs/jacque/gm28040_kiss1_transcript_map_20261205.txt

| Gene | Gene ID | Transcripts | Type |
|---|---|---|---|
| Gm28040 (the paper's gene) | ENSMUSG00000115958 | ENSMUST00000193888, ENSMUST00000194044, ENSMUST00000195286 | all protein-coding |
| Gm28040 (second gene) | ENSMUSG00000098306 | ENSMUST00000184603 (protein-coding), ENSMUST00000183489 (NMD) | |
| Kiss1 | ENSMUSG00000116158 | ENSMUST00000007433, ENSMUST00000178033 | protein-coding |



### Gm28040 / Kiss1 at transcript level: PH intact vs PH 14 d (kallisto est_counts)
Log: logs/jacque/gm28040_kiss1_transcripts_20261205.txt

Where the reads go
- Essentially all Gm28040 reads land on ONE transcript of the paper's gene:
  ENSMUST00000195286. Its other two transcripts get ~0.
- Kiss1's two transcripts get ~0 in nearly every sample (occasional 1.7–3.3 counts).
- The second Gm28040 gene: only its NMD transcript gets a few reads, in some samples.

ENSMUST00000195286 by sample
| Group | Sample | est_counts | TPM |
|---|---|---|---|
| PH intact | SRR32154000 | 15.7 | 0.75 |
| PH intact | SRR32154025 | 15.1 | 0.31 |
| PH intact | SRR32154024 | 13.8 | 0.61 |
| PH intact | SRR32153999 | 16.0 | 0.76 |
| PH 14 d | **SRR32153997** | **24.0** | **1.04** |
| PH 14 d | SRR32154023 | 85.0 | 2.45 |
| PH 14 d | SRR32154022 | 103.0 | 3.36 |
| PH 14 d | SRR32154021 | 99.3 | 2.22 |
| PH 14 d | SRR32153998 | 76.1 | 3.00 |
| PH 14 d | SRR32153996 | 165.8 | 7.76 |

- SRR32153997 is the low outlier of the PH 14 d group: TPM 1.04 vs 2.2–7.8 for the other
  five, much closer to the intact samples (0.3–0.8). This holds in TPM, which
  accounts for its lower sequencing depth, not just in raw counts.
- So including 97 weakens the PH 14 d vs intact Gm28040 effect, consistent with its
  pull on the PH 14 d comparisons in the no97 test.### Gm28040 / Kiss1 at transcript level: PH intact vs PH 14 d (kallisto est_counts)
Log: logs/jacque/gm28040_kiss1_transcripts_20261205.txt

### Exon structure: Gm28040 (paper's gene) vs Kiss1 (GENCODE vM30, chr1, + strand)
Log: logs/jacque/gm28040_kiss1_exons_20261205.txt

| Transcript | Exon 1 | Exon 2 | Exon 3 |
|---|---|---|---|
| Gm28040 ENSMUST00000195286 (carries the reads) | 133,251,704–133,251,786 (own) | 133,254,873–133,255,078 | 133,257,094–133,257,460 |
| Kiss1 ENSMUST00000007433 | 133,249,613–133,249,714 (own) | 133,254,948–133,255,078 | 133,257,094–133,257,639 |
| Kiss1 ENSMUST00000178033 | 133,254,950–133,255,078 | 133,257,094–133,257,460 | (none) |

What overlaps
- Gm28040-195286 and Kiss1 share the same two downstream exons:
  133,254,948–133,255,078 (~131 bp) and 133,257,094–133,257,460 (~367 bp), with the
  same splice junction between them. That's ~500 bp, about three-quarters of
  195286's exonic sequence.
- Sequence unique to Gm28040-195286: its first exon (83 bp) and ~75 bp at the start
  of exon 2.
- Sequence unique to Kiss1-007433: its first exon (102 bp) and the end of exon 3
  (~180 bp past 133,257,460).
- Kiss1-178033 has NO sequence of its own: both its exons lie entirely inside
  Gm28040-195286's exons 2 and 3.

What this means
- Most reads assigned to "Gm28040" come from sequence it shares with Kiss1. kallisto
  decides between them using the small unique regions.
- For Kiss1-178033 there is nothing to decide with: every read it could produce also
  fits Gm28040-195286 equally well, so kallisto cannot tell the two apart.
- Kiss1's near-zero estimate is therefore not evidence that Kiss1 isn't expressed in
  that form. It largely reflects how the annotation divides shared sequence.
- The paper's "largest expression change" gene is, structurally, a transcript that
  contains Kiss1's downstream exons with a different first exon.

## 2026-12-09  Gm28040 / Kiss1: splice-junction check with STAR (chr1)

Question: do reads support Gm28040's own first exon, Kiss1's, or only the shared exons?
Plan: align 5 samples to chr1 with STAR (splice-aware); count reads crossing each gene's
unique first-exon junction (from STAR SJ.out.tab).

- Branch: gm28040-star; scripts in scripts/jacque/gm28040_star/
- Tools: STAR 2.7.11b, samtools 1.21 (Explorer modules); HISAT2 not available
- Reference: GRCm39 chr1, Ensembl 107 (matches GENCODE vM30, per GTF header);
  header renamed 1 -> chr1; chr1-only GTF from gencode.vM30.annotation.gtf.gz
  (01_get_chr1_ref.sh); work dir /scratch/caldwell.ja/final_project/star_chr1/
- Samples: SRR32153997 (PH 14d, outlier); PH intact SRR32154000, SRR32154025;
  PH 14d SRR32154023, SRR32154022 (paired-end FASTQs in data/GSE288245/fastq/)

- created scrip- 01_get_chr1_ref.sh: downloads GRCm39 chromosome 1 (Ensembl 107), renames it to chr1
  to match GENCODE, and makes a chr1-only copy of the GENCODE vM30 GTF.
- read length = 50 ; STAR parameter --sjdbOverhang 50, indexjob 12535909.out
- 02_star_index_chr1.sh: builds a STAR genome index for chr1, including the
  annotated splice junctions from the GTF (sjdbOverhang 50, for 51-base reads).
- 03_star_align_chr1.sh: aligns paired-end reads for five samples to the chr1
  index, keeping uniquely mapped reads with few mismatches; writes a junction table
  (SJ.out.tab) and a sorted, indexed BAM per sample.ts 02_star_index_chr.sh

- Before aligning; check that the two junctions we care about are in STAR's list
of annotated junctions.  Each line gives the intron, the gap between two exons:
**Gm28040's own first exon -> shared exon 2:** intron chr1:133,251,787-133-254,872; and **Kiss1's first exon -> shared exon 2:** intron chr1:133,249,715-133,254,947

### STAR chr1 run (2026-12-09)

- Read length 51 (paired-end) → --sjdbOverhang 50
- 01_get_chr1_ref.sh: chr1.fa md5 21a42872d05dde62db601f33b2be5135; chr1.gtf md5 50f5c3895392b3613e8cb6aae13f784e
  (download md5 6a1f7e0a776fc02299427719c058289d)
- 02_star_index_chr1.sh: job 12535909, COMPLETED in 2 min 07 s;
  index at /scratch/caldwell.ja/final_project/star_chr1/index
- Both key junctions present in the index (sjdbList.out.tab): 133249715–133254947 (+),
  133251787–133254872 (+)
- 03_star_align_chr1.sh: job 12537551 (5 samples; unique mappers only, ≤0.04 mismatches
  per read length, annotated-junction overhang ≥ 8)

Junctions counted (from SJ.out.tab, intron coordinates, chr1 +):

| Label | Intron | What it shows |
|---|---|---|
| Gm28040_exon1_195286 | 133,251,787–133,254,872 | the Gm28040 form carrying the kallisto signal |
| Kiss1_exon1_007433 | 133,249,715–133,254,947 | the long Kiss1 form |
| Gm28040_exon1_193888 | 133,237,650–133,254,872 | Gm28040's far-upstream first exon |
| Gm28040_exon1_194044 | 133,237,650–133,254,947 | same, other variant |
| shared_exon2_exon3 | 133,255,079–133,257,093 | the shared junction (total signal at the locus) |

- 04_junction_counts.sh: reads each sample's STAR SJ.out.tab and reports uniquely mapped
  read counts for five junctions (Gm28040 first-exon junctions for transcripts 195286,
  193888 and 194044; the Kiss1 first-exon junction for 007433; and the shared
  exon 2→3 junction), with each sample's condition from samplekey.txt. Junctions not
  seen in a sample are reported as 0. Output: results/jacque/gm28040_star/junction_counts.tsv.
- Note: Kiss1 transcript 178033 has no junction of its own; its only junction is the
  shared exon 2→3 one, so it cannot be separated from Gm28040-195286 this way either.
 
### Change of approach: whole-genome STAR index (2026-12-09)

- 03_star_align_chr1.sh, job 12537551: CANCELLED (scancel) during the first sample.
  - Mapping speed ~9.6M reads/hour (Log.progress.out), i.e. ~3 h per sample; would not
    finish 5 samples within the 4 h limit.
  - Mapping itself looked correct: ~21% uniquely mapped, mismatch rate 0.3%.
  - Cause: ~78% of reads "unmapped: too short". Reads from other chromosomes have no
    true home on a chr1-only index, so STAR searches extensively before giving up.
- Decision: build a whole-genome STAR index instead. Every read then maps to its true
  location (removes the forced-onto-chr1 concern), and mapping should take ~10–15 min
  per sample.
  - courses partition: 62 GB nodes, 20 CPUs, 24 h limit → index job sized at 40 GB.
- Reference: GENCODE M30 primary assembly (GRCm39.primary_assembly.genome.fa.gz),
  whose chromosome names match the GENCODE vM30 GTF directly (no renaming needed).
  Script: 01b_get_genome_ref.sh; work dir /scratch/caldwell.ja/final_project/star_genome/
- The chr1 files (star_chr1/) are kept for the record but are not used further.

- Download of 738M GRCm39.primary_assembly.genome.fa.gz started 2026-12-09 approx 16:55; completed at 2026-12-09 at 17:07

- 01b_get_genome_ref.sh: download completed 17:07 after two transient TLS read errors
  (wget resumed with 206 Partial Content); full size 773,873,008 bytes; 61 sequences
  (>chr1, >chr2, …); md5 8db0c6a29c45130f3e96c3124b61478a (GENCODE MD5SUMS: <match?>)

- 02b_star_index_genome.sh: job 12541909, submitted 17:11   (16CPUs, 40 GB; GENCODE M30 GRCm39 primary assembly + vM30 GTF; sjdbOverhang 50)

- 03b_star_align_genome.sh created (whole-genome index, 16 CPUs, 40 GB); 04_junction_counts.sh now defaults to star_genome/align.

- 02b_star_index_genome.sh: job 12541909, COMPLETED in 17 min 37 s; index 26 GB at
  /scratch/caldwell.ja/final_project/star_genome/index; both key junctions present
  (133249715–133254947 +, 133251787–133254872 +)
- 03b_star_align_genome.sh: job 12544167, submitted 17:30

- Whole-genome alignment speed ~1,300M reads/hour (vs ~10M/hour on chr1 alone).
  SRR32153997: 73% uniquely mapped, 18.4% multimapped (excluded; unique mappers only),
  8.5% unmapped (too short), mismatch rate 0.1%.

- SRR32153997: 49,696,756 input reads, 72.96% uniquely mapped; finished 17:33.
 

### All junctions into shared exon 2 (annotated and novel), from SJ.out.tab

Exon 2 has two acceptor sites: 133,254,873 (Gm28040 annotation) and 133,254,948
(Kiss1 annotation). Donor = end of the upstream exon.

| Donor (upstream exon end) | Acceptor | Annotated? | Intact 54000 | Intact 54025 | 14 d 54023 | 14 d 54022 | 14 d 53997 |
|---|---|---|---|---|---|---|---|
| 133,251,786 (Gm28040 exon 1) | 133,254,873 | yes | 1 | 1 | 6 | 10 | 0 |
| 133,251,786 (Gm28040 exon 1) | 133,254,948 | **no** | 1 | 0 | 8 | 10 | 1 |
| 133,251,508 (novel) | 133,254,948 | no | 2 | 2 | 0 | 0 | 0 |
| 133,253,474 (novel) | either | no | 0 | 0 | 2 | 1 | 0 |
| 133,254,145 (novel) | 133,254,873 | no | 1 | 0 | 1 | 0 | 0 |
| 133,249,714 (Kiss1 exon 1) | 133,254,948 | yes | 0 | 0 | 0 | 0 | 0 |

Findings:
- Gm28040's first exon splices into BOTH acceptor sites: the annotated Gm28040 one and
  Kiss1's. Counting both: intact 2, 1 → 14 d 14, 20; SRR32153997 1.
- Kiss1's annotated first exon has no junction reads in any sample.
- A few novel upstream exons appear at low counts (1–2 reads); the 133,251,508 donor
  appears only in the intact samples.
- Interpretation: the expressed form at this locus starts at Gm28040's first exon and
  joins Kiss1's downstream exons, using either acceptor. It rises after OVX, and
  SRR32153997 again looks intact-like. Small counts; 2 samples per group.

- SRR32153997's expression at the Gm28040/Kiss1 locus resembles the intact controls by two methods (kallisto estimates and STAR junction reads). This is consistent with, but does not show incomplete OVX; mislabeling or sample quality could produce the same pattern.

- Scripts 04 and 05 regenerate both tables (junction-count table and all-junctions table and findings).  Output from both in Repo/results/jacque/gm28040_star.



