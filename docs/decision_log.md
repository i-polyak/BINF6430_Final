Decision log — BINF6430 Final (Bloom et al. 2026 reanalysis)

Shared by Ildiko, Anaita, and Jacque. One entry per decision, newest at the bottom.

Record the decision and its evidence, not who caught what.
Don't edit old entries; if a decision changes, add a new entry and fill in "Supersedes".

Personal notebooks: docs/<name>/notebook.md

## Entry template

### <YYYY-MM-DD>  <short title>
- **Status:**       proposed | agreed (date, where)
- **Decision:**
- **Evidence:**     (file, line, log, or table that supports it)
- **Who:**
- **Affects:**      (scripts, results, tables)
- **Supersedes:**   (date + title of earlier entry, or "none")

---

## Entries

### 2026-11-27 Shared documentation locations:
- **Status:**       proposed
- **Decision:**     docs/decision_log.md for group decisions
	      docs/<name>/notebook.md for personal ones
- **Evidence:**     Marcus's 11/16 review, item 10 (dated decision log)
- **Who:**	      Jacque
- **Affects:**      Team
- **Supersedes:**   none

### 2026-11-27 All runs submitted from repo clone
- **Status:** decided
- **Decision:** Every job is submitted from the repo clone and reads scripts only from it.
- **Evidence:** Marcus's item 2
- **Who:** Jacque
- **Affects:** Jacque 
#### R scripts: authors_sv1.R, check_basemean.R, collect_gsea.R, compare_to_paper.R, deseq2_mouse.R, fgsea_mouse.R, nes_heatmap.R, sva_mouse.R, tximport_mouse.R
#### Wrappers that send Slurm logs or output to final_project/results: compare_to_paper.sh, fgsea_mouse.sh, tximport_mouse.sh, plus run_gsea.sh, which points at the old folder
#### README.md
- **Supersedes:** None. Retires scripts/jacque/copy_to_repo.sh ; removed in git 3597998

### 2026-11-27 Paths from PROJECT_ROOT and DATA_ROOT; starting with as_ran records 
- **Status:** decided
- **Decision:** No hard coded personal paths in scripts.  PROJECT_ROOT is the clone (submit from repo root); DATA_ROOT holds large files outside git (FASTQs; refs, kallisto output) and each person overrides it with their own path
- **Evidence:** Marcus's item 2
- **Who:** Jacque
- **Affects:** All wrapper scripts,R scripts that build paths.
	Modify:  in scripts/jacque: all files EXCEPT fdump.sbatch.
- **Supersedes:** none
- **Note:** Download of data files will not be run, but the rest of the pipeline will be run end to end (inlcuding the kallisto runs).

### 2026-11-27 Switch from the R 4.2.1 container to Explorer's standard R
- **Status:** decided
- **Decision:** Use Explorer's standard R module (version to be filled in after
	module avail R) instead of the R 4.2.1 container with a /scratch 
	directory ; R version will be 4.4.1
- **Evidence:** Marcus' recommendation of standard installs over individually
	built stacks; his review notes that the /scratch library is purged
	storage and the container was recorded by tag, not digest.
- **Who:** Jacque will re-run to compare results
- **Affects:**  All R wrappers and scripts in Jacque's directory; every
	downstream DESeq2/fgsea table; possibly compare with Ildiko's (R 4.2.3) and Anaita's (R 4.2.1) results
- **Supersedes:** original plan to match the paper's R 4.2.1.  Retires scripts in directory: scripts/jacque/{pull_down_r421.sh, run_R421.sh, start_R421.sh}; files removed in github 3597998

- **NOTE:** No longer a version-matched reproduction. The existing 4.2.1 seed-6430 results (tag in github pre-marcus-review) stay as the baseline for a continuous comparison (Wald stat, NES) after rerun.

### 2027-11-27 R 4.4.1 rerun outputs go under results/<stage>/jacque/r441
- **Status:** decided
- **Decision:** R4.4.1 rerun will be placed in repo under"
	results/<stage>/jacque/r441
- **Evidence:** Marcus's recommendation to trial rerun under most recent tools
- **Who:** Jacque will rerun results on Explorer with results to above
- **Affects:**  New results in that directory
- **Supercedes**: None, placed in new directory

### 2027-11-27 retire script duplicated by another
- **Status:** decided
- **Decision:** scripts/jacque/run_gsea.sh functionality is duplicated by fgsea_mouse.sh, so it will be retired.
- **Evidence:** Marcus's report notes no wrapper that produces it
- **Who:** Jacque 
- **Affects:**
- **Supercedes**: scripts/jacque/run_gsea.sh will be retired. removed in 357998

### 2027-11-27 Decided to not re-run earlier aspects of pipeline (QC,kallisto)
- **Status** decided
- **Decision:** Decided to stay with current version of data runs completed with QC and kallisto prior to updating this current portion of the pipeline. 
- **Evidence**:The error that was thought to be in my (Jacque) running kallisto
turned out to be an error in the script file that was put into github, and 
that script has now been corrected.  Kallisto 0.48.0 has been unchanged in 
this run, index and quant scripts are identifical to the committed copies, 
and all 35 logs are present with no errors.

Marcus (as well as myself) have confirmed the counts match Ildikos, Anaita's 
and the authors'.  Since the QC and kallisto scripts weren't editted, they stay 
exactly as-ran, so the record remains honest.
- **Who:** Jacque 
- **Affects:**
- **Supercedes**: earlier decision to run whole pipeline end to end.

### 2026-11-27 fgsea: one ranked entry per gene symbol
- **Status:** decided (Jacque's scripts)
- **Decision:** When building the fgsea ranked list, keep one entry per gene
symbol: the one with the largest absolute ranking value. Applies to all
rankings (stat, lfc, lfc_bm10, signp) and to the paperS2 runs.
- **Evidence:** fgsea 1.32.4 (Bioconductor 3.20) stops with "Duplicate values
in names(stats) not allowed" (job 12205817, logs/jacque/fgsea_mouse_12205817.out).  The baseline's fgsea 1.22 accepted duplicates.  Same convention Anaita 
uses (Marcu's 11/16 review, GSEA section).  Rerun 12206417 drops 18 duplicate
entries per ontrast (of ~20,000 protein-coding genes).
- **Who:** Jacque
- **Affects:** scripts/jacque/fgsea_mouse.R (commit 0d85b4e); all R 4.4.1 GSEA
results in results/fgsea/jacque/r441/; GSEA results are no longer expected to
be identical to the baseline
- **Supersedes:** baseline practice of keeping every entry (R4.2.1/fgsea 1.22)

### 2026-11-28 Add a sensitivity set allGEO_no97
- **Status:** decided (Jacque will implement and run)
- **Decision:** Add a sensitivity set allGEO_no97: the 33 GEO samples minus SRR32153997 (L534_5_S5), run through SVA, DESeq2 (three designs), comparison and fgsea with the same settings as allGEO. This is a sensitivity analysis and does not replace the primary analysis.
- **Evidence:** Marcus's 11/16 review, item 9, SRR32153997 SV1 outlier value, low pseudoalignment and GC warning, The PH 14-day split between the GitHub-set runs and the GEO-set runs, the GEO counts file confirms that L534_5_s5 is in the author's deposited set.
- **Who:** Jacque
- **Affects:** the sample-set filter (wherever matched and allGEO are defined), the sva, deseq2, compare and fgsea scripts, and new results foldres for allGEO_no97
- **Supersedes:** none.
