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


