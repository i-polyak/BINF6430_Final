# Decision log entries — Anaita (to paste into docs/decision_log.md)

Each entry follows the same fields. If Jacque's entry form in
`docs/decision_log.md` uses different field names, map them one to one; the
content does not change. Entries that repeat a group-level decision Jacque has
already logged (running from the clone, PROJECT_ROOT/DATA_ROOT) point to hers
instead of duplicating it.

---

### A01 — 2026-11-29 — Run Anaita's pipeline from the repo clone
- **Decision:** All of Anaita's scripts run from the repo clone. Paths are set
  once in `scripts/anaita/config.sh` and `config.R`: `PROJECT_ROOT` (repo) and
  `DATA_ROOT` (large files, default `~/binf6430_backup/final_project`).
- **Why:** Scripts previously ran from `~/binf6430_repro_env` and read inputs
  from home-directory paths, so the committed copies were not the ones that ran
  and nobody else could rerun them.
- **Alternatives:** Keep running outside the repo and copy scripts in afterwards
  (rejected: the copies drift from what ran).
- **Evidence:** Marcus's 11/16 review, "Documentation and the repo"; follows
  Jacque's entries on running from the clone and PROJECT_ROOT/DATA_ROOT.
- **Affects:** every script in `scripts/anaita/`.
- **Supersedes:** running from `~/binf6430_repro_env`.

### A02 — 2026-11-29 — One sbatch wrapper for the R steps; job records
- **Decision:** `run_r_step.sbatch` replaces the six per-step wrappers. One
  partition (`courses`); logs to `logs/anaita/`; each log records the git
  commit, whether tracked files had uncommitted changes, the container's sha256
  checksum, and `sessionInfo()`; the wrapper returns R's exit status.
  `submit_r_steps.sh` chains 03 → 08 with `afterok`.
- **Why:** The old wrappers ended with `echo`, so a failed R step still
  finished as COMPLETED; they split across `short` and `courses`; and logs
  were written outside the repo. A record of a run has to come from the run.
- **Evidence:** Tested with a mock container that fails: wrapper exits 1 and the
  chain would stop; missing script exits 2.
- **Affects:** all R steps (03–08).
- **Supersedes:** `03_submit_import.sbatch` … `08_submit_heatmap.sbatch`.

### A03 — 2026-11-29 — kallisto settings, and not rerunning quantification
- **Decision:** Keep the existing quantification (job 11115023): kallisto 0.48.0,
  GENCODE vM30 index with default k = 31, paired-end, unstranded, no bootstraps.
  Commit its `run_info.json` files and a pseudoalignment summary
  (`02b_collect_kallisto_records.sh`) instead of re-quantifying.
- **Why:** The paper reports no kallisto version or settings, so each is a
  documented assumption: 0.48.0 matches the Bioconductor 3.15 period of the
  paper's R packages and predates the 0.50 index change; defaults are used
  where nothing is stated; bootstraps do not enter tximport + DESeq2.
  Rerunning is unnecessary because the index fingerprint matches Ildiko's and
  the group's counts agree with Table S2 baseMean (Spearman 0.999 in Ildiko's
  and Jacque's runs).
- **Alternatives:** `--rf-stranded` (libraries are reverse-stranded per
  Ildiko's test); kept as an optional sensitivity check, not run.
- **Affects:** inputs to step 03.

### A04 — 2026-11-29 — QC records and qc_env.yml
- **Decision:** Cite Jacque's MultiQC report (FastQC 0.12.1, MultiQC 1.26) as the
  QC record. Remove `environment/anaita/qc_env.yml` (FastQC 0.12.1, MultiQC 1.19).
- **Why:** Anaita did not run QC; that environment produced no committed result
  and could be mistaken for the one behind the report.
- **Evidence:** Software Versions section of the committed MultiQC report.
- **Affects:** `environment/anaita/`, QC statements in the notebook.

### A05 — 2026-11-29 — tx2gene from the FASTA headers (kept)
- **Decision:** Keep tx2gene built from the GENCODE vM30 FASTA headers with
  unversioned transcript IDs and `tximport(ignoreTxVersion = TRUE)`.
- **Why:** It gives the same gene-level mapping as the GTF route, because no two
  GENCODE mouse transcripts share an ID that differs only by version (the script
  now checks this). The old comment explaining it was wrong and is replaced:
  kallisto keeps the full header; `ignoreTxVersion` splits each ID at its first
  `.`, removing the version and the pipe-delimited fields after it.
- **Alternatives:** tx2gene from the GTF with `ignoreAfterBar = TRUE`, as the
  authors, Ildiko, and Jacque did; equivalent here.
- **Evidence:** Marcus's review ("tx2gene"); `?tximport`.
- **Affects:** `03_import.R`.

### A06 — 2026-11-29 — Gene types from the GTF's gene rows
- **Decision:** Take `gene_type` from the `gene` rows of the GENCODE vM30 GTF.
- **Why:** `gene_type` is a gene-level attribute. The previous rule read
  transcript biotypes from the FASTA headers and called a gene protein-coding
  if any transcript was, which is not GENCODE's definition and required a
  collapse step. Using the GTF also keeps annotation and quantification on the
  same release (unlike the authors' current-Ensembl biomaRt query, which
  differs for 128 of 42,119 genes per Ildiko's check).
- **Note:** The old diagnostic labelled "genes with more than one transcript
  biotype" counted genes with more than one *transcript*; its number should
  not be cited.
- **Affects:** `03_import.R` (builds `gene_info`), `05_deseq2.R`, `06_fgsea.R`.
- **Supersedes:** FASTA transcript-biotype rule in the old `05_deseq2.R`.

### A07 — 2026-11-29 — SV1 implementation
- **Decision:** Follow the authors' human SVA script with `~ condition` as the
  protected variable: rounded counts, `rowSums > 1`, `log2(counts + 1)`,
  residualize, `EstDimRMT + 1`, `smartsva.cpp(B = 1000, alpha = 1)`, first SV
  only. Single model matrices. Seed 6430 set immediately before `smartsva.cpp()`.
  The size-factor matrix the authors compute but never use is kept as
  `data_scaled_unused` to mirror their code.
- **Why:** The mouse SVA code was not shared; the human script is the only
  template. Rounding before filtering makes SVA see the same genes DESeq2 does.
  The authors' re-wrapping of the model matrices duplicates the intercept
  column and has no statistical role.
- **Alternatives:** Doubled model matrices (Ildiko, matching the authors'
  quirk); unrounded counts (Jacque). Group vote 3.2 decides the shared pipeline.
- **Affects:** `04_sv1.R`; SV1 enters every DESeq2 model.

### A08 — 2026-11-29 — DESeq2 prefilter
- **Decision:** `dds <- dds[rowSums(counts(dds)) > 1, ]` before `DESeq()`.
- **Why:** It is the filter in the authors' mouse DE script, and Ildiko and
  Jacque use it. The earlier no-prefilter choice misread the methods sentence
  about running on "the entire transcriptome annotation", which contrasts all
  annotated genes with the protein-coding subset, not filtered with unfiltered.
- **Evidence:** Authors' mouse DE script; Marcus's review ("The prefilter").
- **Affects:** `05_deseq2.R`, DEG counts, everything downstream.
- **Supersedes:** no prefilter.

### A09 — 2026-11-29 — No fold-change shrinkage
- **Decision:** Remove the `lfcShrink(type = "normal")` step.
- **Why:** The paper reports no shrinkage; shrinkage changes fold-change
  estimates but not padj, so it cannot change DEG counts; and its output was not
  used by any later step.
- **Affects:** `05_deseq2.R`.

### A10 — 2026-11-29 — Low-count audit and baseMean split
- **Decision:** For each contrast, record NA p-values, DEGs with baseMean < 5
  and < 1, and the share of each DEG's normalized reads in its top sample
  (`lowcount_audit.tsv`); report protein-coding DEGs with and without baseMean
  < 5 (`DEG_summary.tsv`).
- **Why:** With continuous SV1 in the design, no two samples share identical
  design values, so DESeq2's Cook's outlier check has no replicates and flags
  nothing. Many significant calls then rest on very few reads. The audit makes
  this visible; it is descriptive and removes no genes.
- **Evidence:** DESeq2 vignette, "Approach to count outliers"; Marcus's review;
  Jacque's audit (0 NA p-values in SV1 designs, 31–88 in factor designs).
- **Affects:** `05_deseq2.R` outputs.

### A11 — 2026-11-29 — fgsea seed before each call
- **Decision:** `set.seed(6430)` immediately before every `fgsea()` call.
- **Why:** With one seed at the top, each call's p-values depend on how many
  calls ran before it. Seeding each call makes every result reproducible on its
  own and matches Ildiko's and Jacque's runs.
- **Affects:** `06_fgsea.R` (p-values and borderline significance calls).
- **Supersedes:** single `set.seed()` at the top of the script.

### A12 — 2026-11-29 — fgsea duplicate gene symbols
- **Decision:** Keep one entry per gene symbol, the one with the largest
  absolute ranking score; record how many are dropped per contrast.
- **Why:** fgsea matches on symbols, and several Ensembl IDs can share one.
  Keeping the largest score is a deliberate tie-break. fgsea 1.32 applies the
  same rule in Jacque's R 4.4.1 rerun (18 entries dropped per contrast).
- **Alternatives:** Keep all entries (reported for Ildiko's run in Marcus's
  review; not checked against her script). Group vote 4.3 decides the shared pipeline.
- **Affects:** `06_fgsea.R`.

### A13 — 2026-11-29 — How results are compared with Tables S1 and S2
- **Decision:** Report Spearman and Pearson correlations; add a protein-coding
  subset and a log2FC Pearson restricted to Table S2 baseMean ≥ 10; count
  protein-coding DEG overlap against both padj < 0.05 and Table S2's
  `significant` column; compare both fgsea rankings with Table S1.
- **Why:** Pearson on log2FC across all genes is dominated by low-count genes
  (0.37–0.51 in the first run, where Ildiko's Spearman gave 0.84–0.90), so the
  two metrics looked like disagreement when they were not. The paper's Fig. 2
  counts match the `significant` column, not padj < 0.05.
- **Affects:** `07b_compare_supplement.R`. Group vote 7.x sets the shared protocol.

### A14 — 2026-11-29 — R environment for Anaita's run
- **Decision:** Keep the Bioconductor `RELEASE_3_15` container (R 4.2.1) with
  the renv library; move `renv.lock` to `environment/anaita/`; record the
  container checksum; document the `cran/latest` repository as a known
  limitation rather than re-solving.
- **Why:** This environment matches the paper's package versions. Re-solving
  against a dated CRAN snapshot would change versions and require a full rerun;
  Jacque's R 4.4.1 / Bioconductor 3.20 setup (dated CRAN snapshot) is proposed
  as the shared pipeline's environment (group vote 8.1).
- **Evidence:** Marcus's review ("Three R stacks for one analysis").
- **Affects:** `environment/anaita/`.

### A15 — 2026-11-29 — Sample table and authors' SV1 as files
- **Decision:** Move the 33 sample conditions and the authors' 30 SV1 values out
  of `04_sv1.R` into `metadata/anaita/samples_33.tsv` and `authors_sv1_30.tsv`.
- **Why:** Hard-coded values cannot be checked against or replaced by the
  group's shared sample sheet. Values were copied programmatically from the old
  script; group sizes (4 PH intact, 6 PH 14d) match Table S3.
- **Next:** Switch to the shared sample sheet once agreed (vote 1.3).
- **Affects:** `03_import.R`, `04_sv1.R`.

### A16 — 2026-11-29 — Heatmap design for Anaita's run
- **Decision:** All tested pathways, stat ranking, symmetric colour scale
  centred on 0.
- **Why:** The authors' scale, `colorRamp2(c(0, 1.25, 2.5), ...)`, draws every
  negative NES in the same colour as NES = 0. The presentation figure follows
  the group's design decision (votes 5.x).
- **Affects:** `08_heatmap.R`.

### A17 — 2026-11-29 — Script comments
- **Decision:** Remove the course-module (Project 07/08) comparisons from the
  scripts; keep brief comments on what each section does and why the choice was made.
- **Why:** The long comments mixed learning notes with decisions; decisions now
  live in this log, and the old comments remain in git history.
- **Affects:** all scripts in `scripts/anaita/`.
