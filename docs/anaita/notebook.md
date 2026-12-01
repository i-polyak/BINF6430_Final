# Anaita — lab notebook, BINF6430 Final Project
# Bloom et al. 2026 reanalysis (GEO GSE288245, mouse PH and POA bulk RNA-seq)

Scope: mouse arm only (Fig. 1D, Fig. 2). Scripts: `scripts/anaita/`.
Decisions with their reasons: `docs/decision_log.md` (entries marked Anaita).
This notebook replaces `scripts/anaita/anaita_pipeline_log.md`, which is kept,
with corrections marked, at `docs/anaita/early_notes/pipeline_log_2026-10-15.md`.

Struck-through text (~~like this~~) marks a statement later found to be wrong,
with the correction beside it.

---

## 2026-10 (before 10-15) — HPC and environment setup

- Added `getnode` / `getbignode` aliases to `~/.bashrc` for interactive compute
  nodes on the `courses` partition. Interactive requests cannot be nested;
  long runs go through `sbatch`.
- Explorer rule: login node has internet but a tight memory cap; compute nodes
  have memory but no internet. Downloads on the login node, conda solves and
  index builds on a compute node (memory-heavy jobs on the login node are
  killed with exit 137).
- conda channels: conda-forge first, bioconda second, strict priority, no `defaults`.
- Built `BINF6430-ovx-quant` with kallisto 0.48.0 (version assumed; see decision log).
- ~~Exported with `conda env export --no-builds > environment/BINF6430-ovx-quant.yml`.~~
  The export dropped build strings and kept a `prefix:` line and a different
  channel order. Superseded 2026-11-29: re-exported with builds by
  `environment/anaita/record_environment.sh` (file now in `environment/anaita/`).
- ~~Reused a QC environment (FastQC 0.12.1, MultiQC 1.19).~~ This environment
  produced no committed result: QC was run by Jacque (see 10-15 QC entry).

### Summary
kallisto 0.48.0 environment built and pinned; Explorer working rules recorded.

---

## 2026-10-15 — Reference, index, and quantification

- Reads: GSE288245, 33 paired-end samples, ~~50 bp~~ 51 bp reads (one cycle
  longer than the paper's 50; confirmed in the MultiQC report). Downloaded by
  Jacque; read directly from `/scratch/caldwell.ja/final_project/data/GSE288245/fastq/`.
  Confirmed 33 `*_1.fastq.gz` files before quantifying.
- Reference: GENCODE vM30 transcripts (all biotypes), GRCm39/mm39. Full
  transcriptome used because the paper pseudoaligned to the entire annotation.
- Index: `kallisto index` with default k = 31. Fingerprint 897,905 contigs /
  123,081,114 k-mers, 2.6 GB; matches Ildiko's index built from the same FASTA.
- Quantification: job 11115023, COMPLETED (exit 0:0) in 1 h 30 min; all 33
  samples produced output. Unstranded, no bootstraps, 16 threads.
- Pseudoalignment 85.2%–92.1%. ~~The two lowest (SRR32153997 at 85.2%,
  SRR32154004 at 86.5%) are well within normal spread, not anomalies.~~
  Revised: SRR32153997 was later flagged on three counts — lowest
  pseudoalignment, a GC-content warning, and an SV1 far outside the other
  samples' range (0.415 in Ildiko's recomputed SV1). Jacque's removal test
  (no97) found it drives the PH 14d disagreement between Tables S1 and S2.
- Strandedness (Ildiko's one-sample test on SRR32154025): 89.8% pseudoaligned
  unstranded, 88.3% `--rf-stranded`, 3.6% `--fr-stranded`, so the libraries are
  reverse-stranded. Primary run kept unstranded as a documented assumption.

### QC review (report produced by Jacque)
- FastQC + MultiQC were run by Jacque. The report's own Software Versions
  section records FastQC 0.12.1 and MultiQC 1.26.
- GC content: 7 files warned, all read 1: SRR32153993_1, SRR32153995_1,
  SRR32153997_1, SRR32154003_1, SRR32154019_1, SRR32154021_1, SRR32154025_1.
  ~~Consistent with read-1 composition bias rather than specific libraries.~~
  Revised: six of the seven are PH samples, so a pure read-1 artifact does not
  explain the clustering, and tissue composition alone would affect both mates.
  An interaction (a read-1-specific sequence population, such as poly-A/T runs,
  more abundant in some PH libraries) fits both facts. Testable by overlaying
  R1 and R2 GC distributions for these samples (not done).
- Overrepresented sequences: ~~8 samples failed~~ 8 files failed, from 6 samples
  (SRR32154011, SRR32154019, SRR32154020, SRR32154021, SRR32154023,
  SRR32154025), all from the first sequencing batch. Most top sequences are
  homopolymer runs; the most abundant complex sequence carries a tRNA motif
  (to confirm against GtRNAdb/Rfam).
- No adapter contamination in any sample; no trimming, matching the paper.

### Summary
All 33 samples quantified cleanly; index fingerprint cross-checked with Ildiko.
QC interpretation corrected on 2026-11-29 (file vs sample counts; GC pattern).

---

## 2026-10 — Open questions recorded at the time, and how they resolved

- ~~Sample-to-condition mapping unresolved (GEO 4 PH sham / 6 PH 14d vs code 5 / 5).~~
  Resolved: Table S3's 33 columns are exactly the 33 GEO libraries, so the
  published analysis used the GEO set. GEO and the authors' GitHub sample key
  share 30 libraries; GEO-only: SRR32153997, SRR32154000, SRR32154009.
- ~~Downstream: use the published design with the authors' SV1 values.~~
  Superseded: the authors' SV1 covers only their GitHub sample set, so SV1 is
  recomputed for the 33 GEO samples (primary run).

---

## 2026-11 (dates not recorded) — First R analysis (steps 03–08)

Ran in Bioconductor `RELEASE_3_15` container (R 4.2.1) with renv, from
`~/binf6430_repro_env` (outside the repo). What the original scripts did:

- 03: tx2gene from FASTA headers (unversioned transcript IDs,
  `ignoreTxVersion = TRUE`); tximport of 33 `abundance.h5` files.
- 04: SV1 with SmartSVA following the authors' human script; rounded counts,
  `rowSums > 1`, single model matrices, seed 6430.
- 05: DESeq2 `~ SV1 + condition` with **no prefilter**; gene types from FASTA
  transcript biotypes, collapsed to protein-coding if any transcript was;
  `lfcShrink(type = "normal")` computed but not used.
- 06: fgsea, both rankings, protein-coding only, duplicate symbols resolved by
  largest absolute score, `set.seed(6430)` **once** at the top.
- 07b: comparison with Tables S1/S2 using Pearson correlation only.
- 08: NES heatmap, stat ranking, symmetric colour scale.
- Outputs were saved only as `.rds` files outside the repo; DEG counts were not committed.
- Environment problems met: BiocManager pulled Bioconductor 3.16 versions of
  `sva`; a current `GlobalOptions` failed to load. Both trace to the
  `cran/latest` CRAN repository in `renv.lock` (Marcus's review).

Results from that run, as reported in Marcus's 11/16 review:
- NES vs Table S1 (stat ranking): 0.33 / 0.915 / 0.636 / 0.799
  (PH 14d / PH 4m / POA 14d / POA 4m).
- Wald statistic vs Table S2: 0.839 / 0.832 / 0.807 / 0.753, within 0.006 of
  Ildiko's despite the missing prefilter.
- log2FC vs Table S2, Pearson across all genes: 0.37–0.51. Low because Pearson
  is dominated by the ±20–30 fold changes of low-count genes; Ildiko's
  Spearman on similar data gave 0.84–0.90.
- log2FC ranking: 1 / 0 / 1 / 0 significant pathways (Ildiko's and Jacque's
  equivalent runs: 0 / 0 / 0 / 0); attributed to the seed set once, the
  duplicate rule, and the missing prefilter.

Errors found in the original scripts:
- A comment in 03 said kallisto strips the GENCODE header to its first field.
  It does not: `rhdf5::h5read()` shows the full header is kept. Matching works
  because `ignoreTxVersion` splits each ID at its first `.`, removing the
  version and everything after it.
- The diagnostic in 05 labelled "genes with more than one transcript biotype"
  counted rows per gene ID, i.e. genes with more than one *transcript*. Its
  number should not be cited as multi-biotype genes.

---

## 2026-11-16 — Review received (Marcus)

Items for my folder: run from the clone; add the authors' prefilter; gene types
from the GTF; seed before each fgsea call; fix sbatch wrappers (partition,
logs, container checksum, exit status); commit text outputs, `run_info.json`,
logs, `sessionInfo()`; low-count audit; move and document `renv.lock`;
re-export conda envs; correct this log; fill empty READMEs; move the heatmap
into my folder; shorten script comments and move reasoning to the decision log.

---

## 2026-11-29 — Cleanup of scripts/anaita

Scripts rewritten to run from the repo clone. Every change below has a
decision-log entry. Course-module (Project 07/08) commentary removed from the
scripts; it remains in git history.

- New `config.sh` / `config.R`: all paths in one place. `PROJECT_ROOT` = repo
  clone; `DATA_ROOT` (default `~/binf6430_backup/final_project`) = large files.
  No script refers to `~/binf6430_repro_env` for inputs or outputs any more.
- New `run_r_step.sbatch` replaces the six per-step wrappers: one partition
  (`courses`), logs to `logs/anaita/`, run header with git commit, container
  sha256 in every log, and the R exit status returned, so a failed step is
  FAILED in Slurm. `submit_r_steps.sh` chains 03 → 08 with `afterok`.
  Tested with a mock failing container: wrapper exit code 1; missing script: 2.
- 01/02: paths via config; `conda list --explicit` written to each job log;
  02 copies each `run_info.json` into `results/anaita/kallisto/`.
- New `02b_collect_kallisto_records.sh`: copies the existing run's
  `run_info.json` files and builds `pseudoalignment_summary.tsv` without re-quantifying.
- 03 (renamed from `03_import_and_coldata.R`; coldata is built in 04): gene
  annotation now from the GTF gene rows; tx2gene unchanged; wrong kallisto
  comment replaced; writes `import_summary.txt`.
- 04 (renamed from `04_sv1_computation.R`): conditions and the authors' SV1 read
  from `metadata/anaita/` instead of being hard-coded; seed set immediately
  before `smartsva.cpp()`; writes `sv1_33sample.tsv` and `sv1_summary.txt`;
  unused `counts_filtered.rds` no longer saved.
- 05: `rowSums(counts(dds)) > 1` prefilter added; FASTA biotype collapse
  removed; unused `lfcShrink` removed; writes DE tables, `DEG_summary.tsv`
  (with the baseMean < 5 split), and `lowcount_audit.tsv`.
- 06: seed reset before every `fgsea()` call; duplicates dropped per contrast
  recorded; tables written as TSV.
- 07a: inspection written to `supplement_inspection.txt`.
- 07b: both rankings compared with S1; Spearman and Pearson; protein-coding
  subset; DEG overlap against padj and against S2's `significant` column; TSV outputs.
- 08: writes the PDF into `results/fgsea/anaita/`; explicit `draw()`; legend
  for the asterisks.
- Supplement files renamed to the journal's names
  (`jci.insight.207270.sdt1/2/3.xlsx`) under `DATA_ROOT/paper/`.
- Environment: `renv.lock` moved to `environment/anaita/`; `cran/latest`
  documented as a limitation; `qc_env.yml` removed; `record_environment.sh`
  writes the container checksum and re-exports the conda env.

Not yet run in R at the time of writing: the scripts were checked for shell
syntax and balanced brackets only. Expect the first run to need small fixes;
record them below.

### Summary
Folder restructured so the committed scripts are the scripts that run, every
run records its own commit, container, and package versions, and every result
the report cites is saved as text in the repo.

---

## 2026-11-29 — Built scripts/project/ from Jacque's runs; figure scripts blocked on environment

Context: with the group's votes mostly settled (2.x, 4.x, 7.x unanimous or
2-of-3; 1.4–1.6, 3.1, 3.2 answered by using Jacque's scripts as the baseline;
8.1 pending her confirmation), this session's scope shifted from rerunning my
own `scripts/anaita/` pipeline to assembling the agreed final directory,
`scripts/project/`, from Jacque's already-completed R 4.4.1 runs — per the
group's "no reruns where we don't have to" agreement, since those runs already
produce the DEG and fgsea numbers and changing a parameter that matches
nothing already run would be the only thing to justify a rerun.

### scripts/project/: renamed, not rewritten
- Reviewed Jacque's `scripts/jacque/` scripts (`tximport_mouse.R`,
  `sva_mouse.R`, `authors_sv1.R`, `deseq2_mouse.R`, `fgsea_mouse.R`,
  `compare_to_paper.R`, and their `.sh` wrappers) against the group's final
  decisions and against what Ildiko's original run established, to confirm
  nothing needed to change before copying them in.
- Copied into `scripts/project/` as steps `06`–`12`, renumbered from the
  upstream steps (`01`–`05`, kept as-run, not rerun). Only paths, file names,
  and comments changed (`scripts/jacque/` → `scripts/project/`,
  `results/.../jacque/r441/...` → `results/project/...`,
  `scripts/jacque/samplekey.txt` → `metadata/sample_sheet.tsv`); every line of
  analysis code is unchanged, confirmed by diffing each file against the
  original.
- Added `collect_final_results.sh`: copies Jacque's existing DESeq2, fgsea,
  and comparison results into `results/project/` without rerunning, and
  writes `PROVENANCE.txt` recording the commit and source folders. Ran
  successfully; `results/project/deseq2/`, `fgsea/`, `comparisons/`, `sva/`,
  and `tximport/` are all populated, including the `allGEO_no97` sensitivity
  runs (confirmed present after Jacque's `no97-test` branch merged to main,
  commit `c7e4b0e`).
- Added `run_all.sbatch`: reproduces every R step from the kallisto output in
  one chained job, for anyone who wants to rerun rather than collect. Not
  needed to produce the committed results.

### New: 10_fig1D_heatmap.R, 11_fig2_volcano.R
No one had shared a Fig. 1D or Fig. 2 script, so these are new, reading only
from the collected `results/project/` tables (no DESeq2/fgsea rerun):
- Fig. 1D: both rankings (stat, log2FC) side by side (votes 4.1/5.3); −4 to
  +4 fixed colour scale matching the published legend (vote 5.2); published
  pathway set and order via an optional `metadata/fig1D_pathways.txt` (vote
  5.1 — file not yet added, so it currently falls back to all tested
  pathways).
- Fig. 2: padj < 0.05 threshold (vote 6.1); labelled genes via an optional
  `metadata/fig2_labelled_genes.tsv`, falling back to the top 10 per contrast
  (vote 6.2); Gm28040 always labelled by Ensembl ID (ENSMUSG00000115958,
  confirmed in Table S2 per Jacque's strand check), because GENCODE vM30 has
  a second, barely-expressed gene with the same symbol; genes with
  baseMean < 5 coloured separately from other significant genes (vote 6.3),
  since DESeq2's outlier check flags none of them with SV1 in the design.

### Figure scripts: blocked on ggplot2, not a script bug
Neither script had run successfully as of this entry. In order:
1. `library(ggplot2)`: not installed anywhere accessible. Jacque's R 4.4.1
   library is in her personal `/courses/BINF6430.202710/students/caldwell.ja/...`
   folder, which denies `ls`/read access to other accounts (confirmed:
   `ls: cannot access ... Permission denied`).
2. Installed ggplot2 into a personal library (`~/binf6430_r441_lib`), added to
   `.libPaths()` ahead of the shared library in both figure scripts (not
   touching `R_LIBS_USER` globally, so steps 06–12 still default to Jacque's
   library as before).
3. `install.packages("ggplot2", dependencies = TRUE, ...)` failed on 8
   optional "Suggests" packages needing system C/C++ libraries not
   installable here (`sf`, `vdiffr`, `ragg`, `svglite`, `systemfonts`,
   `textshaping`, `units`, `xml2` — GDAL, freetype, libxml2). Some genuinely
   required packages were silently skipped alongside them: `library(ggplot2)`
   then failed one missing package at a time as each was installed
   individually (`rlang` → `R6` → `tibble`), because interactive tests kept
   reporting false passes — traced to `R_LIBS_USER` still pointing at
   Jacque's library in the same shell session, where R's dependency resolver
   could confirm a specific package file exists (directory traversal) even
   though it cannot list the directory's contents (`ls` denied), so some
   packages were wrongly treated as "already satisfied."
4. Fix applied: `install.packages(..., dependencies = c("Depends","Imports",
   "LinkingTo"))` — installs every package ggplot2 actually requires to
   load, transitively, without pulling the optional extras that fail on
   missing system libraries. Updated `00c_install_figure_deps.R` with this
   and a comment explaining why (see its header comment for the full
   debugging trail).
5. Also updated `10_fig1D_heatmap.sh` / `11_fig2_volcano.sh` to override
   `R_LIBS_USER` to the personal library after sourcing `00_env_r441.sh`,
   scoped to just these two wrappers, so they stop referencing Jacque's
   inaccessible path at all (steps 06–12 unaffected).
6. Despite the fix, resolution was still inconsistent between interactive
   shells and batch jobs in this session (further `tibble` error after the
   fix), most likely because `R_LIBS_USER` was still exported from an
   earlier `source env_r441.sh` in the same interactive shell. Did not fully
   resolve by the end of this session.

### Conclusion: this is a reproducibility problem, not a bug to patch around
Jacque's R 4.4.1 environment cannot be rebuilt by anyone but her, because its
one and only record is a personal, permission-restricted library path. That
is the structural issue a reproducibility study should not have in its own
pipeline. Raised to the group (Teams, this date): proposing a shared,
version-controlled environment (conda `environment.yml` or `renv.lock`)
that any of us — or a grader — could rebuild from a file committed to the
repo, rather than continuing to work around the permissions wall.

### Repo state
- Branch `final-directory` pushed; PR opened against `i-polyak/BINF6430_Final`
  (`main` ← `final-directory`).
- Committed: `scripts/project/` (all of 00–12, `checks/`, `collect_final_results.sh`,
  `run_all.sbatch`, `README.md`), `metadata/sample_sheet.tsv`,
  `results/project/` (collected DESeq2/fgsea/comparisons/sva/tximport,
  `PROVENANCE.txt`), `logs/project/`.
- Not committed / not working: `results/project/figures/` — figure scripts
  still blocked as above.

### Summary
Final directory assembled and pushed from Jacque's existing, already-agreed
runs, with no analysis rerun; only the two new figure scripts remain
unrun, blocked by an environment that only one account can rebuild. Raised
as a group decision (shared environment file) rather than solved by further
workarounds.

---

## 2026-11-29 (cont.) — Permissions fix attempted, still blocked; moving to a shared environment

- Jacque ran `chmod +xr` on the `/courses/.../Rlib_r4.4.1_bioc3.20` directory
  to try to open read access for other accounts. Confirmed she runs her
  scripts with conda deactivated throughout, so the channel-priority issue
  Marcus flagged doesn't apply to her setup.
- Retested: `ls /courses/BINF6430.202710/students/caldwell.ja/6430/final_proj/lib/Rlib_r4.4.1_bioc3.20`
  still returns `Permission denied`. The `chmod` likely only touched one
  directory in the chain (e.g. the library folder itself) while a parent
  directory (`final_proj/`, `lib/`, or higher) remains restricted, since
  directory traversal requires execute permission on every directory from
  `/courses/` down, not just the final one.
- Decision: stop trying to fix permissions on a personal `/courses/` path.
  Move to a shared, version-controlled environment file (conda
  `environment.yml`) that any of us can rebuild independently, as proposed
  in the earlier Teams message. This is the actual fix for the
  reproducibility problem, not another permissions workaround.

### Next steps (not yet done)
- Ask Jacque to export her installed package list (`installed.packages()` to
  CSV, or `renv::snapshot()` if she used renv) and share it.
- Build `environment/project/environment.yml` from that export.
- Commit it with a short README note on how to rebuild
  (`conda env create -f environment.yml`).
- Revert the personal-library workaround in `10_fig1D_heatmap.sh`,
  `11_fig2_volcano.sh`, `10_fig1D_heatmap.R`, `11_fig2_volcano.R` (the
  `FIGURE_LIB` override and `.libPaths()` prepend), once the shared
  environment is in place, so all scripts in `scripts/project/` draw from
  one environment instead of a second, personal one.

### Summary
Permissions fix didn't resolve the access problem. Rather than keep chasing
it, decided with the group to build a shared conda environment file instead
— the reproducible fix the earlier Teams message already proposed.

---

## Open items
- Get Jacque's package list, build `environment/project/environment.yml`,
  commit it, then rerun the two figure scripts under the shared environment
  (see the 2026-11-29 (cont.) entry above).
- Add `metadata/fig1D_pathways.txt` (26 published pathways, in order) and
  `metadata/fig2_labelled_genes.tsv` (the paper's labelled genes) so the
  figures match votes 5.1 and 6.2 exactly, rather than falling back to all
  pathways / top-10-by-padj.
- Confirm Jacque's SV1 implementation (rounded vs unrounded counts, model
  matrices) and the fgsea duplicate-symbol rule against her actual
  `sva_mouse.R` / `fgsea_mouse.R` — done this session (see decision log
  entries A07/A12 equivalents) — but not yet cross-checked against Ildiko's
  own scripts, which have not been shared.
- R1 vs R2 GC overlay for the seven GC-warning files (optional, lower
  priority than the above).
- `scripts/anaita/` is not being rerun. It stays as originally run; only
  comments are added, marking where a later choice (prefilter, gene types,
  seed placement, etc.) differed from what my own scripts originally did,
  for documentation purposes.
## 2026-12-01 — Figures finally rendering: disconnect, reinstall, stale override, PNG support

- Picked back up from 2026-11-29's correction (install_r441.R is the right,
  reproducible per-account setup; no shared conda/renv needed).
- First attempt failed: `scripts/project/00_install_r441.R` didn't exist on
  the `final-directory`/`anaita-cleanup` branches (never actually copied
  over from `scripts/jacque/`). Ran `scripts/jacque/install_r441.R` directly
  instead, pointed at my own `/courses/.../lashley.an/Rlib_r4.4.1_bioc3.20`.
- Got disconnected from Explorer mid-install. Reconnected, re-set the
  environment (module/export don't persist across sessions), and found the
  install had left a corrupted library: folders existed (ls showed 109
  packages, including tibble) but `library(tibble)` failed inside a batch
  job with "there is no package called 'tibble'" -- a partial/interrupted
  write looked complete from a directory listing but wasn't.
- Fix: wiped the library (`rm -rf "$R_LIBS_USER"`) and reinstalled inside
  `tmux`, so a future disconnect can't kill the install again. Verified
  properly this time: `library(tibble); library(ggplot2)` actually loads,
  not just "the folder exists". Versions matched Jacque's committed
  `environment/jacque/r441_bioc320_packages.tsv` exactly (ggplot2 3.5.1,
  rlang 1.1.5, tibble 3.2.1).
- Figures still failed after the clean reinstall, with the identical
  "no package called 'tibble'" error -- traced to a leftover bug of my own:
  `10_fig1D_heatmap.sh`/`11_fig2_volcano.sh` still had the `FIGURE_LIB`
  override added in an earlier (now-obsolete) workaround, silently
  re-pointing `R_LIBS_USER` at a different, incomplete personal library
  (`$HOME/binf6430_r441_lib`) right after the diagnostic log printed the
  correct path. The matching `.libPaths()` prepend was also still present in
  both `.R` scripts. Removed all four instances.
- Next failure, much further along (DEG summary table printed correctly,
  ggplot object built): `ggsave()` to `.png` failed with "no png support in
  this version of R" -- this R 4.4.1 module build lacks PNG/Cairo graphics
  support (a system-library limitation, not a package issue). Removed the
  `.png` ggsave() calls from both scripts; kept `.pdf` only (R's PDF device
  has no external dependency).
- Both figures now render: `Fig1D_NES_heatmap_allGEO_sv1.pdf` (~10 KB),
  `Fig2_volcano_allGEO_sv1.pdf` (~2.3 MB), `Fig2_DEG_counts_allGEO_sv1.tsv`.
  Committed and pushed to `final-directory`.

### Summary
Four distinct, unrelated problems stacked on top of each other: a missing
file path, a connection-interrupted install, my own leftover workaround
code, and an R-build limitation. Each layer had to be fully resolved and
re-verified (not assumed fixed) before the next one became visible. Final
pipeline now produces both required figures end to end.
