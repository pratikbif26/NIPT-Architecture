# Plan: NIPT cohort70 study, phases 3 to 8 (unattended run)

## Context
Pilot (10 controls, 4 tests) failed: WisecondorX flagged 17-19 of 22 autosomes in every test (docs/limitations.md, unchanged). New study: 70 NIFTY samples (SRP009039), 50 controls + 20 tests, 5 flowcells. All 70 are aligned (`results_cohort70/Summary_Reports/2_Alignment`). Karyotypes unknown: any flagged sample is an unconfirmed outlier, never a detection. Goal: find out whether a larger, screened reference makes the pipeline plausible, how reference size and flowcell affect false flags, and write it up honestly.

## Already done (do not redo)
Outlier screen of 50 controls (docs/cohort70/: screen_rules.md, z_plain/z_robust/z_within_flowcell.tsv, fractions.tsv, control_autosome_counts.tsv, controls_pca_by_flowcell.png; scripts/cohort70/count_autosomes.sh, screen_controls.py). Result: 5 flagged on plain rule (chr21: SRR358410, SRR358029; chr18: SRR358337, SRR357943; chr13: SRR358508). The 5-or-more rule fired and the author decided (below). Flowcell explains ~50-65% of variance on most chromosomes (eta^2); PC1 = 78%.

## Author decisions (2026-12-21)
- Clean control set = 50 minus the 5 flagged = **45** (SRR357992 stays in; its 7-chromosome within-flowcell pattern is tracked in the batch-effect phase).
- Reference-size experiment held-out = clean controls not drawn; the full set is evaluated on the 20 tests only (secondary readout at every size).
- Option B (GC adjustment) not applied. No threshold changed anywhere.

## Findings from reading the code (drive the design)
- `analyze.nf` reads `params.input_bams/metrics/fastp` defaulting under `params.summary_dir` (= `outdir/Summary_Reports`). Run with `--input_bams`, `--input_metrics`, `--input_fastp` pointing at `results_cohort70/Summary_Reports/...`, and a **new** `--outdir results_cohort70_analysis` so nothing in `results_cohort70` or `results/` is written. `--summary_dir` follows outdir.
- Required: `--seqff_weights public_test/seqff_weights` (exists), `--control_samples`, `--test_samples`, `--min_controls`, `-profile docker`. Reference path is `<outdir>/reference/nipt_study_baseline.ref`; a fresh outdir forces a build.
- `analyze.nf` gates all 70 BAMs (read gate, SeqFF, FF gate 0.04), bins only controls+tests, builds ref + NIPTeR group from the controls it is given. `maxForks 1` on binning/ref/arms, 6 GB cap. `errorStrategy finish`.
- `data/clinical/biomarkers.csv` has only synthetic IDs, so high-risk calls will read "Biomarkers Unavailable". Recorded as a limitation, not a bug.
- config traces/timeline write to `<outdir>/reports` (overwrite on).
- For the size experiment `analyze.nf` is too heavy per draw (re-gates and re-bins all samples). Use the study's own commands directly: reuse the `.npz` files from step 2 (`<outdir>/Summary_Reports/4_Binning`), `WisecondorX newref --nipt --binsize 50000` / `predict --seed 42` (same flags as analyze.nf), and `bin/build_nipter_control_group.R` / `bin/run_nipter_regression.R` unchanged, all through the project container. Parse with `bin/parse_wcx_stats.py`.

## Phases (log each in docs/cohort70/PROGRESS.md: phase, status, key numbers, decisions, next step, timestamp)

**P0 Setup.** Write PLAN.md (this plan) and PROGRESS.md in docs/cohort70/. Write `cohort70_controls_clean.txt` (45 IDs) and a pre-registration file `docs/cohort70/analysis_rules.md` with date/time BEFORE any result: (a) a chromosome is "flagged" when |Z| > 3 (WisecondorX `zscore` from `_statistics.txt`; NIPTeR `regression_z` median, same as pipeline consensus); (b) sub-chromosomal segments counted separately with the pipeline's own rule (|z| > 3); (c) arms "disagree" on a sample if one arm flags >=1 autosome and the other none, or flagged sets differ; stop condition = disagreement on a majority of tests; (d) "implausible" = >= 5 autosomes flagged in >= half of samples (pilot pattern); (e) Clopper-Pearson 95% exact intervals, per sample (>=1 flagged autosome) and per call (sample x 22, with the independence caveat). `cohort70_controls.txt` and `control_ids.txt` are not edited.
Check free space (vhdx size minus used, plus /mnt/d free) before each long job; stop if < 12 GB.

**P1 Control set decision.** Already decided (45). Record in PROGRESS.md; write the clean list; per-flowcell counts after exclusion are DAAXX 7, BAAXX 8, others 10.

**P2 Main run (step 2).** `nextflow run analyze.nf -profile docker --outdir results_cohort70_analysis --input_bams ... --input_metrics ... --input_fastp ... --control_samples cohort70_controls_clean.txt --test_samples cohort70_tests.txt --min_controls 45 --seqff_weights public_test/seqff_weights -work-dir work_analysis` in the background with nohup, log to batches/analysis.log. If a gate drops a control, `--min_controls 45` stops the run (stop condition: report and ask). Poll 10-20 min. Time it (also gives the newref and NIPTeR-group timing). Collect: no-call report, per-test arm 1 and arm 2 chromosome Z, flagged counts, SeqFF FF values, consensus calls, arm agreement. Pilot-pattern check per pre-registered rule; if triggered, stop and ask.

**P3 Timing (before P4).** Time one `newref` (size 10 and size 45) and one `predict`, one NIPTeR control-group build (size 10) and one `run_nipter_regression` from the P2 trace and a direct run. Estimate total P4 time; write to PROGRESS.md. (From README: 20 BAMs of 150k reads took ~9 min for NIPTeR; real BAMs are ~2M reads, so expect longer.)

**P4 Reference-size experiment (step 3).** Script `scripts/cohort70/size_experiment.py` (draw lists, driver) + `scripts/cohort70/run_size_draw.sh`. Sizes 10, 20, 30, 40, 45; R = 3 seeded random draws per size (seed in file), flowcell-balanced: equal per flowcell where feasible, DAAXX capped at 7 and BAAXX at 8 (size 40 is therefore nearly all of the clean set, so its draws overlap heavily; the full set is a single deterministic draw, R=1). Draw lists are written to docs/cohort70/draws/ before running. Per draw: build WisecondorX ref and NIPTeR group from the drawn controls; predict held-out clean controls (not drawn) and the 20 tests with both arms. Held-out counts: 35, 25, 15, 5, 0 controls. Count flagged autosomes per sample and arm, Clopper-Pearson CIs per size, plus per-draw spread. Held-out controls are assumed euploid, so flags there are false positives only under that assumption. Tests are reported separately as unconfirmed. Runs in the background, one draw at a time, results appended per draw so a restart resumes. Estimated disk: npz small; refs ~tens of MB; NIPTeR rds small; delete nothing.
Size 10 draws match the pilot's reference size, giving a direct check of whether the pilot's failure reproduces with a flowcell-balanced 10.

**P5 Batch-effect check (step 4).** From P2/P4 outputs and the screen tables: (a) per-chromosome eta^2 of flowcell on fractions (already computed) and on the arm Z of held-out controls; (b) flagged-autosome rate by flowcell among held-out controls and tests; (c) a flowcell-matched versus flowcell-mismatched reference comparison on held-out controls if the draws allow it (e.g. size-10 reference drawn from one flowcell vs balanced); (d) PCA with the clean 45 and the 20 tests projected (descriptive); (e) SRR357992 check. No test hypotheses beyond descriptive rates and intervals; no new thresholds.

**P6 Write-up (step 5).** `docs/cohort70/REPORT.md`, caveat first, written like docs/limitations.md: what was run, design, the unconfirmed-karyotype caveat, results tables, what failed, what is unexplained, limits (35 bp, ~2M reads, biomarker file synthetic only, SeqFF weights unvalidated, R=3 draws, overlapping size-40 draws, held-out euploidy assumed, multiple-testing). Add a new section to docs/limitations.md for the cohort70 study; the pilot section stays byte-identical (check with a diff of that block). No claim of detection.

**P7 Finish.** Final state to PROGRESS.md; short report (<= 15 lines).

## Autonomy and stops
Decide alone: scheduling, file layout, script details, same-setting retries, small study-script bug fixes (logged). Stop and ask: exit 137 or a step failing twice; real free space < 12 GB; the arms disagree on most samples; implausible results (pilot pattern); any threshold/parameter/pipeline code change; any deletion; a decision that changes conclusions; extra controls flagged by a changed rule. Thresholds and decision rules go into docs with date/time before the numbers they apply to (P0 file).
Never: delete outside own temp/work dirs, touch ~/DISS/results, remove Docker images, edit control_ids.txt, push to git, present an unconfirmed outlier as a detection.

## Critical files
Read-only inputs: analyze.nf, nextflow.config, bin/*.py/*.R, controls.tsv, tests.tsv, cohort70_controls.txt, cohort70_tests.txt, public_test/seqff_weights.
New: docs/cohort70/{PLAN,PROGRESS,analysis_rules,REPORT}.md, docs/cohort70/draws/, cohort70_controls_clean.txt, scripts/cohort70/{size_experiment.py,run_size_draw.sh,summarise.py}, results_cohort70_analysis/, work_analysis/, batches/analysis.log.
Modified: docs/limitations.md (new section appended only).

## Verification
- P2: `no_call_report.tsv` empty or explained, 20 tests each have `_summary.json`, arm outputs exist, trace shows no failed task; control IDs in `<ref>.controls.txt` equal `cohort70_controls_clean.txt`.
- P4: each draw's reference `.controls.txt` equals its draw list; held-out and drawn sets are disjoint; counts per draw logged; re-running one draw reproduces the same Z (seed 42).
- Stats: Clopper-Pearson checked against a known case (0/10 gives upper 0.308).
- Write-up: every number in REPORT.md traced to a table file under docs/cohort70/; pilot block in limitations.md unchanged.
