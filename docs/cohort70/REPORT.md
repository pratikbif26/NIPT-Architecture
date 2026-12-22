# Cohort70 study: report (DRAFT, written 2026-12-22)

## Read this first

Karyotypes of all 70 samples are unknown. They are not in ENA or in the source paper. Every statement below is therefore about how two analysis arms behave, not about whether either arm is correct.

- A flagged test sample is an unconfirmed outlier. It is never a detection.
- A flagged held-out control is a false positive only if that control is euploid. That is an assumption. Five of the original 50 controls were flagged by the screen, so euploidy is not guaranteed for the other 45.
- Sensitivity and specificity cannot be computed from these data, and none are reported.
- Agreement between the two arms says nothing about correctness. Two arms can agree and both be wrong.

All numbers below come from tables in `docs/cohort70/` (named in each section) and from `PROGRESS.md`. No threshold or pipeline code was changed during the study.

## 1. What was measured

### 1.1 Design
- Data: 70 public NIFTY runs from SRP009039, 35 bp single-end reads, about 2M reads per sample. 50 controls and 20 tests, 10 and 4 per flowcell on 5 flowcells (FC6134RAAXX, FC6135BAAXX, FC6135DAAXX, FC6135VAAXX, FC629PPAAXX).
- Prep (`prep.nf`, 7 batches): 70 of 70 final BAMs, read gate PASS for all 70. Read retention was 63.8% to 74.9% (mean 72.3%). The lowest, SRR358477 (a test on FC6134RAAXX at 63.8%), was treated as a normal sample by author decision.
- Control outlier screen (rules fixed before any number, `screen_rules.md`): leave-one-out Z of autosome read fractions, flag at |Z| > 3 on chr13, chr18, chr21 and > 4 on other autosomes. Five controls were flagged (`z_plain.tsv`). The author excluded them from the reference without replacement.
- Arms (same commands and flags as `analyze.nf`): Arm 1 is WisecondorX (`newref --nipt --binsize 50000`, `predict --seed 42`). Arm 2 is NIPTeR (`regression_z`, the median of 4 models). A chromosome is flagged at |Z| > 3 on autosomes chr1 to chr22 for both arms (`analysis_rules.md`).
- "Arms agree" means the flagged autosome sets are identical (`agreement_definition.md`, written before any P3 or P4 number).
- Fetal-fraction gate: SeqFF at 0.04. The SeqFF weights are unvalidated.
- Intervals are Clopper-Pearson exact 95%. Per-call intervals treat the 22 chromosomes of a sample as independent, which they are not, so they are optimistic.

### 1.2 Main run (P2): 19 tests, reference of 44 controls (`main_run_tests.tsv`)
- Arm 1 flagged a median of 3 autosomes per test (maximum 13). Arm 2 flagged a median of 0 (maximum 2).
- The arms gave the same flagged set on 5 of 19 tests and different sets on 14 of 19. Of the 5 that agree, 4 have no flags in either arm.
- This was above the pre-set stop line ("disagree on most tests"). The author chose to continue, because explaining this disagreement was the purpose of P3 and P4.

### 1.3 Reference-size experiment (P4): `size_summary.tsv`, `size_draws_long.tsv`
Each draw builds a WisecondorX reference and a NIPTeR control group from flowcell-balanced controls. It then predicts the held-out clean controls and the 19 tests with both arms. 12 draws completed: sizes 10, 20, 30 (3 draws each), size 40 (2 draws) and size 44 (1 draw).

Held-out clean controls (assumed euploid). "Evals" counts a control once per draw in which it was held out.

| Size | Draws | Evals | Arm 1 controls with ≥1 flag [95% CI] | Arm 1 mean flagged autosomes | Arm 1 evals with ≥5 flagged | Arm 2 controls with ≥1 flag [95% CI] | Arm 2 mean flagged |
|---|---|---|---|---|---|---|---|
| 10 | 3 | 102 | 102/102 [0.964, 1.000] | 15.32 | 102 | 9/102 [0.041, 0.161] | 0.09 |
| 20 | 3 | 72 | 68/72 [0.864, 0.985] | 6.60 | 47 | 3/72 [0.009, 0.117] | 0.04 |
| 30 | 3 | 42 | 40/42 [0.838, 0.994] | 4.83 | 23 | 3/42 [0.015, 0.195] | 0.07 |
| 40 | 2 | 8 | 6/8 [0.349, 0.968] | 2.62 | 2 | 0/8 [0.000, 0.369] | 0.00 |
| 44 | 1 | none | no held-out controls | | | | |

The 19 tests (unconfirmed, karyotypes unknown):

| Size | Evals | Arm 1 tests with ≥1 flag [95% CI] | Arm 1 mean flagged | Arm 2 tests with ≥1 flag [95% CI] | Arm 2 mean flagged | Same flagged set | Mean Jaccard |
|---|---|---|---|---|---|---|---|
| 10 | 57 | 57/57 [0.937, 1.000] | 16.21 | 11/57 [0.100, 0.319] | 0.28 | 0/57 | 0.012 |
| 20 | 57 | 56/57 [0.906, 1.000] | 7.96 | 9/57 [0.075, 0.279] | 0.23 | 1/57 | 0.033 |
| 30 | 57 | 52/57 [0.807, 0.971] | 6.02 | 11/57 [0.100, 0.319] | 0.25 | 5/57 | 0.115 |
| 40 | 38 | 32/38 [0.687, 0.940] | 4.24 | 7/38 [0.077, 0.343] | 0.24 | 7/38 | 0.214 |
| 44 | 19 | 15/19 [0.544, 0.939] | 3.53 | 3/19 [0.034, 0.396] | 0.21 | 5/19 | 0.272 |

What the table shows:
- Arm 1's flag counts on held-out controls fall as the reference grows (15.32, 6.60, 4.83, 2.62 mean flagged autosomes at sizes 10, 20, 30, 40). They do not reach zero.
- At size 10, which matches the pilot's reference size, all 102 evaluations had at least 5 flagged autosomes. The pilot pattern (17 to 19 of 22 autosomes flagged by WisecondorX) is therefore reproduced in magnitude with a flowcell-balanced 10-control reference on held-out controls as well as tests.
- Arm 2 flags almost nothing at every size (0.04 to 0.09 mean flagged autosomes on held-out controls, no evaluation with ≥5 flags).
- The count of tests with identical flagged sets rises with size (0/57 to 5/19) because both arms flag fewer chromosomes, not because they flag the same ones. At size 44, the mean Jaccard overlap is 0.272.

Timings (`PROGRESS.md`): newref took about 250 s at size 10, 330 s at size 20, 420 s at size 30, 500 to 1000 s at size 40 and 507 s at size 44. The NIPTeR control-group build took about 150 s, 330 s, 550 s, 874 to 1261 s and 684 s. A single prediction took about 40 s per sample.

### 1.4 Batch-effect check by flowcell (P5, descriptive only)
Files: `p5_eta2_fractions.tsv`, `p5_eta2_armZ_heldout.tsv`, `p5_flag_rate_by_flowcell.tsv`, `p5_pca_scores.tsv`, `p5_pca.png`, `p5_SRR357992.tsv`.

- Flowcell eta² on autosome read fractions (clean 44): mean 0.547, maximum 0.715 (chr22). With no flowcell effect the expected value is about 0.093 (4/43).
- Flowcell eta² on held-out arm Z (mean Z per control over its draws): Arm 1 averaged 0.455, 0.388 and 0.356 at sizes 10, 20 and 30 (expected without an effect: 0.095, 0.103, 0.138). Arm 2 averaged 0.107, 0.103 and 0.132, which is about the expected value. Size 40 has 8 controls and is uninformative.
- PCA of the clean-44 fractions: PC1 explains 94.9% of the variance, with flowcell eta² 0.668 on PC1 and 0.397 on PC2.
- The 20 tests were projected onto the clean-44 PCA. Most fall inside the range of the clean controls. Two do not on PC1: SRR358499 (PC1 -0.01009) and SRR358477 (PC1 -0.00817), both on FC6134RAAXX, against a clean range of -0.00688 to 0.00935. On PC2, SRR358266, SRR358365 and SRR358477 fall just outside the clean range, and on PC3 SRR358477 does. SRR358477 is the sample with the lowest read retention (63.8%) and the highest Arm 1 flag count in the main run (13).
- Flag rates differ by flowcell. Arm 1 flags most on FC629PPAAXX and least on FC6135DAAXX among held-out controls at sizes 20 and 30. Arm 2 flags on tests are concentrated on FC6134RAAXX (mean 0.75 to 0.88 flagged autosomes per test at sizes 10 to 44) and are 0.00 on FC6135VAAXX and FC629PPAAXX at most sizes. Per-flowcell cells are small (3 to 24 evaluations), so intervals are wide (`p5_flag_rate_by_flowcell.tsv`).
- SRR357992 (kept in the clean set by decision): maximum |Z| in the leave-one-out screen was 1.44 (plain) and 1.52 (robust), both on chr9. Within its own flowcell (n = 10, descriptive, not a rule) its maximum |Z| is 6.21 on chr9. Arm 1 flagged 9.0 autosomes on average over its 4 held-out evaluations, against 10.19 for the other FC6134RAAXX held-out controls. Arm 2 flagged 0.0. Its PC1 rank is 27 of 44. By these measures it does not stand out from other controls on its flowcell, except in the within-flowcell comparison.

The batch-effect table supports one reading: flowcell strongly shapes the read fractions and Arm 1's Z, and does not clearly shape Arm 2's. It does not show that Arm 1's excess flags are batch artefacts, and it does not show that Arm 2 is right.

**Not run:** a comparison of a flowcell-matched reference against a flowcell-mismatched reference (PLAN.md P5 item c). It needs new reference draws, because every existing draw is flowcell-balanced. The author decided to skip it. No result for it exists.

## 2. What the data cannot show

- Sensitivity and specificity, positive or negative predictive value, and any detection rate. There are no known karyotypes.
- Which arm is correct. Arm 1 flags far more than Arm 2 at every size. Either could be wrong. Arm 1 flagging euploid controls would be a false-positive problem. Arm 2 flagging almost nothing could mean it is insensitive at these read depths.
- Whether the 14 of 19 disagreements in the main run are caused by reference size, flowcell, read length or read depth. The experiment shows how flags change with reference size and flowcell. It does not isolate a cause.
- Whether a reference larger than 44 would remove Arm 1's excess flags. The trend is downward but the largest reference tested is 44, and the held-out count at size 40 is 8.
- Anything about trisomy 13, 18 or 21 specifically. No sample has a confirmed karyotype and no chromosome-specific analysis was run.
- Behaviour on data with longer reads or higher depth.

## 3. Limitations

- **No karyotypes.** See above. Held-out controls are assumed euploid. Five of the original 50 controls were flagged by the screen and removed, which shows euploidy cannot be assumed.
- **Size 40 is weak.** Only 2 of the 3 planned draws completed (s40_r3 failed, see section 4), so size 40 has 8 held-out evaluations (4 per draw), and its held-out intervals are wide (for example 6/8 [0.349, 0.968]). The two size-40 draws also overlap heavily, because 40 is nearly all of the 44 clean controls, and a draw is a random subset of at most 44. Size 40 cannot support a trend claim.
- **Size 44 has no held-out controls.** Only the 19 tests are scored at size 44, and it is a single draw.
- **The largest reference is 44, not 50.** The 50 controls lost 5 to the outlier screen (SRR358410, SRR358029, SRR358337, SRR357943, SRR358508) and 1 to a NIPTeR failure (SRR358373, "non-conformable arrays", a documented NIPTeR limitation), leaving 44. Both exclusions were author decisions and none was replaced. The screen used plain read fractions with no GC adjustment (option B was not applied). Chromosomes with extreme GC (chr16, 17, 19, 20, 22) shift with library GC and flowcell, so some screen flags and some non-flags may reflect GC, not copy number.
- **Missing test sample.** The study had 20 tests, and 19 have results. SRR358266 (FC6135VAAXX) is a no-call at the fetal-fraction gate: SeqFF 0.0364, below 0.04. It is a gate result, not a WisecondorX or NIPTeR failure. The SeqFF weights are unvalidated, so the gate rests on an unvalidated estimate. SRR358266 is listed in `failures.md`.
- **Repeated draws and pseudo-replication.** Controls are held out in more than one draw. Rates are counts of evaluations (control × draw), not independent samples, and per-sample CIs are optimistic. Three draws per size is small.
- **Reproducibility not tested.** A check that re-running one draw reproduces the same Z (seed 42) was planned and was not run, by author decision. Reproducibility of the size-experiment results is therefore unverified.
- **Input-list checks done (2026-12-22).** The main-run reference control list equals the 44 clean controls. For all 13 draws, the draw list is a subset of the clean 44 with no duplicates, the held-out set is disjoint from it, drawn plus held-out equals the clean 44, and the 19 tests are disjoint from both. For the WisecondorX reference of each draw, the sample IDs in `newref.log` equal the draw list. The NIPTeR control-group log carries no sample IDs, so its inputs are checked only by the script (it takes the same draw list), not from the log. The per-draw `controls.txt` is a copy of the draw list made by the script.
- **Per-call intervals are optimistic.** The 22 chromosomes within a sample are not independent.
- **Multiple testing.** Each sample has 22 autosome tests at a fixed |Z| > 3 and no correction was applied. The thresholds were pre-set and not changed.
- **Data.** 35 bp single-end reads at about 2M reads per sample. Each chromosome fraction is noisy, most of all for small chromosomes.
- **Biomarker file.** `data/clinical/biomarkers.csv` holds synthetic IDs only. High-risk calls therefore read "Biomarkers Unavailable". This is a limitation, not a bug.
- **Flowcell design.** Flowcell counts are not equal after exclusions (FC6135BAAXX 7, FC6135DAAXX 7, others 10 clean controls). Flowcell-matched and mismatched references were not compared (section 1.4).
- **Sub-chromosomal segments** were counted separately and are not part of agreement.
- **Memory and environment.** Alignment ran with a 9 GB cap after an out-of-memory kill at 7 GB. This changes memory only; BWA-MEM output is thread-independent. The machine also ran another Docker job during part of P4. Timings from those periods may be inflated, and the cause of the NIPTeR hangs is unconfirmed.

## 4. What failed

| Item | What happened |
|---|---|
| Prep batch 1 | `bwa mem` for SRR358365 was killed at the 7 GB container cap (exit 137). Memory was raised (WSL 11 GB, ALIGNMENT cap 9 GB) and the batch resumed. All 70 samples then passed. |
| SRR358266 (test) | Fetal-fraction no-call (0.0364). 19 tests analysed. |
| SRR358373 (control) | NIPTeR "non-conformable arrays". Dropped from the reference for both arms. |
| 5 screened controls | Flagged by the outlier screen. Excluded from the reference. |
| s40_r1, first attempt | NIPTeR control-group build ran 10 h 20 min with no progress. Stopped. A same-settings retry finished in about 21 min and is the draw used. |
| s40_r3 | NIPTeR control-group build hung twice (2 h 12 min, then over 1 h with no progress after "Binning done"; normal is 15 to 21 min). Both attempts overlapped with another Docker job (load average 14 to 21). Cause unconfirmed. Not retried (author decision 2026-12-22). No result for this draw. |
| Parallel predictions | Three R processes in parallel did not finish a NIPTeR regression in 21 min (26 s alone). Predictions were run one at a time, as in the pipeline. |
| Study script bugs | A grep exit code under `set -e` at size 44 (no held-out controls) and an overflow in the interval code were fixed. No computation changed. Both are logged in `PROGRESS.md`. |

The `timeout 7200` guard in `run_size_draw.sh` kills only the docker client, not the container. The hung containers were stopped by hand by container ID.

## 5. Unexplained

- Why Arm 1 flags so many autosomes at small reference sizes and still flags 3.53 on average per test at size 44.
- Why Arm 2 flags almost nothing, and whether that is insensitivity or correct behaviour.
- Why the Arm 2 flags on tests concentrate on FC6134RAAXX.
- Why SRR358477 and SRR358499 (both FC6134RAAXX tests) project outside the clean control range on PC1.
- Why the NIPTeR control-group build hangs intermittently.

## 6. Files

`PLAN.md`, `PROGRESS.md`, `failures.md`, `analysis_rules.md`, `agreement_definition.md`, `screen_rules.md`, `main_run_tests.tsv`, `size_summary.tsv`, `size_draws_long.tsv`, `p5_*`, `z_plain.tsv`, `z_robust.tsv`, `z_within_flowcell.tsv`, `fractions.tsv`, `control_autosome_counts.tsv`, `test_autosome_counts.tsv`. Scripts are in `scripts/cohort70/`.
