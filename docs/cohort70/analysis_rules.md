# Analysis rules for the cohort70 study (written 2026-12-21 10:10 IST, before any analyze.nf or size-experiment result)

Caveat first: karyotypes are unknown. A flagged test sample is an unconfirmed outlier, never a detection. Held-out controls are assumed euploid; a flag there is a false positive only under that assumption (5 of the original 50 were already flagged by the screen, so euploidy is not guaranteed for the other 45 either).

1. Flagged autosome: |Z| > 3. Arm 1 = WisecondorX `zscore` in `_statistics.txt` (via bin/parse_wcx_stats.py). Arm 2 = NIPTeR `regression_z` (median of 4 models), as the pipeline consensus uses. No threshold is changed.
2. Sub-chromosomal segments are counted separately with the pipeline's own rule (any segment |z| > 3 in `_aberrations.bed`).
3. Arms disagree on a sample if their flagged-autosome sets differ. Stop condition: disagreement on most tests.
4. Implausible (pilot pattern): >= 5 autosomes flagged in >= half of the samples of a group. Stop condition.
5. Intervals: Clopper-Pearson exact 95%. Per sample = proportion of samples with >= 1 flagged autosome. Per call = flagged / (samples x 22); calls within a sample are not independent, so the per-call interval is optimistic.
6. Clean control set = 45 (50 minus SRR358410, SRR358029, SRR358337, SRR357943, SRR358508). SRR357992 stays in and is checked in the batch-effect phase.
7. Reference-size experiment: sizes 10, 20, 30, 40, 45; 3 seeded flowcell-balanced draws per size (1 for 45). Held-out = clean controls not drawn; tests are a separate, unconfirmed readout.
8. Free-space stop: vhdx size minus used, plus free on /mnt/d, below 12 GB.

## Amendment 2026-12-21 10:38 IST (author chose option 1; before any arm result)
SRR358373 fails NIPTeR bin_bam_sample ("non-conformable arrays"; the documented limitation) and is dropped from the reference set for both arms. Clean control set = 44 (cohort70_controls_clean.txt; the 45-set is kept as cohort70_controls_clean45.txt). Sizes are 10, 20, 30, 40, 44 (44 = full, 1 draw). --min_controls 44. Draw lists: docs/cohort70/draws_v2/ (docs/cohort70/draws/ is superseded, kept). Flowcell counts: BAAXX 7, DAAXX 7, others 10. Failed samples are reported as failures. SRR358266 (test) is a no-call by the FF gate (0.0364 < 0.04); 19 tests remain. No threshold changed.
