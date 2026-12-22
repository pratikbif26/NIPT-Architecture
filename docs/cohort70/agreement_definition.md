# Definition of "the arms agree" (written 2026-12-21 15:33 IST, before any P3 or P4 number was looked at)

Caveat: karyotypes are unknown. Agreement between arms says nothing about correctness. Two arms can agree and both be wrong.

Honest context: the P2 main run table (`main_run_tests.tsv`) was already seen before this file was written. Its `agree` column used the rule in `analysis_rules.md` item 3, which was written at 10:10 IST before any analyze.nf result. This file restates that rule exactly and adds secondary measures. Nothing is changed. P3 (timing) and P4 (reference-size experiment) numbers have not been computed or viewed.

## Primary definition (decides the stop rule; unchanged)
- Chromosomes: autosomes chr1 to chr22 only. chrX and chrY are not used.
- Arm 1 flags a chromosome when the absolute WisecondorX `zscore` in `_statistics.txt` is above 3, parsed by `bin/parse_wcx_stats.py`.
- Arm 2 flags a chromosome when the absolute NIPTeR `regression_z` is above 3. `regression_z` is the median of the four NIPTeR regression models, as the pipeline consensus uses.
- Both use the same threshold of 3 on every autosome. This is not the screen rule (3 on chr13/18/21, 4 elsewhere), which applies only to the control outlier screen.
- A sample agrees if and only if the two flagged sets are identical. Both empty counts as agreement. The direction of Z is not compared.
- Sub-chromosomal segments are not part of agreement. They are counted separately.
- A no-call sample (FF gate) is excluded from the denominator and listed in `failures.md`.
- Stop rule: disagreement on a majority of samples in a group.

## Secondary measures (descriptive only, never used for a decision)
- Any-flag agreement: both arms flag at least one autosome, or both flag none.
- Jaccard overlap of the flagged sets, per sample.
- Cohen's kappa over all sample x chromosome calls. Calls within a sample are not independent, so any interval on it is optimistic.

## Application to P4
The same definition is applied per draw, for held-out controls and for tests, at every reference size. Held-out controls are assumed euploid; that is an assumption.
No threshold is changed.
