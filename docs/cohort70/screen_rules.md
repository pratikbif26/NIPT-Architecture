# Control outlier screen: rules (written before any numbers were computed)

Written: 2026-12-21 09:56 IST. No per-chromosome counts for the 50 controls had been computed or viewed when this file was written.

## Caveats first

- This is a purity check on the reference, not a diagnosis. A flagged control is an unconfirmed outlier. Karyotypes are unknown (not in ENA or the paper), so a flag may be aneuploidy, a technical artefact, or chance.
- Raw read fractions carry GC bias. Chromosomes with extreme GC (chr19, chr22, chr16, chr17, chr20) shift with library GC and flowcell. Without a GC correction, flags on those chromosomes may reflect GC, not copy number. This is a known limitation of the rule below.
- The screen makes 1,100 tests (50 controls x 22 autosomes). Under normality, about 0.4 chance flags are expected on chr13, chr18, chr21 (150 tests at |Z| > 3) and about 0.06 on the other chromosomes (950 tests at |Z| > 4). Real fractions are not exactly normal, so more chance flags are possible.
- Reads are 35 bp single-end at about 2M reads per sample, so each chromosome fraction is noisy, most of all for small chromosomes.
- Thresholds below are fixed here and are not tuned after seeing data.

## Rule (as specified by the author)

1. Input: the 50 final BAMs of the control samples (controls.tsv). The 20 tests are not touched.
2. Count reads per autosome (chr1 to chr22) with samtools idxstats on the final BAM.
3. Per control i and autosome c: fraction f(i,c) = reads on c / reads on all 22 autosomes.
4. Leave-one-out Z: compare f(i,c) with the other 49 controls: Z(i,c) = (f(i,c) - mean_{j!=i} f(j,c)) / SD_{j!=i} f(j,c) (sample SD, n-1).
5. Flag: |Z| > 3 on chr13, chr18, chr21; |Z| > 4 on every other autosome.
6. Flowcell, retention and test-sample data are not used in the flag decision.
7. Second table: the same Z within each flowcell (leave-one-out among the 10 controls of that flowcell). With n = 9 comparison samples the SD is itself noisy, so these Z values are descriptive only and are not used for flags.
8. No control is removed from controls.tsv by this screen. No reference is built. analyze.nf is not run.

## Proposed changes, NOT applied (author to decide before computing)

A. Robust Z (median and MAD*1.4826 of the other 49) instead of mean and SD. Reason: one true outlier among the 49 inflates the SD and hides other outliers (masking). Cost: with n = 49 the MAD is a bit noisier, and the thresholds were not calibrated for it.
B. GC adjustment: fit a per-sample correction of f(i,c) against chromosome mean GC (for example residual after a linear regression of f on chromosome GC across the 22 autosomes within each sample), then Z on residuals. Reason: removes the main systematic source of between-sample variation. Cost: needs a GC table per chromosome (hg19 or whichever build the BAMs use), and it can absorb a real large-chromosome aneuploidy into the fit.
C. Report both the plain and the robust Z side by side, flag on the plain rule only (as specified), and use the robust column only to note disagreement.

Default if no answer: the rule above exactly, with no A or B. Option C costs nothing extra and is not used in decisions.

## Decisions recorded 2026-12-21 10:00 IST (before the screen was run)

- Option C chosen: compute plain leave-one-out Z and robust Z (median and 1.4826*MAD of the other 49). Flags use the plain Z only. Robust Z is a sensitivity check. Option B (GC adjustment) is not applied.
- Decision rule: if 5 or more controls are flagged on the plain rule, nothing is dropped automatically. The pattern by flowcell and by chromosome is reported and the author decides.
- No control is dropped, no reference built, analyze.nf not run.
