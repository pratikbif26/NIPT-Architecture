# Dissertation limitations (running record)

## Control group size (recorded, threshold not changed)

- The pipeline default is `min_controls = 20` (`nextflow.config`, `analyze.nf`). WisecondorX recommends about 50 samples for `newref --nipt`.
- The cohort has 10 samples in total. `control_ids.txt` lists 10 sample IDs. The default minimum of 20 therefore cannot be met, and a run without an override stops with "only N control sample(s) passed the gates".
- Any lower minimum is a statistical decision for the author. It is not set in code. Results from a reference or control group built from fewer than 20 (or about 50) samples must be reported as exploratory, with wider uncertainty in the reference variance and the regression-based Z-score (NIPTeR splits the controls 60/40 into train and test sets).
- If every sample is a control, no sample is left to be called. See the open question in the T6 review.

Decision (author): run with `--min_controls 10`; the default of 20 is left unchanged in the code. All 10 samples in the cohort are confirmed euploid controls.

Limitation to report: the cohort of 10 is below the default minimum of 20 (and below WisecondorX's recommended ~50), so the Z-score reference is weaker: the reference variance is estimated from few samples, NIPTeR's regression trains on about 6 of the 10 controls, and false-positive and false-negative rates at |Z| > 3 are higher than with a larger reference.

Consequence: because all 10 samples are controls and controls are never called, no sample is left to be tested with the current control/test split. Calling these samples would need either a separate test set or a leave-one-out design; neither is implemented.

## SeqFF implementation (decision recorded, not yet validated)

- `bin/seqff_predict.py` follows the public port at github.com/yaotianran/seqFF (usable bins = `BinFilterFlag == 1`, 52,611 bins; all-bin counts scaled by the sum over usable bins; reads with flags 0x4, 0x100 or 0x800 excluded).
- A second public Python port (author's local `seqff_source/seqff.py`) uses `GC > 0.316 and FRS != NA` (57,477 bins) and scales by the autosomal sum. The two disagree on 4,866 bins, so they give different fetal fractions.
- Decision (author): keep the `BinFilterFlag` rule.
- Not validated against the original R script in the Kim et al. 2015 supplement (Prenat Diagn 35:810, doi 10.1002/pd.4615). The weights come from a third-party copy and are not stored in the repository. Verify both against the supplement before reporting fetal fractions as SeqFF values.

## NIPTeR arm (observed on synthetic BAMs, 2026-12-19)

- `bin_bam_sample` sizes each strand's bin matrix from that strand's highest read position, and `gc_correct` needs the sample to have exactly the 4,985 chr1 bins of its hg37 table. If the forward and reverse strands end in different bins, or a read falls in the last 621 bp of chr1, NIPTeR fails with "non-conformable arrays". Real shallow cohorts (>= 1M reads) almost always satisfy this, but a failed sample must be reported as a failure, not silently dropped.
- Building a control group from 20 BAMs of 150,000 reads each took about 9 minutes. Expect it to scale with cohort read counts.
- With about 20 controls, a euploid synthetic sample reached a standard Z of 4.3 on one chromosome (regression Z 2.5), so small control groups raise the false-positive rate at the |Z| > 3 threshold. This supports the existing control-size limitation.

## Fake chromosome ideograms (known, not fixed)

- `bin/generate_chromosome_ideograms_fixed.py` (the version the pipeline runs) draws the same four fixed band blocks for every chromosome. They are decorative and are not real cytoband patterns. Real ideograms need a cytoband file (`--cytoband`). Do not present these images as cytogenetic ideograms.

## Reference reuse checks (known, not built)

- A prebuilt WisecondorX reference is reused only if `<ref>.controls.txt` exists next to it. The contents are not compared with the current `--control_samples` list or the test samples, so a stale reference built from other samples could still be reused.
- A control ID in `--control_samples` that matches no BAM is ignored silently whenever enough other controls pass the gates. Check the control list against the run's sample names by hand.

## Other open points

- `regression_z` is the median of the four NIPTeR regression-model Z-scores (chosen by Claude on the author's delegation; on synthetic data the four models disagreed by more than 1 Z-unit on some chromosomes, so a single model depends heavily on the random train/test split). Each model's Z is kept in `reg_z_m1..reg_z_m4`. This summary is a design choice, not a published NIPTeR rule, and should be stated in the methods.
- The SeqFF port and the NIPTeR scripts were first tested only on synthetic data. They have since run end to end on 14 real public NIFTY samples (see the next section), but their outputs have not been validated against known results.

## Observed result: real-data smoke test with a 10-control reference

On 14 public NIFTY runs (ENA study SRP009039; single-end, 35 bp reads, about 2.0M reads per sample after the MAPQ 30 and duplicate filter, unknown karyotypes), `prep.nf` and `analyze.nf` both ran to completion with no failed task. Ten runs, assumed euploid, built the WisecondorX reference and the NIPTeR control group. The other four were analysed against them.

The results are not biologically plausible, so they are not accuracy evidence:

- WisecondorX (Arm 1) gave a chromosome-level |Z| above 3 on 17 to 19 of the 22 autosomes in every one of the four samples. Examples are chr13 from -14.9 to -42.1 and chr22 from +22.9 to +45.3. It also reported 41 to 93 sub-chromosomal segments per sample, many with |z| above 10. A real aneuploidy affects one or a few chromosomes, not most of them.
- NIPTeR (Arm 2) was much quieter: three or fewer chromosomes per sample above |3| in regression_z, and none in two samples. The two arms disagreed on two of the four samples.
- SeqFF gave fetal fractions of 7% to 22%, which is higher than usual for shallow WGS. The weights are third-party and unvalidated.
- The no-call report was empty, so the High Risk calls came from unreliable Z-scores, not from the gates.

Likely contributors, not yet tested: a reference built from only 10 controls (WisecondorX recommends about 50); a depth of about 60 reads per 50 kb bin with 35 bp reads; and systematic differences between runs. The sub-chromosomal CNV rule (any segment with |z| above 3 is reported) is not specific at this depth and reference size. No threshold was changed. Results from a reference of this size should not be reported as detection results.

### Follow-up checks on that result (observed, cause unexplained)

- With 10 controls, about 2.9M raw reads per sample and 35 bp reads, WisecondorX flagged 17 to 19 chromosomes and 41 to 93 segments in all 4 test samples.
- The 10 controls were predicted against the reference built from them (in-sample). They flagged 0 chromosomes and had 2 segments each. This is expected, because the reference was built from them. It does not show that the reference works for new samples.
- Study, instrument, layout, read length and depth match between the controls and the test samples (SRP009039, Illumina Genome Analyzer II, single-end, 35 bp, mean raw reads 2.84M versus 2.89M). None of these explains the difference. The metadata file used has no library-prep field and no run or flowcell ID, so a batch effect is not ruled out, only not visible in these fields.
- Leave-one-out was not possible. WisecondorX `newref` stops with "Provide at least 10 samples to enable the generation of a reference", so a 9-sample reference cannot be built from 10 controls.
- The no-call gates stayed empty, so they did not catch the unreliable calls.
- The cause is unexplained. No threshold, parameter or the 50 kb bin size was changed.

Conclusion: the pipeline runs end to end on real data, but its accuracy is unvalidated. A larger control set of confirmed euploid samples is needed before any result is reported as a detection result.

- The ALIGNMENT memory cap in `nextflow.config` was raised from 7 to 9 GB after SRR358365 was OOM-killed (exit 137) at 7 GB; this does not change results because `bwa mem -K` is fixed.

## Cohort70 control outlier screen: pre-set rules and SeqFF weights (recorded 2026-12-21 15:30 IST)

- The screen rules were fixed before any per-chromosome count was computed. `docs/cohort70/screen_rules.md` was written at 09:56 IST and its decisions at 10:00 IST; the screen outputs are dated 10:01 IST. This entry is a later copy, not the original record.
- Flag a control when its leave-one-out plain Z is above 3 in absolute value on chr13, chr18 or chr21, or above 4 on any other autosome. Robust Z is a sensitivity check only and is not used for flags.
- If 5 or more controls are flagged, none is dropped automatically. The author decides after the pattern by flowcell and chromosome is reported.
- No GC adjustment is applied. Flags on chr16, chr17, chr19, chr20 and chr22 may reflect GC bias, not copy number.
- SeqFF is not validated against the Kim et al. supplement in this study. Fetal fractions are reported as unvalidated. The weights used are in `public_test/seqff_weights/` (`seqFF.tsv`, `seqFF_weights.npz`), passed as `--seqff_weights`.

## Cohort70 study: observed results and limits (recorded 2026-12-22)

Full report: `docs/cohort70/REPORT.md`. The pilot sections above are unchanged.

- Karyotypes of all 70 samples (SRP009039, 50 controls and 20 tests, 5 flowcells) are unknown. A flagged test sample is an unconfirmed outlier, never a detection. A flagged held-out control is a false positive only if the control is euploid, which is an assumption. No sensitivity or specificity can be computed, and none is reported.
- Main run (19 tests, reference of 44 controls): WisecondorX flagged a median of 3 autosomes per test (maximum 13) and NIPTeR a median of 0 (maximum 2). The arms gave the same flagged set on 5 of 19 tests. Agreement says nothing about correctness.
- Reference-size experiment (12 draws, held-out clean controls assumed euploid): WisecondorX flagged on average 15.32, 6.60, 4.83 and 2.62 autosomes at reference sizes 10, 20, 30 and 40. At size 10, all 102 evaluations had at least 5 flagged autosomes, which reproduces the pilot pattern. NIPTeR flagged 0.04 to 0.09 on average at every size. On the 19 tests at size 44, WisecondorX flagged 3.53 autosomes on average and NIPTeR 0.21. The results are not shown to be correct or incorrect.
- Flowcell effect (descriptive): flowcell eta-squared on autosome read fractions averaged 0.547 (about 0.093 expected with no effect). On held-out WisecondorX Z it averaged 0.36 to 0.46 at sizes 10 to 30, against about 0.10 to 0.14 expected. NIPTeR was near the expected value. PC1 of the clean-44 fractions explained 94.9% of variance. This does not show that the WisecondorX excess flags are batch artefacts.
- A flowcell-matched versus mismatched reference comparison needs new draws and was not run.
- Size 40 has only 2 of 3 planned draws (the NIPTeR control-group build for s40_r3 hung twice, cause unconfirmed) and 8 held-out evaluations, so it is weak. Size 44 has no held-out controls and one draw.
- The largest reference is 44, not 50: 5 controls were removed by the outlier screen (plain read fractions, no GC adjustment) and SRR358373 failed NIPTeR with "non-conformable arrays".
- 19 of 20 tests have results. SRR358266 is a no-call at the fetal-fraction gate (SeqFF 0.0364, below 0.04). The SeqFF weights are unvalidated.
- Per-call intervals and per-sample rates from repeated draws are optimistic. No multiple-testing correction was applied. Reads are 35 bp single-end at about 2M per sample. The biomarker file is synthetic, so high-risk calls read "Biomarkers Unavailable".
