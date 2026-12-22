# Samples that did not complete or were excluded (recorded 2026-12-21 15:30 IST)

The study design had 20 test samples and 50 controls. Failures are listed here and are not dropped silently.

| Sample | Group | Flowcell | Stage | Reason | Value | Evidence |
|---|---|---|---|---|---|---|
| SRR358266 | test | FC6135VAAXX | Fetal-fraction gate (analyze.nf, SeqFF) | No-call: fetal fraction below the 0.04 gate | 0.0364 | `results_cohort70_analysis/no_call_report.tsv`; `Summary_Reports/3_FetalFraction/SRR358266_FF_Report.txt` |
| SRR358373 | control | FC6135BAAXX | NIPTeR control group (`bin_bam_sample`) | Failed with "non-conformable arrays" (documented NIPTeR limitation). Dropped from the reference for both arms by author decision 2026-12-21 10:38. | n/a | `docs/cohort70/PROGRESS.md` (10:28 entry), `analysis_rules.md` amendment |
| SRR358410, SRR358029, SRR358337, SRR357943, SRR358508 | control | various | Control outlier screen | Flagged by the plain Z rule (chr21, chr21, chr18, chr18, chr13). Excluded from the reference by author decision. Unconfirmed outliers, not diagnoses. | see `z_plain.tsv` | `screen_rules.md` |

Consequences: 19 of 20 tests have WisecondorX and NIPTeR results. The reference used 44 clean controls (50 minus 5 screened out minus SRR358373). The FF no-call is a gate result, not a WisecondorX or NIPTeR failure. SeqFF is unvalidated, so the 0.04 gate itself rests on an unvalidated estimate.
The read gate passed for all 70 samples (batch-level check, `Final Decision: PASS`). No sample failed the read gate.

## Reference-size draws (added 2026-12-22 15:10 IST)
| Draw | Step | What happened |
|---|---|---|
| s40_r3 | NIPTeR control-group build | No progress after "Binning done" in two attempts (2 h 12 min, then over 1 h; normal is 15 to 21 min). Stopped by me. No results for this draw. Size 40 therefore has 2 of 3 planned draws. Both attempts overlapped with another Docker job on the same machine (load average 14 to 21); cause not confirmed. |
| s40_r1 (first attempt) | NIPTeR control-group build | Ran 10 h 20 min with no progress; stopped. The same-settings retry finished in 21 min and is the draw used. |

Author decision 2026-12-22 15:40 IST: s40_r3 is not retried. Size 40 has 2 of 3 planned draws and only 8 held-out evaluations, so size-40 held-out results are weak and must be read with their wide intervals. size_summary.tsv and size_draws_long.tsv contain only the 12 completed draws.
