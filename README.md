<p align="center"><img src="docs/img/banner.png" alt="trisomy-scout" width="100%"></p>

<h1 align="center">🧬 Trisomy Scout</h1>
<p align="center"><b>Clinical NIPT bioinformatics pipeline: two independent aneuploidy callers plus placental biomarkers, in Nextflow DSL2.</b></p>

<p align="center">
  <img src="https://img.shields.io/badge/Nextflow-DSL2-23aa62?logo=nextflow&logoColor=white" alt="Nextflow DSL2">
  <img src="https://img.shields.io/badge/Docker-container-2496ED?logo=docker&logoColor=white" alt="Docker">
  <img src="https://img.shields.io/badge/WisecondorX-arm%201-ff69b4" alt="WisecondorX">
  <img src="https://img.shields.io/badge/NIPTeR-arm%202-9b59b6" alt="NIPTeR">
  <img src="https://img.shields.io/badge/genome-GRCh37-blue" alt="GRCh37">
  <img src="https://img.shields.io/badge/status-research%20software-orange" alt="Research software">
</p>

> **Not a validated clinical device.** Research software built for an M.Sc. dissertation. Flagged samples are unconfirmed outliers, never detections.

---

Nextflow (DSL2) pipeline for non-invasive prenatal testing (NIPT) from single-end shallow whole-genome sequencing (GRCh37). Two independent algorithms call chromosomal aneuploidy per sample, and a consensus step combines them with placental biomarkers to flag possible confined placental mosaicism (CPM). Built for an M.Sc. dissertation; it is research software, not a validated clinical device.

## 🔀 Pipeline

```mermaid
flowchart LR
    A[FASTQ] --> B[prep.nf<br/>FastQC, fastp, BWA-MEM, filters]
    B --> C[BAM]
    C --> D{Gates<br/>reads and SeqFF}
    D -- fail --> N[no_call_report.tsv]
    D -- pass --> F[SeqFF fetal fraction]
    D -- pass --> W[Arm 1: WisecondorX]
    D -- pass --> P[Arm 2: NIPTeR]
    W --> R[Consensus + biomarkers<br/>PAPP-A, PlGF]
    P --> R
    F --> R
    R --> O[Report]
```

- `prep.nf` (FASTQ to BAM): FastQC, fastp trimming, BWA-MEM alignment, filtering (MAPQ >= 30, no unmapped/secondary/supplementary reads, duplicates removed), read-count gate.
- `analyze.nf` (BAM to report):
  1. **Gates.** A sample with fewer than `min_reads` (1,000,000) reads, or a SeqFF fetal fraction below 0.04, is dropped and listed in `no_call_report.tsv` (sample, gate, value, threshold). Dropped samples never reach the arms or the reference.
  2. **Fetal fraction.** SeqFF (Kim et al. 2015), Python port in `bin/seqff_predict.py`: 50 kb bins, LOESS GC correction, mean of the elastic-net and WRSC estimates. It needs the SeqFF weights (`--seqff_weights`, see below).
  3. **Arm 1, WisecondorX.** `WisecondorX convert` (50 kb bins), `newref --nipt`, `predict` (seed 42). Z-scores and ratios come from WisecondorX `_statistics.txt`; the parser fails loudly if a column or chromosome is missing. Sub-chromosomal segments with |Z| > 3 in `_aberrations.bed` (for example 1p36) are reported.
  4. **Arm 2, NIPTeR.** Bins the BAMs, GC-corrects (LOESS, hg37), and reports the standard Z-score and the regression-based Z-score for chromosomes 1-22 against the control group. `regression_z` is the median of NIPTeR's four regression models (each model is kept in `reg_z_m1..reg_z_m4`); the consensus uses it.
  5. **Consensus** (`bin/generate_consensus_report.py`): |Z| > 3 is high risk and |Z| > 2.5 moderate. A high-risk call with normal PAPP-A and PlGF (0.5-2.0 MoM) is "High Confidence RCA"; with abnormal biomarkers it is "Suspected CPM"; with missing or unparsable biomarkers it is "Biomarkers Unavailable". One arm high and the other not is reported as an algorithm disagreement.

The earlier "viNIPT" arm was plain WisecondorX and has been renamed `ARM1_WISECONDORX`. VINIPT is not used.

`main.nf`, `bin/main.nf`, the root `generate_consensus_report.py` and `bin/generate_chromosome_ideograms.py` are legacy copies and are not run.

## ⚠️ Rerun note

Any Arm 1 (WisecondorX) result produced before the parser fix must be rerun. The old parser read the `ratio.mean` column as the Z-score, so those Z-scores were ratios, not Z-scores, and the reports from before the fix are not valid.

## 🧪 Reference and controls

The WisecondorX reference and the NIPTeR control group are built only from known-euploid samples listed in `--control_samples` (one sample ID per line). Control samples are not called. `--test_samples` is optional; by default every other sample is tested, and an overlap with the control list stops the run. At least `--min_controls` (default 20) controls must pass the gates. WisecondorX recommends about 50 for `--nipt`, so 20 is a documented limitation. A prebuilt reference is reused only if its `.controls.txt` provenance file sits next to it.

## ⚖️ SeqFF weights

Download `seqFF.tsv` and `seqFF.RData` (Kim et al. 2015 weights, for example from github.com/yaotianran/seqFF), then run `python bin/convert_seqff_rdata.py seqFF.RData seqFF_weights.npz` (needs `pyreadr`) and put both files in one directory. Pass it as `--seqff_weights <dir>`. Check the weights against the original paper supplement before citing results.

## ⚙️ Parameters

`--input_fastq`, `--genome_fasta`, `--biomarkers` (columns `Sample_ID, PAPPA_MoM, PlGF_MoM`), `--control_samples`, `--test_samples`, `--min_controls` (20), `--min_reads` (1000000), `--seqff_weights`, `--build_reference`, `--outdir`. The analysis uses bin size 50000 and seed 42.

## ✅ Testing

```
python -m venv .venv && .venv/bin/pip install pytest pandas numpy scipy scikit-misc pysam openpyxl
.venv/bin/python bin/make_synthetic_test_data.py
.venv/bin/python -m pytest -q tests
nextflow run analyze.nf -stub-run -profile test --outdir /tmp/nipt_stub
```

Everything in `test_data/` is synthetic and exists only to test the code. It is not a result and is never evidence of detection performance. `test_data/` holds the small fixtures that pytest reads. `test_data/stub/` holds the empty placeholders and fake outputs that the `analyze.nf` stub run copies. Real-data results are described in `docs/limitations.md`.

NIPTeR is checked by hand on synthetic BAMs (about 9 minutes for 20 controls):

```
.venv/bin/python bin/make_synthetic_bams.py --out /tmp/nipter_test
docker run --rm --entrypoint "" -v /tmp/nipter_test:/w -v $PWD/bin:/b:ro -w /w pratik/nipt-framework:latest \
  Rscript /b/build_nipter_control_group.R ctrl.rds /w/C01_final.bam ... /w/C20_final.bam
docker run --rm --entrypoint "" -v /tmp/nipter_test:/w -v $PWD/bin:/b:ro -w /w pratik/nipt-framework:latest \
  Rscript /b/run_nipter_regression.R --sample-id T02 --bam /w/T02_final.bam --control-group /w/ctrl.rds --out /w/T02_niptR_stats.txt
```

T02 has extra chr21 reads and should give a large chr21 Z-score.

## 🐳 Container

Python 3.12, scipy >= 1.17 (WisecondorX needs a recent scipy; the old Python 3.10 baseline images could not provide it), WisecondorX, pysam, scikit-misc, R with NIPTeR pinned to commit `2e866d5`. The build prints and asserts the Python and scipy versions. Check a built image with:

```
docker run --rm pratik/nipt-framework:latest python -c "import sys, scipy; print(sys.version, scipy.__version__)"
```

## 🛠 Tech stack
Nextflow (DSL2), Docker, Python (pandas, pysam, scikit-misc), R (NIPTeR), WisecondorX, samtools, BWA, fastp.

## 📊 Results (cohort70 study)

The public data has no karyotypes, so these results show plausibility and method agreement, not accuracy. A flagged sample is an unconfirmed outlier, never a detection, and no sensitivity or specificity is reported. Full report: [docs/cohort70/REPORT.md](docs/cohort70/REPORT.md).

- Data: 70 public NIFTY samples (SRP009039; 50 controls, 20 tests; 5 flowcells; 35 bp single-end, about 2M reads each). The largest reference is 44 controls, not 50: 5 were removed by an outlier screen and 1 failed NIPTeR.
- Main run (19 tests, 44-control reference): WisecondorX flagged a median of 3 autosomes per test and NIPTeR a median of 0. They agreed on 5 of 19.
- Reference size, held-out controls (assumed euploid): WisecondorX flagged 15.32, 6.60, 4.83 and 2.62 autosomes on average at sizes 10, 20, 30 and 40. NIPTeR flagged 0.04 to 0.09 at every size.
- Flowcell effect: flowcell eta-squared on read fractions averaged 0.547 (about 0.093 expected with no effect). It is also visible in WisecondorX Z (0.36 to 0.46 at sizes 10 to 30) and not clearly in NIPTeR's. This does not show which method is correct.
- Limits: size 40 has 2 of 3 draws and 8 held-out evaluations. 19 of 20 tests were analysed (SRR358266 failed the fetal-fraction gate). SeqFF weights are unvalidated. A flowcell-matched reference comparison was not run.

<p align="center"><img src="docs/cohort70/controls_pca_by_flowcell.png" alt="Controls PCA by flowcell" width="70%"><br><sub>Control samples, PCA by flowcell.</sub></p>
