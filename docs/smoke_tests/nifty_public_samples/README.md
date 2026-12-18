# NIFTY public-sample smoke test (prep.nf)

Tooling check of `prep.nf` on 14 public single-end runs from ENA study SRP009039 (NIFTY, Jiang et al. 2012; 35 bp reads, Illumina Genome Analyzer II). Runs were chosen only by size (2.8-3.6M reads, smallest FASTQ files); their karyotypes are not known, so this says nothing about accuracy.

- Pipeline: FastQC, fastp, BWA-MEM (GRCh37), MAPQ >= 30 and duplicate removal, read gate (>= 1,000,000 reads). Run with `-profile docker`.
- Result: all 14 samples passed the read gate (see `summary.tsv`).
- Files: `summary.tsv` (one row per run), `gate_logs/`, `alignment_metrics/`, `trace.txt` (Nextflow task trace), `flowchart.dot` (DAG).
- Not committed: the FASTQ and BAM files (kept locally in `public_test/`, git-ignored).
- One alignment was OOM-killed at the old 6 GB limit and succeeded after raising it to 7 GB (commit c265abc); the trace shows the resumed run.
