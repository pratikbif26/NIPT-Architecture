#!/bin/bash
# usage: count_autosomes.sh controls.tsv out.tsv ; reads per autosome via samtools idxstats (controls only)
set -euo pipefail
A=results_cohort70/Summary_Reports/2_Alignment
echo -e "run\tchrom\treads" > "$2"
tail -n +2 "$1" | cut -f1 | while read r; do
  samtools idxstats $A/${r}_final.bam | awk -v r=$r '$1 ~ /^(chr)?([1-9]|1[0-9]|2[0-2])$/ {sub(/^chr/,"",$1); print r"\t"$1"\t"$3}' >> "$2"
done
