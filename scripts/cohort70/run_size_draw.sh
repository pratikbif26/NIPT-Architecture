#!/usr/bin/env bash
# One reference-size draw: build WisecondorX ref + NIPTeR group from the drawn controls, then predict held-out clean
# controls + tests with both arms. Same commands/flags as analyze.nf (study code, no pipeline change).
# usage: run_size_draw.sh <size> <rep> [jobs]   Resumable: a finished step is skipped (its output file exists).
set -euo pipefail
cd "$(dirname "$0")/../.."
S=$1; R=$2; J=${3:-3}
D=docs/cohort70/draws_v2/s${S}_r${R}.txt
OUT=$PWD/results_cohort70_analysis/size_exp/s${S}_r${R}; mkdir -p "$OUT"
NPZ=$PWD/results_cohort70_analysis/Summary_Reports/4_Binning
BAM=$PWD/results_cohort70/Summary_Reports/2_Alignment
export DK="docker run --rm -u $(id -u):$(id -g) -e HOME=/tmp -e MPLCONFIGDIR=/tmp -v $PWD:$PWD -w $OUT --entrypoint= pratik/nipt-framework:latest"
export OUT NPZ BAM PWD0=$PWD

free_gb() { echo $(( ($(stat -c %s /mnt/d/WSL_Ubuntu/ext4.vhdx) - $(df -B1 --output=used / | tail -1) + $(df -B1 --output=avail /mnt/d | tail -1)) / 1073741824 )); }
[ "$(free_gb)" -ge 12 ] || { echo "STOP: real free $(free_gb) GB < 12 GB"; exit 1; }
t() { echo -e "$S\t$R\t$1\t$(( $(date +%s) - T0 ))" >> "$OUT/timing.tsv"; }

# predict set = held-out clean controls + tests that passed the FF gate (SRR358266 is a no-call)
{ grep -vxFf "$D" cohort70_controls_clean.txt || true; } | sed 's/$/\theldout/' > "$OUT/predict.tsv"
grep -vx SRR358266 cohort70_tests.txt | sed 's/$/\ttest/' >> "$OUT/predict.tsv"
cp "$D" "$OUT/controls.txt"

if [ ! -s "$OUT/ref.ref" ]; then
  T0=$(date +%s)
  $DK bash -c "WisecondorX newref $(sed "s|.*|$NPZ/&.npz|" "$D" | tr '\n' ' ') $OUT/ref --nipt --binsize 50000 && mv $OUT/ref.npz $OUT/ref.ref" > "$OUT/newref.log" 2>&1
  t newref
fi
if [ ! -s "$OUT/group.rds" ]; then
  T0=$(date +%s)
  timeout 7200 $DK Rscript "$PWD/bin/build_nipter_control_group.R" "$OUT/group.rds" $(sed "s|.*|$BAM/&_final.bam|" "$D" | tr '\n' ' ') > "$OUT/group.log" 2>&1
  t nipter_group
fi

predict_one() {  # id
  id=$1; w=$OUT/pred/$id; mkdir -p "$w"; cd "$w"
  [ -s "$w/${id}_niptR_stats.txt" ] && [ -s "$w/${id}_full_chr_stats.txt" ] && return 0
  T0=$(date +%s)
  $DK bash -c "cd $w && WisecondorX predict $NPZ/$id.npz $OUT/ref.ref $id --bed --seed 42 && python3 $PWD0/bin/parse_wcx_stats.py --stats ${id}_statistics.txt --out ${id}_full_chr_stats.txt" > "$w/arm1.log" 2>&1
  a1=$(( $(date +%s) - T0 )); T0=$(date +%s)
  $DK Rscript "$PWD0/bin/run_nipter_regression.R" --sample-id "$id" --bam "$BAM/${id}_final.bam" --control-group "$OUT/group.rds" --out "$w/${id}_niptR_stats.txt" > "$w/arm2.log" 2>&1
  echo -e "$id\t$a1\t$(( $(date +%s) - T0 ))" >> "$OUT/predict_timing.tsv"
}
export -f predict_one
cut -f1 "$OUT/predict.tsv" | xargs -P "$J" -I{} bash -c 'predict_one {}'
# keep only the small per-sample result files
for id in $(cut -f1 "$OUT/predict.tsv"); do
  [ -s "$OUT/pred/$id/${id}_niptR_stats.txt" ] && [ -s "$OUT/pred/$id/${id}_full_chr_stats.txt" ] || { echo "FAILED: $id missing output"; exit 1; }
done
date -Is > "$OUT/done"; echo "done s${S}_r${R}"
