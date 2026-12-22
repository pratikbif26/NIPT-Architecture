#!/usr/bin/env bash
# Run every reference-size draw in order, one at a time. Stops at the first failure. Resumable.
cd "$(dirname "$0")/../.."
for sr in "10 1" "10 2" "10 3" "20 1" "20 2" "20 3" "30 1" "30 2" "30 3" "40 1" "40 2" "40 3" "44 1"; do
  set -- $sr
  [ -f results_cohort70_analysis/size_exp/s$1_r$2/done ] && continue
  echo "$(date -Is) start s$1_r$2"
  scripts/cohort70/run_size_draw.sh "$1" "$2" 1 || { echo "$(date -Is) FAILED s$1_r$2"; exit 1; }
  echo "$(date -Is) done s$1_r$2 (real free $(( ($(stat -c %s /mnt/d/WSL_Ubuntu/ext4.vhdx) - $(df -B1 --output=used / | tail -1) + $(df -B1 --output=avail /mnt/d | tail -1)) / 1073741824 )) GB)"
done
echo "$(date -Is) ALL DONE"
