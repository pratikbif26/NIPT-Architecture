#!/usr/bin/env bash
# Run prep.nf over cohort70 in 7 batches of 10 (study code, not pipeline code).
# usage: ./run_batches.sh [N]   N = max number of batches to run this call (default: all)
# Batches are interleaved: every batch holds 2 runs from each of the 5 flowcells,
# with the test runs spread across batches (order built from controls.tsv / tests.tsv).
set -euo pipefail
cd "$(dirname "$0")"

MAXB=${1:-999}
OUT=results_cohort70
FQDIR=$PWD/public_test/cohort70/fastq
MIN_FREE_GB=15
VHDX=/mnt/d/WSL_Ubuntu/ext4.vhdx
mkdir -p batches

# real free GB = (vhdx size - used on /) + free on /mnt/d  (df on / shows a fake 1 TB)
real_free_gb() {
  local size used dfree
  size=$(stat -c %s "$VHDX"); used=$(df -B1 --output=used / | tail -1)
  dfree=$(df -B1 --output=avail /mnt/d | tail -1)
  echo $(( (size - used + dfree) / 1024 / 1024 / 1024 ))
}

# build interleaved order once, check it is the same set as cohort70_runs.txt, then split
if [ ! -s batches/order.txt ]; then
  python3 -I - <<'EOF'
import csv, collections
fc = collections.defaultdict(lambda: {"c": [], "t": []})
for kind, f in (("c", "controls.tsv"), ("t", "tests.tsv")):
    for r in csv.DictReader(open(f), delimiter="\t"):
        fc[r["flowcell"]][kind].append(r["run"])
# per flowcell: 10 controls + 4 tests, tests at positions 1,4,8,11 -> pairs go to batches 0..6
seqs = []
for name in sorted(fc):
    c, t = list(fc[name]["c"]), list(fc[name]["t"])
    assert len(c) == 10 and len(t) == 4, name
    seq = []
    for i in range(14):
        seq.append(t.pop(0) if i in (1, 4, 8, 11) else c.pop(0))
    seqs.append(seq)
out = [seqs[f][i] for b in range(7) for f in range(5) for i in (2 * b, 2 * b + 1)]
assert len(out) == len(set(out)) == 70
open("batches/order.txt", "w").write("\n".join(out) + "\n")
EOF
  diff <(sort batches/order.txt) <(sort cohort70_runs.txt) >/dev/null \
    || { echo "ERROR: batches/order.txt differs from cohort70_runs.txt"; rm -f batches/order.txt; exit 1; }
  split -l 10 -d batches/order.txt batches/list_
fi

ran=0
for list in batches/list_??; do
  b=$(basename "$list")
  [ -f "batches/$b.done" ] && continue
  [ "$ran" -ge "$MAXB" ] && break

  free=$(real_free_gb)
  if [ "$free" -lt "$MIN_FREE_GB" ]; then
    echo "STOP: real free space ${free} GB < ${MIN_FREE_GB} GB before $b"; exit 1
  fi

  ids=$(paste -sd, "$list")
  for id in $(cat "$list"); do [ -s "$FQDIR/$id.fq.gz" ] || { echo "ERROR: missing FASTQ $id"; exit 1; }; done
  echo "$(date -Is) start $b (free ${free} GB): $ids" | tee -a "batches/$b.log"

  # -resume reuses the kept work dir of a failed earlier attempt
  if ! nextflow run prep.nf -profile docker -resume -work-dir "work_$b" \
        --outdir "$OUT" --genome_fasta "$PWD/data/reference/GRCh37.fa" \
        --input_fastq "$FQDIR/{$ids}.fq.gz" >> "batches/$b.log" 2>&1; then
    echo "FAILED $b: work_$b kept, see batches/$b.log"; exit 1
  fi

  # check outputs of every run in the batch
  aln=$OUT/Summary_Reports/2_Alignment; qc=$OUT/Summary_Reports/1_QC
  for id in $(cat "$list"); do
    for f in "$aln/${id}_final.bam" "$aln/${id}_final.bam.bai" "$aln/${id}_alignment_metrics.json" \
             "$aln/${id}_gate_log.txt" "$qc/$id.json"; do
      [ -s "$f" ] || { echo "FAILED $b: missing/empty $f (work_$b kept)"; exit 1; }
    done
    grep -q "Final Decision: PASS" "$aln/${id}_gate_log.txt" \
      || echo "WARN $b: $id did not PASS the read gate" | tee -a "batches/$b.log"
  done

  # delete republished FASTQ copies in 1_QC (never the source FASTQs), log what went
  for id in $(cat "$list"); do
    f="$qc/$id.fq.gz"
    if [ -f "$f" ] && [ ! -L "$f" ]; then
      echo "deleted $f ($(stat -c %s "$f") bytes)" | tee -a "batches/$b.log"; rm -f "$f"
    fi
  done

  rm -rf "work_$b"
  date -Is > "batches/$b.done"
  echo "$(date -Is) done $b (free $(real_free_gb) GB)" | tee -a "batches/$b.log"
  ran=$((ran + 1))
done
echo "finished: $ran batch(es) run this call"
