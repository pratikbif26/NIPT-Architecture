#!/usr/bin/env python3
"""FF gate. Fails loudly (exit 1) if the SeqFF file cannot be parsed; never defaults the value."""
import argparse
import json
import sys

MIN_FF = 0.04  # project threshold; override only via --min-ff on the command line


def read_seqff(path):
    try:
        with open(path) as f:
            lines = [ln.rstrip("\n") for ln in f if ln.strip()]
        header, row = lines[0].split("\t"), lines[1].split("\t")
        return float(row[header.index("seqff_fraction")])
    except (OSError, IndexError, ValueError) as e:
        sys.exit(f"ERROR: cannot parse seqff_fraction from {path}: {e!r}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample-id", required=True)
    ap.add_argument("--seqff", required=True)
    ap.add_argument("--report", required=True)
    ap.add_argument("--summary", required=True)
    ap.add_argument("--gate-tsv", required=True)
    ap.add_argument("--min-ff", type=float, default=MIN_FF)
    a = ap.parse_args()

    ff = read_seqff(a.seqff)
    status = "PASS" if ff >= a.min_ff else "FAIL"

    with open(a.summary, "w") as f:
        json.dump({"sample_id": a.sample_id, "fetal_fraction": ff, "gate_status": status,
                   "method": "SeqFF"}, f, indent=4)
    with open(a.report, "w") as f:
        f.write(f"FF Decision Report: {a.sample_id}\nEstimated Fetal Fraction: {ff}\n"
                f"Threshold: {a.min_ff}\nStatus: {status}\n")
    with open(a.gate_tsv, "w") as f:
        f.write(f"{a.sample_id}\tfetal_fraction\t{ff}\t{a.min_ff}\t{status}\n")


if __name__ == "__main__":
    main()
