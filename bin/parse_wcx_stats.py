#!/usr/bin/env python3
"""Parse WisecondorX _statistics.txt (header: chr ratio.mean ratio.median zscore).
Fails loudly on a missing column, a missing chr1-22 row, or a non-numeric value."""
import argparse
import sys

REQUIRED = ("chr", "ratio.mean", "zscore")


def parse(path):
    with open(path) as f:
        lines = [ln.rstrip("\n") for ln in f if ln.strip()]
    if not lines:
        sys.exit(f"ERROR: {path} is empty")
    header = lines[0].split("\t")
    missing = [c for c in REQUIRED if c not in header]
    if missing:
        sys.exit(f"ERROR: {path} lacks column(s) {missing}; header was {header}")
    idx = {c: header.index(c) for c in REQUIRED}
    out = {}
    for ln in lines[1:]:
        p = ln.split("\t")
        chrom = p[idx["chr"]].replace("chr", "")
        if chrom not in {str(i) for i in range(1, 23)}:
            continue
        try:
            z = float(p[idx["zscore"]])
            log2r = float(p[idx["ratio.mean"]])
        except (ValueError, IndexError):
            sys.exit(f"ERROR: {path} non-numeric zscore/ratio.mean for chr{chrom}: {ln!r}")
        # ratio.mean is log2 (confirmed on a real file: chr1 = 6.9e-5), so 2**x is the linear ratio
        out[chrom] = (z, 2 ** log2r)
    absent = [str(i) for i in range(1, 23) if str(i) not in out]
    if absent:
        sys.exit(f"ERROR: {path} missing chromosomes {absent}")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stats", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    res = parse(a.stats)
    with open(a.out, "w") as f:
        f.write("Chromosome\tZ-score\tRatio\n")
        for i in range(1, 23):
            z, r = res[str(i)]
            f.write(f"chr{i}\t{round(z, 3)}\t{round(r, 4)}\n")


if __name__ == "__main__":
    main()
