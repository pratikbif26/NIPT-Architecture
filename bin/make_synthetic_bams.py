#!/usr/bin/env python3
"""Write synthetic single-end BAMs for manually checking the NIPTeR arm (no real data).
Writes C01..Cnn control BAMs, T01 (euploid) and T02 (chr21 gain) with GRCh37 contig lengths.
Reads are placed so NIPTeR's bin tables fit: both strands, chr1 reads kept below the 10 kb N-gap."""
import argparse
import os

import numpy as np
import pysam

L = [249250621, 243199373, 198022430, 191154276, 180915260, 171115067, 159138663, 146364022, 141213431,
     135534747, 135006516, 133851895, 115169878, 107349540, 102531392, 90354753, 81195210, 78077248,
     59128983, 63025520, 48129895, 51304566, 155270560, 59373566]  # chr1-22, X, Y
CAP = list(L)
CAP[0] = 249240000  # chr1 ends in a 10 kb N-gap in GRCh37
NAMES = [str(i) for i in range(1, 23)] + ["X", "Y"]
HDR = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": n, "LN": l} for n, l in zip(NAMES, L)]}


def make(path, seed, n, extra21=0.0):
    rng = np.random.default_rng(seed)
    w = np.array(L, float)
    w[23] *= 0.1  # chrY depleted
    w[20] *= 1 + extra21
    w /= w.sum()
    chrs = rng.choice(24, size=n, p=w)
    recs = [(int(c), int(rng.integers(0, CAP[c] - 60)), int(rng.integers(0, 2)) * 16) for c in chrs]
    recs += [(0, 249230000, 0), (0, 249230001, 16)]  # both strands reach the last full chr1 bin
    recs.sort()
    with pysam.AlignmentFile(path, "wb", header=HDR) as o:
        for k, (c, pos, fl) in enumerate(recs):
            a = pysam.AlignedSegment()
            a.query_name, a.query_sequence, a.flag = f"r{k}", "A" * 50, fl
            a.reference_id, a.reference_start, a.mapping_quality = c, pos, 60
            a.cigar, a.query_qualities = [(0, 50)], pysam.qualitystring_to_array("I" * 50)
            o.write(a)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-controls", type=int, default=20)
    ap.add_argument("--reads", type=int, default=150000)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    for i in range(a.n_controls):
        make(f"{a.out}/C{i + 1:02d}_final.bam", 100 + i, a.reads)
    make(f"{a.out}/T01_final.bam", 500, a.reads)
    make(f"{a.out}/T02_final.bam", 501, a.reads, extra21=0.5)


if __name__ == "__main__":
    main()
