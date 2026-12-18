#!/usr/bin/env python3
"""SeqFF fetal fraction (Kim et al. 2015, Prenat Diagn 35:810) for single-end reads, hg19/GRCh37, 50 kb bins.
Port of the published algorithm: bin counts -> additive LOESS GC correction -> elastic-net and WRSC predictors.
FF = mean(enet, wrsc). Needs --weights-dir with seqFF.tsv (bin table) and seqFF_weights.npz
(made by convert_seqff_rdata.py). Exits 1 on any missing input."""
import argparse
import os
import sys

import numpy as np
import pandas as pd

BIN = 50000
CHROMS = {f"chr{c}" for c in list(range(1, 23)) + ["X", "Y"]}
EXCLUDE_FLAGS = 0x4 | 0x100 | 0x800  # unmapped, secondary, supplementary (samtools -F 2308)


def load_weights(weights_dir):
    tsv, npz = os.path.join(weights_dir, "seqFF.tsv"), os.path.join(weights_dir, "seqFF_weights.npz")
    for p in (tsv, npz):
        if not os.path.isfile(p):
            sys.exit(f"ERROR: SeqFF weights file missing: {p}")
    w = np.load(npz)
    return pd.read_csv(tsv, sep="\t"), {k: w[k] for k in w.files}


def count_bins(bam_path, bininfo):
    import pysam
    idx = {name: i for i, name in enumerate(bininfo["binName"])}
    counts = np.zeros(len(bininfo))
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for r in bam.fetch(until_eof=True):
            if r.flag & EXCLUDE_FLAGS or r.reference_name is None:
                continue
            chrom = r.reference_name if r.reference_name.startswith("chr") else "chr" + r.reference_name
            if chrom not in CHROMS:
                continue
            i = idx.get(f"{chrom}_{r.reference_start // BIN}")
            if i is not None:
                counts[i] += 1
    return counts


def predict(bininfo, counts, w):
    from skmisc.loess import loess

    use = (bininfo["BinFilterFlag"] == 1).to_numpy()
    auto = use & ~bininfo["CHR"].isin(["chrX", "chrY"]).to_numpy()
    if counts[auto].sum() == 0:
        sys.exit("ERROR: no reads fall in usable autosomal bins")
    auto_scaled = counts[auto] / counts[auto].sum()
    all_scaled = counts[use] / counts[use].sum()
    gc = bininfo["GC"].to_numpy()
    med = pd.Series(auto_scaled).groupby(gc[auto]).median().sort_index()  # median scaled count per GC value
    fit = loess(med.index.to_numpy(float), med.to_numpy(float), span=0.75, degree=2, family="gaussian")
    fit.fit()
    fitted = fit.predict(gc[use]).values
    if np.isnan(fitted).any():
        sys.exit("ERROR: LOESS GC fit returned NaN (GC values outside fitted range)")
    norm = all_scaled + (np.median(auto_scaled) - fitted)
    bincounts = np.zeros(len(bininfo))
    bincounts[use] = norm / norm.sum() * len(norm)

    enet = float(bincounts @ w["elnetbeta"].ravel() + w["elnetintercept"].ravel()[0])

    is_auto_chr = bininfo["CHR"].isin([f"chr{c}" for c in range(1, 23)]).to_numpy()
    bc = bincounts[is_auto_chr]
    yhat = np.concatenate([[1.0], bc - w["mu"].ravel()]) @ w["B"]
    wrsc = float((yhat.sum() / bc.sum() + w["parameter_1"].ravel()[0]) * w["parameter_2"].ravel()[0])
    return enet, wrsc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--weights-dir", required=True)
    ap.add_argument("--sample-id")
    a = ap.parse_args()
    bininfo, w = load_weights(a.weights_dir)
    counts = count_bins(a.bam, bininfo)
    enet, wrsc = predict(bininfo, counts, w)
    ff = (enet + wrsc) / 2
    if not np.isfinite(ff):
        sys.exit(f"ERROR: non-finite SeqFF estimate (enet={enet}, wrsc={wrsc})")
    sid = a.sample_id or os.path.basename(a.bam).split(".")[0]
    with open(a.out, "w") as f:
        f.write("sample_id\tseqff_fraction\tenet\twrsc\n")
        f.write(f"{sid}\t{ff}\t{enet}\t{wrsc}\n")


if __name__ == "__main__":
    main()
