import subprocess
import sys

import numpy as np
import pandas as pd
import pysam
import pytest

from seqff_predict import BIN, predict


def toy(tmp):
    """Toy bin table (chr1 400 bins, chrX 40 bins) + random but seeded weights. Tests the math path only."""
    rng = np.random.default_rng(42)
    rows = [(f"chr1_{i}", "chr1", 1 + i * BIN, (i + 1) * BIN, 1, round(0.35 + 0.002 * (i % 100), 3)) for i in range(400)]
    rows += [(f"chrX_{i}", "chrX", 1 + i * BIN, (i + 1) * BIN, 1, round(0.35 + 0.002 * (i % 100), 3)) for i in range(40)]
    df = pd.DataFrame(rows, columns=["binName", "CHR", "start", "end", "BinFilterFlag", "GC"])
    n_auto = 400
    w = {"elnetbeta": rng.normal(0, 0.001, len(df)), "elnetintercept": np.array([0.05]),
         "mu": np.ones(n_auto), "B": rng.normal(0, 0.01, (n_auto + 1, 5)),
         "parameter_1": np.array([0.01]), "parameter_2": np.array([0.5])}
    d = tmp / "w"
    d.mkdir()
    df.to_csv(d / "seqFF.tsv", sep="\t", index=False)
    np.savez(d / "seqFF_weights.npz", **w)
    return df, w, d


def make_bam(path):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "1", "LN": 400 * BIN}, {"SN": "X", "LN": 40 * BIN}]}
    rng = np.random.default_rng(1)
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for k in range(4000):
            a = pysam.AlignedSegment()
            a.query_name, a.query_sequence, a.flag = f"r{k}", "A" * 20, 0
            a.reference_id, a.reference_start, a.mapping_quality = 0, int(rng.integers(0, 400 * BIN - 30)), 60
            a.cigar, a.query_qualities = [(0, 20)], pysam.qualitystring_to_array("I" * 20)
            out.write(a)
    pysam.sort("-o", str(path), str(path))


def test_predict_deterministic_and_finite(tmp):
    df, w, _ = toy(tmp)
    counts = np.random.default_rng(7).poisson(50, len(df)).astype(float)
    a, b = predict(df, counts, w), predict(df, counts, w)
    assert a == b and np.isfinite(a).all()


def test_cli_end_to_end(tmp):
    _, _, wd = toy(tmp)
    bam = tmp / "S1.bam"
    make_bam(bam)
    out = tmp / "o.txt"
    r = subprocess.run([sys.executable, "bin/seqff_predict.py", "--bam", str(bam), "--out", str(out),
                        "--weights-dir", str(wd)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    lines = out.read_text().splitlines()
    assert lines[0] == "sample_id\tseqff_fraction\tenet\twrsc" and lines[1].startswith("S1\t")


def test_missing_weights_fails_loudly(tmp):
    r = subprocess.run([sys.executable, "bin/seqff_predict.py", "--bam", "x.bam", "--out", str(tmp / "o"),
                        "--weights-dir", str(tmp / "nope")], capture_output=True, text=True)
    assert r.returncode != 0 and "weights file missing" in r.stderr
