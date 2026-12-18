#!/usr/bin/env python3
"""One-off: convert SeqFF's seqFF.RData (Kim et al. 2015 weights) to seqFF_weights.npz for seqff_predict.py.
Needs pyreadr (not in the pipeline image). Usage: convert_seqff_rdata.py seqFF.RData seqFF_weights.npz"""
import sys

import numpy as np
import pyreadr

NAMES = {"mu": "mu", "B": "B", "parameter.1": "parameter_1", "parameter.2": "parameter_2",
         "elnetbeta": "elnetbeta", "elnetintercept": "elnetintercept"}

src, dst = sys.argv[1], sys.argv[2]
obj = pyreadr.read_r(src)
missing = [k for k in NAMES if k not in obj]
if missing:
    sys.exit(f"ERROR: {src} lacks objects {missing}")
np.savez_compressed(dst, **{v: obj[k].to_numpy(dtype=float) for k, v in NAMES.items()})
print("wrote", dst)
