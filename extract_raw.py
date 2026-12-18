import argparse

import numpy as np
import pandas as pd

BIN_SIZE = 50000

ap = argparse.ArgumentParser(description="Dump chr1 raw bin counts from a WisecondorX npz to CSV.")
ap.add_argument("--in", dest="npz_file", required=True)
ap.add_argument("--out", dest="output_csv", required=True)
args = ap.parse_args()

data = np.load(args.npz_file, encoding="latin1", allow_pickle=True)

# Unwrap the 0-D scalar artifact introduced by NumPy 2.x
key = "sample" if "sample" in data else "arr_0"
sample_dict = data[key].item() if data[key].ndim == 0 else data[key]

chr1_raw = sample_dict["1"]
df = pd.DataFrame({
    "Genomic_Position_MB": (np.arange(len(chr1_raw)) * BIN_SIZE) / 1000000,
    "Raw_Read_Count": chr1_raw,
})
df.to_csv(args.output_csv, index=False)
print(f"Extracted raw reads to: {args.output_csv}")
