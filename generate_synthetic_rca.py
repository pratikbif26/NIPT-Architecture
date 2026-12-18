import argparse

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--out", required=True)
args = ap.parse_args()

# Set random seed for reproducibility
np.random.seed(42)

# Chromosome 1 size is approx 249 Mb. We will create 1Mb bins.
num_bins = 249
bin_size = 1000000

starts = np.arange(0, num_bins * bin_size, bin_size)
ends = starts + bin_size - 1
chrom = ["chr1"] * num_bins

# 1. Generate normal baseline Z-scores (Euploid background)
# Mean = 0, Standard Deviation = 0.7
z_scores = np.random.normal(loc=0.0, scale=0.7, size=num_bins)

# 2. Inject the synthetic 1p36 Microdeletion
# The 1p36 locus is roughly the first 28Mb (Bins 0 to 27)
# We drop the Z-score well below the -2.58 threshold
z_scores[0:28] = np.random.normal(loc=-3.8, scale=0.4, size=28)

# Add a few random biological outliers that don't cross the threshold
z_scores[150] = 2.1
z_scores[210] = -2.2

# 3. Create DataFrame
df = pd.DataFrame({
    "chr": chrom,
    "start": starts,
    "end": ends,
    "zscore": z_scores
})

# 4. Save to the required location
output_path = args.out
df.to_csv(output_path, index=False)
print(f"Synthetic 'in-silico' microdeletion sample successfully generated: {output_path}")
