import numpy as np
import pandas as pd

# Define paths
npz_file = "/home/pratikbif/DISS/results/Summary_Reports/4_Binning/FT100106654_L01_101.npz"
output_csv = "/home/pratikbif/DISS/results/Summary_Reports/chr1_raw_reads.csv"

try:
    # Load the compressed dictionary
    data = np.load(npz_file, encoding="latin1", allow_pickle=True)
    
    # Deep-Unwrap the 0-D scalar artifact introduced by NumPy 2.x
    if "sample" in data:
        sample_dict = data["sample"].item() if data["sample"].ndim == 0 else data["sample"]
    else:
        sample_dict = data["arr_0"].item() if data["arr_0"].ndim == 0 else data["arr_0"]
        
    # Extract Chromosome 1 array
    chr1_raw = sample_dict["1"]
    
    # Calculate Megabase position based on the 50kb (50,000) bin size
    df = pd.DataFrame({
        "Genomic_Position_MB": (np.arange(len(chr1_raw)) * 50000) / 1000000, 
        "Raw_Read_Count": chr1_raw
    })
    
    df.to_csv(output_csv, index=False)
    print(f"Successfully extracted Raw Reads to: {output_csv}")

except Exception as e:
    print(f"Extraction failed: {e}")
