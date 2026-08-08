#!/usr/bin/env python3
import argparse
from PIL import Image, ImageDraw

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample-id")
    parser.add_argument("--bed")
    parser.add_argument("--stats")
    parser.add_argument("--output-dir")
    parser.add_argument("--cytoband", default="")
    args, unknown = parser.parse_known_args()

    # Generate ideogram images for all chromosomes 1-22
    for chrom_num in range(1, 23):
        chrom = f"chr{chrom_num}"
        # Create a more realistic ideogram visualization
        img = Image.new('RGB', (600, 100), color=(240, 240, 240))
        d = ImageDraw.Draw(img)
        
        # Header with sample and chromosome info
        d.text((10, 10), f"{args.sample_id} - {chrom}", fill=(0, 0, 0))
        
        # Simulate chromosome band pattern
        band_colors = [(100, 100, 200), (150, 150, 150), (100, 100, 200), (150, 150, 150)]
        band_width = 100
        for i, color in enumerate(band_colors):
            d.rectangle([50 + i*band_width, 40, 50 + (i+1)*band_width, 80], fill=color, outline=(0,0,0))
        
        # Add Z-score if available from stats file
        if args.stats:
            try:
                with open(args.stats, 'r') as f:
                    for line in f:
                        if chrom in line:
                            parts = line.strip().split('\t')
                            if len(parts) >= 2:
                                z_score = float(parts[1])
                                # Color code based on Z-score
                                risk_color = (200, 0, 0) if abs(z_score) > 3 else (0, 150, 0)
                                d.text((350, 50), f"Z={z_score:.2f}", fill=risk_color)
                            break
            except:
                pass
        
        img.save(f"{args.output_dir}/{chrom}.png")

if __name__ == "__main__":
    main()
