#!/usr/bin/env python3
# LEGACY - not executed; superseded (see docs/plans/nipt-make-real.md, R2).
import argparse
from PIL import Image, ImageDraw

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(--sample-id)
    parser.add_argument(--output-dir)
    args, unknown = parser.parse_known_args()

    # Generate mock ideogram images for the report for all chromosomes 1-22
    for chrom_num in range(1, 23):
        chrom = fchr{chrom_num}
        img = Image.new(
