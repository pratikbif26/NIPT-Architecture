#!/usr/bin/env python3
import argparse
import json
import pandas as pd

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output")
    parser.add_argument("json_files", nargs="+")
    args = parser.parse_args()

    all_data = []
    for f_path in args.json_files:
        with open(f_path, 'r') as f:
            all_data.append(json.load(f))
    
    df = pd.DataFrame(all_data)
    df.to_excel(args.output, index=False)

if __name__ == "__main__":
    main()