#!/usr/bin/env python3
import argparse
import json
import os

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample-id")
    parser.add_argument("--seqff")
    parser.add_argument("--report")
    parser.add_argument("--summary")
    args = parser.parse_args()

    seqff_val = 0.0
    try:
        if os.path.exists(args.seqff):
            with open(args.seqff, 'r') as f:
                lines = f.readlines()
                if len(lines) > 1:
                    seqff_val = float(lines[1].split('\t')[1].strip())
    except Exception as e:
        print(f"Error parsing SeqFF: {e}")

    # Decision based solely on SeqFF algorithm
    status = "PASS" if seqff_val >= 0.04 else "FAIL"

    summary = {
        "sample_id": args.sample_id,
        "fetal_fraction": seqff_val,
        "gate_status": status,
        "method": "SeqFF-Autosomal-Read-Depth"
    }

    with open(args.summary, 'w') as f:
        json.dump(summary, f, indent=4)
    
    with open(args.report, 'w') as f:
        f.write(f"FF Decision Report: {args.sample_id}\n")
        f.write(f"Estimated Fetal Fraction: {seqff_val}\n")
        f.write(f"Status: {status}\n")

if __name__ == "__main__":
    main()