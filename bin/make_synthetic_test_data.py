#!/usr/bin/env python3
"""Write small synthetic text fixtures (seed 42) for pytest and stub runs. No real data."""
import argparse
import os
import random

CASES = {
    # case: (chrom -> zscore overrides, aberration rows [(chr,start,end,ratio,z,type)])
    "euploid": ({}, []),
    "t21": ({"21": 5.0}, []),
    "del1p36": ({}, [("1", 0, 28000000, -0.35, -3.8, "loss")]),
}


def wcx_stats(path, overrides, rng, drop_z=False, drop_chr=None):
    header = "chr\tratio.mean\tratio.median\tzscore"
    if drop_z:
        header = "chr\tratio.mean\tratio.median"
    with open(path, "w") as f:
        f.write(header + "\n")
        for c in range(1, 23):
            if str(c) == drop_chr:
                continue
            z = overrides.get(str(c), round(rng.gauss(0, 0.7), 3))
            r = round(z * 0.01, 5)  # log2 ratio, small
            row = f"{c}\t{r}\t{r}\t{z}"
            if drop_z:
                row = f"{c}\t{r}\t{r}"
            f.write(row + "\n")


def nipter_stats(path, overrides, rng):
    with open(path, "w") as f:
        f.write("Chr\tstandard_z\tregression_z\treg_z_m1\treg_z_m2\treg_z_m3\treg_z_m4\n")
        for c in range(1, 23):
            z = overrides.get(str(c), round(rng.gauss(0, 0.7), 3))
            f.write(f"{c}\t{z}\t{z}\t{z}\t{z}\t{z}\t{z}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="test_data")
    a = ap.parse_args()
    rng = random.Random(42)
    os.makedirs(a.out, exist_ok=True)
    for name, (ov, ab) in CASES.items():
        wcx_stats(f"{a.out}/{name}_statistics.txt", ov, rng)
        nipter_stats(os.devnull, ov, rng)  # not written here (no test uses it); keeps the seed-42 stream unchanged
        if name == "t21":  # no test uses a t21 aberrations file
            continue
        with open(f"{a.out}/{name}_aberrations.bed", "w") as f:
            f.write("chr\tstart\tend\tratio\tzscore\ttype\n")
            for r in ab:
                f.write("\t".join(map(str, r)) + "\n")
    wcx_stats(f"{a.out}/nozscore_statistics.txt", {}, rng, drop_z=True)
    wcx_stats(f"{a.out}/nochr13_statistics.txt", {}, rng, drop_chr="13")
    with open(f"{a.out}/biomarkers.csv", "w") as f:
        f.write("Sample_ID,PAPPA_MoM,PlGF_MoM\n")
        f.write("S_NORMAL,1.0,1.1\nS_ABNORMAL,0.3,0.4\nS_BADVAL,abc,1.0\n")
    make_stub_samples(a.out, rng)


# per-sample fixtures for `nextflow -stub`: id -> (total reads, FF, WisecondorX/NIPTeR case)
STUB = {"C1": (2000000, 0.08, "euploid"), "C2": (2000000, 0.09, "euploid"),
        "S_NORMAL": (2000000, 0.08, "euploid"), "S_ABNORMAL": (2000000, 0.07, "t21"),
        "S_LOWFF": (2000000, 0.02, "euploid"), "S_LOWREADS": (500000, 0.08, "euploid")}


def make_stub_samples(out, rng):
    d = f"{out}/stub"
    os.makedirs(d, exist_ok=True)
    for name in ("ref.fa",):
        open(f"{d}/{name}", "w").close()
    with open(f"{d}/controls.txt", "w") as f:
        f.write("# known-euploid controls\nC1\nC2\n")
    for s, (n, ff, case) in STUB.items():
        for ext in ("_final.bam", "_final.bam.bai"):
            open(f"{d}/{s}{ext}", "w").close()
        open(f"{d}/{s}.fq.gz", "w").close()
        status = "PASS" if n >= 1000000 else "FAIL"
        with open(f"{d}/{s}_alignment_metrics.json", "w") as f:
            f.write('{"sample_id": "%s", "total_reads": %d, "mapped_reads": %d, "mapping_rate_pct": 99.0}\n' % (s, n, n))
        with open(f"{d}/{s}.json", "w") as f:
            f.write('{"summary": {}}\n')
        with open(f"{d}/{s}_read_gate.tsv", "w") as f:
            f.write(f"{s}\tread_count\t{n}\t1000000\t{status}\n")
        with open(f"{d}/{s}_seqff.txt", "w") as f:
            f.write("sample_id\tseqff_fraction\tenet\twrsc\n%s\t%s\t%s\t%s\n" % (s, ff, ff, ff))
        ov, ab = CASES[case]
        wcx_stats(f"{d}/{s}_statistics.txt", ov, rng)
        nipter_stats(f"{d}/{s}_niptR_stats.txt", ov, rng)
        with open(f"{d}/{s}_aberrations.bed", "w") as f:
            f.write("chr\tstart\tend\tratio\tzscore\ttype\n")
            for r in ab:
                f.write("\t".join(map(str, r)) + "\n")
    with open(f"{out}/stub/biomarkers.csv", "w") as f:
        f.write("Sample_ID,PAPPA_MoM,PlGF_MoM\n")
        for s in STUB:
            f.write(f"{s},{0.3 if s == 'S_ABNORMAL' else 1.0},{0.4 if s == 'S_ABNORMAL' else 1.1}\n")


if __name__ == "__main__":
    main()
