"""Summarise the P2 main run (rules: docs/cohort70/analysis_rules.md). usage: summarise_main.py outdir out.tsv"""
import sys, glob, os, csv
o, out = sys.argv[1:3]
rows = []
for f in sorted(glob.glob(f"{o}/Arm1_WisecondorX/*_full_chr_stats.txt")):
    s = os.path.basename(f).split("_full")[0]
    a1 = {r[0][3:]: float(r[1]) for r in list(csv.reader(open(f), delimiter="\t"))[1:] if r[0][3:].isdigit()}
    a2 = {r["Chr"]: float(r["regression_z"]) for r in csv.DictReader(open(f"{o}/Arm2_niptR/{s}_niptR_stats.txt"), delimiter="\t") if r["Chr"].isdigit()}
    seg = [l.split("\t") for l in open(f"{o}/Arm1_WisecondorX/{s}_aberrations.bed").read().splitlines()[1:]]
    autoseg = [x for x in seg if x[0].isdigit() and abs(float(x[4])) > 3]
    ff = float(open(f"{o}/Summary_Reports/3_FetalFraction/{s}_seqff.txt").read().splitlines()[1].split("\t")[1])
    f1 = sorted((c for c, z in a1.items() if abs(z) > 3), key=int); f2 = sorted((c for c, z in a2.items() if abs(z) > 3), key=int)
    rows.append(dict(sample=s, ff=round(ff, 3), arm1_n=len(f1), arm1_chr=",".join(f1), arm2_n=len(f2), arm2_chr=",".join(f2),
                     agree=f1 == f2, autosomal_segments_z3=len(autoseg)))
with open(out, "w") as w:
    d = csv.DictWriter(w, rows[0].keys(), delimiter="\t"); d.writeheader(); d.writerows(rows)
n = len(rows)
print("tests:", n, "| arm1 >=5 flagged:", sum(r["arm1_n"] >= 5 for r in rows), "| arm2 >=5:", sum(r["arm2_n"] >= 5 for r in rows))
print("arm1 flagged median/max:", sorted(r["arm1_n"] for r in rows)[n // 2], max(r["arm1_n"] for r in rows), "| arm2:", sorted(r["arm2_n"] for r in rows)[n // 2], max(r["arm2_n"] for r in rows))
print("arms agree (same flagged set):", sum(r["agree"] for r in rows), "of", n)
print("ff range:", min(r["ff"] for r in rows), max(r["ff"] for r in rows))
for r in rows:
    if r["arm1_n"] or r["arm2_n"]: print(r["sample"], "A1:", r["arm1_chr"], "| A2:", r["arm2_chr"], "| segs:", r["autosomal_segments_z3"])
