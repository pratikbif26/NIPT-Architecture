"""Summarise the reference-size experiment (rules: analysis_rules.md, agreement_definition.md).
usage: summarise_size.py size_exp_dir long.tsv summary.tsv   (only draws with a 'done' file are used)"""
import sys, os, csv, glob, math
from collections import defaultdict
d, long_out, sum_out = sys.argv[1:4]

def cp(k, n, a=0.05):  # Clopper-Pearson exact interval by bisection on the binomial tail
    def pmf(i, p):  # log-space: n can be in the thousands
        if p <= 0 or p >= 1: return float(i == (0 if p <= 0 else n))
        return math.exp(math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * math.log(p) + (n - i) * math.log1p(-p))
    def tail_ge(p): return sum(pmf(i, p) for i in range(k, n + 1))
    def tail_le(p): return sum(pmf(i, p) for i in range(0, k + 1))
    def bis(f, target, inc):
        lo, hi = 0.0, 1.0
        for _ in range(60):
            m = (lo + hi) / 2
            if (f(m) < target) == inc: lo = m
            else: hi = m
        return (lo + hi) / 2
    return (0.0 if k == 0 else bis(tail_ge, a / 2, True), 1.0 if k == n else bis(tail_le, a / 2, False))
assert abs(cp(0, 10)[1] - 0.3085) < 1e-3, cp(0, 10)  # known case: 0/10 -> upper 0.308

rows = []
for dr in sorted(glob.glob(f"{d}/s*_r*")):
    if not os.path.exists(f"{dr}/done"): continue
    size, rep = (int(x) for x in os.path.basename(dr)[1:].split("_r"))
    for line in open(f"{dr}/predict.tsv"):
        s, grp = line.split()
        a1 = {r[0][3:]: float(r[1]) for r in list(csv.reader(open(f"{dr}/pred/{s}/{s}_full_chr_stats.txt"), delimiter="\t"))[1:] if r[0][3:].isdigit()}
        a2 = {r["Chr"]: float(r["regression_z"]) for r in csv.DictReader(open(f"{dr}/pred/{s}/{s}_niptR_stats.txt"), delimiter="\t") if r["Chr"].isdigit()}
        f1 = {c for c, z in a1.items() if abs(z) > 3}; f2 = {c for c, z in a2.items() if abs(z) > 3}
        u = f1 | f2
        rows.append(dict(size=size, rep=rep, sample=s, group=grp, arm1_n=len(f1), arm2_n=len(f2),
                         arm1_chr=",".join(sorted(f1, key=int)), arm2_chr=",".join(sorted(f2, key=int)),
                         agree=int(f1 == f2), any_agree=int(bool(f1) == bool(f2)), jaccard=round(len(f1 & f2) / len(u), 3) if u else 1.0,
                         both=len(f1 & f2), only1=len(f1 - f2), only2=len(f2 - f1)))
if not rows: sys.exit("no finished draws")
with open(long_out, "w") as w:
    dw = csv.DictWriter(w, rows[0].keys(), delimiter="\t"); dw.writeheader(); dw.writerows(rows)

g = defaultdict(list)
for r in rows: g[(r["size"], r["group"])].append(r)
def kappa(rs):
    n = 22 * len(rs); b = sum(r["both"] for r in rs); o1 = sum(r["only1"] for r in rs); o2 = sum(r["only2"] for r in rs)
    p1 = (b + o1) / n; p2 = (b + o2) / n; neither = n - b - o1 - o2
    po = (b + neither) / n; pe = p1 * p2 + (1 - p1) * (1 - p2)
    return round((po - pe) / (1 - pe), 3) if pe < 1 else float("nan")
out = []
for (size, grp), rs in sorted(g.items()):
    n = len(rs); reps = sorted({r["rep"] for r in rs})
    rec = dict(size=size, group=grp, draws=len(reps), sample_evals=n)
    for arm in ("arm1", "arm2"):
        k = sum(r[f"{arm}_n"] >= 1 for r in rs); lo, hi = cp(k, n)
        c = sum(r[f"{arm}_n"] for r in rs); clo, chi = cp(c, 22 * n)
        rec.update({f"{arm}_samples_flagged": f"{k}/{n}", f"{arm}_sample_rate_ci": f"{k/n:.3f} [{lo:.3f},{hi:.3f}]",
                    f"{arm}_mean_flagged_autosomes": round(c / n, 2), f"{arm}_call_rate_ci_optimistic": f"{c/(22*n):.4f} [{clo:.4f},{chi:.4f}]",
                    f"{arm}_ge5_flagged": sum(r[f"{arm}_n"] >= 5 for r in rs)})
    rec.update(agree_same_set=f"{sum(r['agree'] for r in rs)}/{n}", agree_any_flag=f"{sum(r['any_agree'] for r in rs)}/{n}",
               mean_jaccard=round(sum(r["jaccard"] for r in rs) / n, 3), kappa=kappa(rs))
    # per-draw spread of the arm1 sample-level flag rate
    for arm in ("arm1", "arm2"):
        rec[f"{arm}_per_draw_rate"] = " ".join(f"{sum(r[f'{arm}_n']>=1 for r in rs if r['rep']==p)}/{sum(1 for r in rs if r['rep']==p)}" for p in reps)
    out.append(rec)
with open(sum_out, "w") as w:
    dw = csv.DictWriter(w, out[0].keys(), delimiter="\t"); dw.writeheader(); dw.writerows(out)
for r in out: print(r["size"], r["group"], "draws", r["draws"], "| arm1", r["arm1_sample_rate_ci"], "mean", r["arm1_mean_flagged_autosomes"], "| arm2", r["arm2_sample_rate_ci"], "mean", r["arm2_mean_flagged_autosomes"], "| agree", r["agree_same_set"], "kappa", r["kappa"])
