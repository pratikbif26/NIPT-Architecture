"""Leave-one-out screen of control autosome read fractions. Rules: docs/cohort70/screen_rules.md"""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
ctl, counts, outdir = sys.argv[1:4]
meta = pd.read_csv(ctl, sep="\t").set_index("run")
c = pd.read_csv(counts, sep="\t", dtype={"chrom": str}).pivot(index="run", columns="chrom", values="reads")
c = c[[str(i) for i in range(1, 23)]].loc[meta.index]
assert len(c) == 50 and not c.isna().any().any()
f = c.div(c.sum(axis=1), axis=0)
thr = pd.Series({str(i): (3.0 if i in (13, 18, 21) else 4.0) for i in range(1, 23)})

def loo(f, robust):
    z = pd.DataFrame(index=f.index, columns=f.columns, dtype=float)
    for r in f.index:
        o = f.drop(r)
        if robust:
            m = o.median(); s = 1.4826 * (o - m).abs().median()
        else:
            m = o.mean(); s = o.std(ddof=1)
        z.loc[r] = (f.loc[r] - m) / s
    return z
zp, zr = loo(f, False), loo(f, True)
fc = meta["flowcell"]
zf = pd.concat([loo(f[fc == k], False) for k in sorted(fc.unique())]).loc[f.index]
flag = zp.abs().gt(thr, axis=1)
rflag = zr.abs().gt(thr, axis=1)
for n, t in [("z_plain", zp), ("z_robust", zr), ("z_within_flowcell", zf)]:
    t.round(2).insert(0, "flowcell", fc) if False else None
    o = t.round(2); o.insert(0, "flowcell", fc); o.to_csv(f"{outdir}/{n}.tsv", sep="\t")
f.to_csv(f"{outdir}/fractions.tsv", sep="\t")
print("controls flagged (plain):", int(flag.any(axis=1).sum()))
for r in f.index:
    if flag.loc[r].any():
        cs = list(flag.columns[flag.loc[r]])
        print(r, fc[r], "plain:", {k: round(zp.loc[r, k], 2) for k in cs}, "robust:", {k: round(zr.loc[r, k], 2) for k in cs})
print("controls flagged (robust only, sensitivity):", sorted(set(rflag.index[rflag.any(axis=1)]) - set(flag.index[flag.any(axis=1)])))
print("robust-flag chroms:", {r: list(rflag.columns[rflag.loc[r]]) for r in rflag.index if rflag.loc[r].any()})
print("flagged by flowcell:", flag.any(axis=1).groupby(fc).sum().to_dict())
print("flags by chromosome:", flag.sum()[flag.sum() > 0].to_dict())
print("within-flowcell |Z| >thr cells:", int(zf.abs().gt(thr, axis=1).sum().sum()), "; plain:", int(flag.sum().sum()))
print("max|Z| plain per chrom:\n", zp.abs().max().round(2).to_dict())
# fraction of variance by flowcell (eta^2) per chromosome
eta = {k: round(1 - sum(((f.loc[fc == g, k] - f.loc[fc == g, k].mean()) ** 2).sum() for g in fc.unique()) / ((f[k] - f[k].mean()) ** 2).sum(), 2) for k in f.columns}
print("flowcell eta^2 by chrom:", eta)
X = (f - f.mean()) / f.std(ddof=1)
p = PCA(2).fit(X); y = p.transform(X)
fig, ax = plt.subplots(figsize=(7, 5.5))
for k in sorted(fc.unique()):
    m = (fc == k).values; ax.scatter(y[m, 0], y[m, 1], label=k, s=40)
for i, r in enumerate(f.index):
    if flag.loc[r].any(): ax.annotate(r, y[i], fontsize=7)
ax.set_xlabel(f"PC1 ({p.explained_variance_ratio_[0]:.0%})"); ax.set_ylabel(f"PC2 ({p.explained_variance_ratio_[1]:.0%})")
ax.set_title("50 controls, autosome read fractions (z-scored), by flowcell"); ax.legend(fontsize=8)
fig.savefig(f"{outdir}/controls_pca_by_flowcell.png", dpi=130, bbox_inches="tight")
print("PCA var:", p.explained_variance_ratio_.round(3))
