"""P5 batch-effect check by flowcell. Descriptive only: no new thresholds or hypotheses.
usage: batch_effect.py  (run from repo root; writes docs/cohort70/p5_*.tsv and p5_pca.png)"""
import glob, os, csv
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import beta
from sklearn.decomposition import PCA

D = "docs/cohort70"
SE = "results_cohort70_analysis/size_exp"
ctl = pd.read_csv("controls.tsv", sep="\t").set_index("run")
tst = pd.read_csv("tests.tsv", sep="\t").set_index("run")
clean = [l.strip() for l in open("cohort70_controls_clean.txt") if l.strip()]
fcmap = pd.concat([ctl["flowcell"], tst["flowcell"]])
assert len(clean) == 44

def cp(k, n, a=0.05):
    lo = 0.0 if k == 0 else beta.ppf(a / 2, k, n - k + 1)
    hi = 1.0 if k == n else beta.ppf(1 - a / 2, k + 1, n - k)
    return f"{k}/{n} [{lo:.3f},{hi:.3f}]"

def eta2(vals, groups):
    v = np.asarray(vals, float); g = np.asarray(groups)
    sst = ((v - v.mean()) ** 2).sum()
    ssb = sum(((v[g == k].mean() - v.mean()) ** 2) * (g == k).sum() for k in set(g))
    return ssb / sst

# fractions: 50 controls + 20 tests
cc = pd.read_csv(f"{D}/control_autosome_counts.tsv", sep="\t", dtype={"chrom": str}).pivot(index="run", columns="chrom", values="reads")
tc = pd.read_csv(f"{D}/test_autosome_counts.tsv", sep="\t", dtype={"chrom": str}).pivot(index="run", columns="chrom", values="reads")
cols = [str(i) for i in range(1, 23)]
cc, tc = cc[cols], tc[cols]
fc_ = cc.div(cc.sum(axis=1), axis=0); ft = tc.div(tc.sum(axis=1), axis=0)

# (a1) eta^2 of flowcell on read fractions, clean 44
g44 = fcmap[clean].values
rows = [{"chrom": c, "eta2_fraction_clean44": round(eta2(fc_.loc[clean, c], g44), 3)} for c in cols]
a1 = pd.DataFrame(rows)
base44 = 4 / 43  # expected eta^2 with 5 groups and no effect, n = 44

# (a2) eta^2 of flowcell on arm Z of held-out controls, one row per control = mean Z over that size's draws
def readz(dr, s):
    a1_ = {r[0][3:]: float(r[1]) for r in list(csv.reader(open(f"{dr}/pred/{s}/{s}_full_chr_stats.txt"), delimiter="\t"))[1:] if r[0][3:].isdigit()}
    a2_ = {r["Chr"]: float(r["regression_z"]) for r in csv.DictReader(open(f"{dr}/pred/{s}/{s}_niptR_stats.txt"), delimiter="\t") if r["Chr"].isdigit()}
    return a1_, a2_
Z = {}  # (size, arm, sample) -> {chr: [z...]}
for dr in sorted(glob.glob(f"{SE}/s*_r*")):
    if not os.path.exists(f"{dr}/done"): continue
    size = int(os.path.basename(dr)[1:].split("_r")[0])
    for line in open(f"{dr}/predict.tsv"):
        s, grp = line.split()[:2]
        if grp != "heldout": continue
        for arm, z in zip((1, 2), readz(dr, s)):
            for c in cols: Z.setdefault((size, arm, s), {}).setdefault(c, []).append(z[c])
a2rows = []
for size in sorted({k[0] for k in Z}):
    for arm in (1, 2):
        ss = sorted({k[2] for k in Z if k[0] == size and k[1] == arm})
        g = fcmap[ss].values
        e = [eta2([np.mean(Z[(size, arm, s)][c]) for s in ss], g) for c in cols]
        a2rows.append({"size": size, "arm": arm, "n_controls": len(ss), "mean_eta2": round(np.mean(e), 3),
                       "max_eta2": round(max(e), 3), "max_chr": cols[int(np.argmax(e))],
                       "expected_if_no_effect": round(4 / (len(ss) - 1), 3)})
a2 = pd.DataFrame(a2rows)

# (b) flagged-autosome rate by flowcell (from size_draws_long.tsv)
L = pd.read_csv(f"{D}/size_draws_long.tsv", sep="\t")
L["flowcell"] = L["sample"].map(fcmap)
brows = []
for (size, grp, fl), g in L.groupby(["size", "group", "flowcell"]):
    brows.append({"size": size, "group": grp, "flowcell": fl, "evals": len(g),
                  "arm1_mean_flagged": round(g["arm1_n"].mean(), 2), "arm1_ge1": cp(int((g.arm1_n >= 1).sum()), len(g)),
                  "arm1_ge5": cp(int((g.arm1_n >= 5).sum()), len(g)),
                  "arm2_mean_flagged": round(g["arm2_n"].mean(), 2), "arm2_ge1": cp(int((g.arm2_n >= 1).sum()), len(g))})
b = pd.DataFrame(brows)

# (d) PCA: fit on clean 44 fractions (centred), project the 20 tests
Xc, Xt = fc_.loc[clean].values, ft.values
mu = Xc.mean(0)
pca = PCA(n_components=5).fit(Xc - mu)
Pc, Pt = pca.transform(Xc - mu), pca.transform(Xt - mu)
pc = pd.DataFrame(np.vstack([Pc, Pt])[:, :5].round(5), columns=[f"PC{i}" for i in range(1, 6)],
                  index=clean + list(ft.index))
pc.insert(0, "group", ["control"] * 44 + ["test"] * len(ft)); pc.insert(1, "flowcell", fcmap[pc.index].values)
pc.to_csv(f"{D}/p5_pca_scores.tsv", sep="\t")
ve = pca.explained_variance_ratio_
# eta^2 of flowcell on each clean PC
pe = {f"PC{i+1}": round(eta2(Pc[:, i], g44), 3) for i in range(5)}
fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
cmap = {k: f"C{i}" for i, k in enumerate(sorted(fcmap.unique()))}
for k in cmap:
    m = [fcmap[s] == k for s in clean]; mt = [fcmap[s] == k for s in ft.index]
    ax[0].scatter(Pc[m, 0], Pc[m, 1], c=cmap[k], label=k, s=22)
    ax[0].scatter(Pt[mt, 0], Pt[mt, 1], c=cmap[k], marker="^", s=40, edgecolors="k")
    ax[1].scatter(Pc[m, 1], Pc[m, 2], c=cmap[k], s=22)
    ax[1].scatter(Pt[mt, 1], Pt[mt, 2], c=cmap[k], marker="^", s=40, edgecolors="k")
ax[0].set_xlabel(f"PC1 ({ve[0]:.1%})"); ax[0].set_ylabel(f"PC2 ({ve[1]:.1%})")
ax[1].set_xlabel(f"PC2 ({ve[1]:.1%})"); ax[1].set_ylabel(f"PC3 ({ve[2]:.1%})")
ax[0].legend(fontsize=7); fig.suptitle("Autosome read fractions: clean 44 controls (circles) fit; 20 tests (triangles) projected. Descriptive.")
fig.tight_layout(); fig.savefig(f"{D}/p5_pca.png", dpi=110)

# (e) SRR357992
S = "SRR357992"
zp = pd.read_csv(f"{D}/z_plain.tsv", sep="\t", index_col=0); zw = pd.read_csv(f"{D}/z_within_flowcell.tsv", sep="\t", index_col=0)
zr = pd.read_csv(f"{D}/z_robust.tsv", sep="\t", index_col=0)
ch = [str(i) for i in range(1, 23)]
sub = L[(L["sample"] == S)]
others = L[(L.group == "heldout") & (L.flowcell == fcmap[S]) & (L["sample"] != S)]
e_rows = [
    ("flowcell", fcmap[S]), ("in clean 44", S in clean),
    ("max |Z| plain LOO (chr)", f"{zp.loc[S, ch].abs().max():.2f} ({zp.loc[S, ch].abs().idxmax()})"),
    ("max |Z| robust LOO (chr)", f"{zr.loc[S, ch].abs().max():.2f} ({zr.loc[S, ch].abs().idxmax()})"),
    ("max |Z| within-flowcell LOO (chr); descriptive, n=10", f"{zw.loc[S, ch].abs().max():.2f} ({zw.loc[S, ch].abs().idxmax()})"),
    ("held-out evaluations (draws where not drawn)", len(sub)),
    ("arm1 mean flagged autosomes, this sample", round(sub.arm1_n.mean(), 2) if len(sub) else "n/a"),
    ("arm1 mean flagged autosomes, other held-out on same flowcell", round(others.arm1_n.mean(), 2)),
    ("arm2 mean flagged autosomes, this sample", round(sub.arm2_n.mean(), 2) if len(sub) else "n/a"),
    ("PC1..PC3 of S", ", ".join(f"{x:.4f}" for x in pc.loc[S, ["PC1", "PC2", "PC3"]])),
    ("PC1 range clean44", f"{Pc[:,0].min():.4f} to {Pc[:,0].max():.4f}"),
    ("rank of |PC1| among clean 44 (1=largest)", int((np.abs(Pc[:, 0]) > abs(pc.loc[S, "PC1"])).sum() + 1)),
    ("rank of |PC2| among clean 44", int((np.abs(Pc[:, 1]) > abs(pc.loc[S, "PC2"])).sum() + 1)),
]
e = pd.DataFrame(e_rows, columns=["item", "value"])

a1.to_csv(f"{D}/p5_eta2_fractions.tsv", sep="\t", index=False)
a2.to_csv(f"{D}/p5_eta2_armZ_heldout.tsv", sep="\t", index=False)
b.to_csv(f"{D}/p5_flag_rate_by_flowcell.tsv", sep="\t", index=False)
e.to_csv(f"{D}/p5_SRR357992.tsv", sep="\t", index=False)
pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_rows", 200)
print("eta2 fractions (expected if no effect %.3f): mean %.3f, max %.3f at chr%s" % (base44, a1.iloc[:, 1].mean(), a1.iloc[:, 1].max(), a1.loc[a1.iloc[:, 1].idxmax(), "chrom"]))
print(a1.T.to_string(header=False))
print(a2.to_string(index=False))
print("PCA var explained:", np.round(ve, 3), "flowcell eta2 per PC:", pe)
print(pc.groupby(["group", "flowcell"])[["PC1", "PC2", "PC3"]].mean().round(4).to_string())
print(b.to_string(index=False))
print(e.to_string(index=False))
