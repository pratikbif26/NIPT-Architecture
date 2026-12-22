"""Flowcell-balanced random draws from the clean controls. usage: make_draws.py controls.tsv clean.txt outdir
Per size k: equal share per flowcell, capped by availability, remainder spread to flowcells with spare samples.
Writes <outdir>/s<k>_r<i>.txt (drawn IDs) and draws.tsv (size, rep, seed, n_per_flowcell)."""
import sys, random, csv, os
ctl, clean, out = sys.argv[1:4]
ids = [l.strip() for l in open(clean) if l.strip()]
fc = {r["run"]: r["flowcell"] for r in csv.DictReader(open(ctl), delimiter="\t")}
by = {}
for i in ids: by.setdefault(fc[i], []).append(i)
fcs = sorted(by)
os.makedirs(out, exist_ok=True)
rows = []
for k, reps in [(10, 3), (20, 3), (30, 3), (40, 3), (44, 1)]:
    for r in range(1, reps + 1):
        seed = 1000 * k + r
        rng = random.Random(seed)
        alloc = {f: 0 for f in fcs}
        while sum(alloc.values()) < k:  # round-robin keeps balance, respects caps
            for f in rng.sample(fcs, len(fcs)):
                if sum(alloc.values()) < k and alloc[f] < len(by[f]): alloc[f] += 1
        drawn = [i for f in fcs for i in rng.sample(by[f], alloc[f])]
        assert len(drawn) == k and len(set(drawn)) == k
        open(f"{out}/s{k}_r{r}.txt", "w").write("\n".join(sorted(drawn)) + "\n")
        rows.append((k, r, seed, ",".join(f"{f}:{alloc[f]}" for f in fcs)))
with open(f"{out}/draws.tsv", "w") as o:
    o.write("size\trep\tseed\tper_flowcell\n"); [o.write("\t".join(map(str, x)) + "\n") for x in rows]
