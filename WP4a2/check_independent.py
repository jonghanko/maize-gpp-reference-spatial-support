"""Written after the result was seen. Independent recomputation from raw windows plus alternative averages. Run locally."""
import gzip, csv, json, collections
import numpy as np
import pandas as pd
sh = collections.defaultdict(list)
for r in csv.DictReader(gzip.open("../WP4a/cell_shares.csv.gz", "rt")):
    sh[r["site"], int(r["year"]), int(r["month"])].append((int(r["grow"]), int(r["gcol"]), float(r["share"])))
def cell(z, i, j):
    """(red, nir) or None, written out bit by bit."""
    q = int(z["sur_refl_state_500m"][i, j])
    if q == 65535 or q & 3 in (1, 2) or q >> 2 & 1 or q >> 8 & 3 or q >> 10 & 1 or q >> 12 & 1 or q >> 15 & 1:
        return None
    v = [int(z[f"sur_refl_b{b:02d}"][i, j]) for b in (1, 2, 4, 6, 7)]
    if any(x == -28672 or x < -100 or x > 10000 for x in v):
        return None
    return max(v[0], 0), max(v[1], 0)
nd = lambda c: (sum(x[1] for x in c) - sum(x[0] for x in c)) / (sum(x[1] for x in c) + sum(x[0] for x in c))
out = []
for a in json.load(open("ACQUISITION.json")):
    m = int(a["anchor"][5:7]); s = sh[a["site"], a["year"], m]
    if not 6 <= m <= 9 or not s: continue
    z = np.load(a["file"]); c = [cell(z, r - a["row0"], k - a["col0"]) for r, k, _ in s]
    if None in c: continue
    # frozen B10 is the unweighted mean of cells with at least 10%; the core-weighted version is shown as an alternative
    w = [x[2] for x in s]; t = sum(x for x in w if x >= .1)
    R = sum(x * y[0] for x, y in zip(w, c) if x >= .1) / t; N = sum(x * y[1] for x, y in zip(w, c) if x >= .1) / t
    b10u = nd([y for x, y in zip(w, c) if x >= .1])
    out.append((a["site"], a["year"], m, nd(c) - b10u, nd(c) - (N - R) / (N + R), min(w) < .1))
o = pd.DataFrame(out, columns=["site", "year", "month", "main", "alt", "has"])
r = pd.read_csv("ndvi_contrast.csv").set_index(["site", "year"])
ref = pd.read_csv("../WP2/run01/scenes.csv"); ref["month"] = pd.to_datetime(ref.anchor).dt.month
ref = ref[ref.month.between(6, 9) & ref.season.str.contains("Ne3") & ref.B.notna()].assign(main=lambda q: q.B - q.B10, has=True)
def S(g):
    f = lambda q: q.main.abs().mean()
    return pd.Series({"D": f(g), "only_with_marginal": f(g[g.has]), "JunJul": f(g[g.month < 8]), "AugSep": f(g[g.month > 7]), "max": g.main.abs().max()})
t = o.groupby(["site", "year"]).apply(S, include_groups=False)
t["D_if_B10_weighted"] = o["alt"].abs().groupby([o.site, o.year]).mean()
print(t.round(4).to_string()); print("max |D - stored|", (t.D - r.D).abs().max())
print(ref.groupby("season").apply(S, include_groups=False).round(4).to_string())
