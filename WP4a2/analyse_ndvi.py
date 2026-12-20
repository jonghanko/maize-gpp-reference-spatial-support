"""Apply the frozen WP4a2 rules. Run on WS3: python analyse_ndvi.py cell_shares.csv.gz ../WP2"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, sys.argv[2])
from run_mechanism import ARCH, BANDS, EARLY, PILOT, ndvi, qa, scale

pd.set_option("display.width", 200, "display.max_columns", 30, "display.float_format", "{:.3f}".format)
LOC = {"US-Ne2": "Mead", "US-Tw2": "Twitchell", "US-Bi2": "Bouldin", "US-Bo1": "Bondville", "US-Bo2": "Bondville"}
d = pd.read_csv(sys.argv[1])
acq = json.loads(Path("ACQUISITION.json").read_text())

# Check: cells shared with the archived US-Ne1 windows
cfg = json.loads((EARLY / "FROZEN_OPTICAL_PROTOCOL.json").read_text())
old = {a["item_id"]: (a["path"], cfg["year_union_windows"][str(a["year"])]) for a in json.loads((EARLY / "ACQUISITION_RECEIPT.json").read_text())["scenes"]}
win = {(s["site_id"], s["year"]): s["window"] for s in json.loads((PILOT / "weights.json").read_text())["sites"]}
for a in json.loads((PILOT / "acquisition_manifest.json").read_text())["scenes"]:
    if a["site_id"] == "US-Ne1":
        old[a["item_id"]] = (a["path"], win["US-Ne1", a["year"]])
n = bad = 0
for a in acq:
    if a["site"] == "US-Ne2" and a["item"] in old:
        p, w = old[a["item"]]
        with np.load(a["file"]) as x, np.load(p) as y:
            for b in BANDS + ["sur_refl_state_500m"]:
                for c in (25768, 25769):
                    n += 1
                    bad += int(x[b][11720 - a["row0"], c - a["col0"]] != y[b][11720 - 9600 - w["row_off"], c - 24000 - w["col_off"]])
print("archived US-Ne1 values compared", n, "different", bad)
assert n > 0 and bad == 0

rows = []
for a in acq:
    m = pd.Timestamp(a["anchor"]).month
    if not 6 <= m <= 9:
        continue
    q = d[(d.site == a["site"]) & (d.year == a["year"]) & (d.month == m)]
    r = {"site": a["site"], "year": a["year"], "anchor": a["anchor"], "month": m, "cells": len(q), "marginal": int((q.share < .1).sum())}
    if len(q):
        with np.load(a["file"]) as z:
            refl = {b: scale(z[b]) for b in BANDS}
            good = qa(z["sur_refl_state_500m"])
        for v in refl.values():
            good &= np.isfinite(v)
        i, j, s = q.grow.to_numpy() - a["row0"], q.gcol.to_numpy() - a["col0"], q.share.to_numpy()
        r["usable"] = bool(good[i, j].all())
        if r["usable"]:
            red, nir, big = refl["sur_refl_b01"][i, j], refl["sur_refl_b02"][i, j], s >= .1
            r.update(B=ndvi(np.ones(len(s)) / len(s), red, nir), B10=ndvi(big / big.sum(), red, nir), C=ndvi(s / s.sum(), red, nir))
            if (~big).any():
                r["marg"] = ndvi(~big / (~big).sum(), red, nir)
    rows.append(r)
x = pd.DataFrame(rows)
x["usable"] = x.usable.fillna(False).astype(bool)
x["diff"] = x.B - x.B10
x.to_csv("scenes_new.csv", index=False)

ref = pd.read_csv(Path(sys.argv[2]) / "run01/scenes.csv")
ref = ref[pd.to_datetime(ref.anchor).dt.month.between(6, 9)]
D = (ref.B - ref.B10).abs().groupby(ref.season).mean()
hi, lo = D["US-Ne3-2013"], D["US-Ne3-2011"]
print("reference D: Ne3-2013", hi, "Ne3-2011", lo)
u = x[x.usable]
g = u.groupby(["site", "year"])
t = pd.DataFrame({"scenes": x.groupby(["site", "year"]).size(), "usable": g.size(), "months": g.month.nunique(),
                  "with_marginal": g.marginal.agg(lambda v: (v > 0).sum()), "D": g["diff"].agg(lambda v: v.abs().mean()),
                  "signed": g["diff"].mean(), "max_abs": g["diff"].agg(lambda v: v.abs().max())})
t["marg_minus_main"] = (u.marg - u.B10).groupby([u.site, u.year]).mean()
t = t.reset_index()
t["location"] = t.site.map(LOC)
t["class"] = [("insufficient" if not (n >= 8 and m >= 3) else "as_large" if v >= hi else "small" if v <= lo else "between")
              for n, m, v in zip(t.usable.fillna(0), t.months.fillna(0), t.D)]
t.to_csv("ndvi_contrast.csv", index=False)
print(t.to_string(index=False))
ok = set(t[(t["class"] == "as_large") & (t.location != "Mead")].location)
print("DECISION:", "go" if len(ok) >= 2 else "stop", "as_large outside Mead:", sorted(ok))
