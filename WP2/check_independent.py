"""Independent recheck of WP2 (no code shared with run_/analyse_mechanism.py) plus exploratory B10 intervals."""
import glob
from itertools import product
import numpy as np
import pandas as pd

R = "../archive/"
sc = pd.read_csv("results01/A_ne3_cells_by_scene.csv")
worst = 0.0
for year, folder, r0, c0 in ((2013, R + "matched_support_pilot_v0_1/spatial_experiment/raw_windows/US-Ne3/2013/", 2116, 1779),
                             (2011, R + "early_mead_v0_1/optical_inputs/raw_windows/2011/", None, None)):
    if r0 is None:
        import json
        w = json.load(open(R + "early_mead_v0_1/optical_inputs/FROZEN_OPTICAL_PROTOCOL.json"))["year_union_windows"]["2011"]
        r0, c0 = w["row_off"], w["col_off"]
    for _, s in sc[sc.season == f"US-Ne3-{year}"].iterrows():
        doy = pd.Timestamp(s.anchor).dayofyear
        z = np.load(glob.glob(f"{folder}MOD09A1.A{year}{doy:03d}.*.npz")[0])
        for col, row in (("T", 2116), ("N", 2117)):
            r, n = (float(z[b][row - r0, 1779 - c0]) for b in ("sur_refl_b01", "sur_refl_b02"))
            worst = max(worst, abs((n - r) / (n + r) - s[col]))
print("scenes checked", len(sc), "max cell NDVI difference", worst)

p = pd.read_parquet("run01/predictions_wp2.parquet")
old = pd.read_parquet("../WP1b/run01/predictions_rf2000.parquet")
worst = 0.0
tab = pd.read_csv("results01/F_alternative_baseline.csv").set_index(["design", "ref", "season"])
curve = pd.read_csv("results01/E_mixing_curve.csv").set_index(["design", "ref", "season", "train"])
cen = pd.read_csv("results01/C_centred_rmse.csv").set_index(["design", "ref", "season"])


def rms(d, centred=False):
    v = []
    for _, g in d.groupby("seed"):
        e = (g.y_pred - g.y_true).to_numpy()
        v.append(np.sqrt(np.mean((e - (e.mean() if centred else 0)) ** 2)))
    assert len(v) == 20
    return np.mean(v)


for i, row in tab.iterrows():
    q = p[(p.kind == "b10") & (p.design == i[0]) & (p.ref == i[1]) & (p.season == i[2])]
    o = old[(old.design == i[0]) & (old.ref == i[1]) & (old.season == i[2])]
    worst = max(worst, abs(rms(q) - row.B10B10), abs(rms(o[(o.train == "C") & (o.test == "C")]) - row.CC),
                abs(rms(o[(o.train == "B") & (o.test == "C")], True) - cen.loc[i, "cen_BC"]))
for i, row in curve.iterrows():
    for w in ("w0.0", "w0.5", "w1.0"):
        q = p[(p.kind == "mix") & (p.design == i[0]) & (p.ref == i[1]) & (p.season == i[2]) & (p.train == i[3]) & (p.test == w)]
        worst = max(worst, abs(rms(q) - row[w]))
print("max RMSE difference", worst)

print("\nExploratory: C/C - B10/B10, exact bootstrap over 7 site-seasons")
idx = np.stack(np.meshgrid(*[np.arange(7)] * 7, indexing="ij"), -1).reshape(-1, 7)
for d, ref in product(("loso", "loyo"), ("VUT_REF", "CUT_REF")):
    x = tab.loc[d, ref]["CC-B10B10"].to_numpy()
    b = np.percentile(x[idx].mean(1), [2.5, 97.5])
    f = np.array(list(product((-1, 1), repeat=7))) @ x / 7
    print(d, ref, "mean %.4f  CI %.4f %.4f  n_neg %d  signflip p %.3f" % (x.mean(), *b, (x < 0).sum(), np.mean(np.abs(f) >= abs(x.mean()) - 1e-12)))
print("\nB10/B10 - B/B by season (Ne1 and Ro1 test inputs are nearly unchanged)")
t = tab.reset_index()
t["d"] = t.B10B10 - t.BB
print(t.pivot(index="season", columns=["design", "ref"], values="d").round(4))
dl = pd.read_parquet("run01/daily_inputs.parquet")
dl = dl[pd.to_datetime(dl.date).dt.month.between(5, 10)]
print((dl.B10 - dl.B).abs().groupby(dl.season).mean().round(5).to_dict())
print("C-B10", (dl.C - dl.B10).abs().groupby(dl.season).mean().round(5).to_dict())
