"""WP1d scoring. python analyse_placebo.py --run run01 --out results01 --wp1b ../WP1b --wp2 ../WP2"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

p = argparse.ArgumentParser()
for k in ("run", "out", "wp1b", "wp2"):
    p.add_argument("--" + k, type=Path, required=True)
a = p.parse_args()
a.out.mkdir(parents=True, exist_ok=True)
pd.set_option("display.width", 220, "display.max_columns", 40, "display.float_format", "{:.4f}".format)
arms = pd.read_csv(a.run / "arms.csv", dtype={"label": str})
d = pd.read_parquet(a.run / "season_scores.parquet").merge(arms, on="arm")

# Validation against stored WP1b and WP2 predictions, same seeds
w1 = pd.read_parquet(a.wp1b / "run01/predictions_rf2000.parquet")
w1 = w1[w1.design.isin(["loso", "loyo"]) & (w1.train == w1.test)].assign(kind=lambda x: x.train)
w2 = pd.read_parquet(a.wp2 / "run01/predictions_wp2.parquet")
w2 = w2[w2.kind == "b10"].assign(kind="B10")
cols = ["kind", "design", "ref", "seed", "season"]
old = pd.concat([w[w.seed < 1005][cols].assign(se=(w.y_pred - w.y_true) ** 2) for w in (w1, w2)])
old = np.sqrt(old.groupby(cols).se.mean())
new = d[d.kind.isin(["B", "C", "B10"])].set_index(cols).rmse
assert len(new) == len(old) == 3 * 2 * 2 * 5 * 7
worst = float((new - old.reindex(new.index)).abs().max())
print("max difference from stored WP1b/WP2 RMSE", worst)
assert worst < 1e-9

m = d.groupby(["kind", "label", "design", "ref"]).rmse.mean().reset_index()
m.to_csv(a.out / "macro_by_arm.csv", index=False)
s = d.groupby(["kind", "label", "design", "ref", "season"]).rmse.mean().reset_index()
s.to_csv(a.out / "season_by_arm.csv", index=False)
fixed = m[m.kind == m.label].pivot(index=["design", "ref"], columns="kind", values="rmse")[["B", "B5", "B10", "MAX", "C10", "C"]]
print("\nMean RMSE by rule\n", fixed)
fixed.reset_index().to_csv(a.out / "rules.csv", index=False)
fs = s[s.kind == s.label].pivot(index=["design", "ref", "season"], columns="kind", values="rmse")
for k in ("B5", "MAX", "C10", "C"):
    fs[k + "-B10"] = fs[k] - fs.B10
print("\nSeason differences from B10\n", fs[[c for c in fs if c.endswith("-B10")]])
fs.reset_index().to_csv(a.out / "rules_by_season.csv", index=False)

rows = []
for (design, ref), f in fixed.iterrows():
    for real, plc in (("C10", "flip_month"), ("C10", "flip_year"), ("C", "dirichlet"), ("B10", "dirichlet")):
        q = m[(m.kind == plc) & (m.design == design) & (m.ref == ref)]
        if plc == "flip_year":
            q = q[q.label != "0000"]
        x = q.rmse.to_numpy()
        rows.append(dict(design=design, ref=ref, real=real, placebo=plc, n=len(x), real_minus_B10=f[real] - f.B10,
                         placebo_minus_B10_mean=x.mean() - f.B10, placebo_sd=x.std(ddof=1), placebo_min=x.min() - f.B10,
                         placebo_max=x.max() - f.B10, share_placebo_better_than_B10=np.mean(x < f.B10),
                         n_placebo_as_good=int((x <= f[real]).sum()), p=(1 + (x <= f[real]).sum()) / (len(x) + 1)))
t = pd.DataFrame(rows)
t.to_csv(a.out / "placebo_tests.csv", index=False)
print("\nPlacebo tests\n", t.to_string(index=False))
print("\nMean |NDVI - B10|\n", arms.groupby("kind").mean_abs_diff_from_B10.agg(["mean", "min", "max"]))
fy = m[m.kind == "flip_year"].pivot(index="label", columns=["design", "ref"], values="rmse") - fixed.B10
print("\nflip_year minus B10 (0000 = C10, 1111 = fully reversed)\n", fy)
c = t[(t.real == "C10") & (t.placebo == "flip_month")]
r = json.loads((a.run / "RUN_RECEIPT.json").read_text())
print("\n== DECISIONS")
print("precise_weighting_supported", bool((c.real_minus_B10 < 0).all() and (c.p <= 0.05).all()))
print("better_than_arbitrary", bool((t[(t.real == "C")].p <= 0.05).all()))
print("threshold_robust 10-30%", r["smallest_weight_from_10pct"] >= 0.30, r)
