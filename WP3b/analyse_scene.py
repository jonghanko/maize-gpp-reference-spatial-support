"""Frozen rules of WP3b. python analyse_scene.py run01"""
import sys
from pathlib import Path

import pandas as pd

pd.set_option("display.width", 220, "display.max_columns", 40, "display.max_rows", 200, "display.float_format", "{:.3f}".format)
R = Path(sys.argv[1])
d, m = pd.read_parquet(R / "scores.parquet"), pd.read_csv(R / "configs.csv")
s = d.groupby(["deleted", "config", "ref", "season", "arm"]).rmse.mean().unstack("arm").reset_index()
s["CB"], s["XB"], s["CX"] = s.C - s.B, s.B10 - s.B, s.C - s.B10
full, dele = s[s.deleted == "none"], s[s.deleted != "none"]
k = ["config", "ref"]
t = full.groupby(k)[["B", "B10", "C", "CB", "XB", "CX"]].mean().add_prefix("mean_")
t["mean_CB_without"] = dele.groupby(k).CB.mean()
n = full[full.season == "US-Ne3-2013"].set_index(k)
t["ne3_B"], t["ne3_C"], t["ne3_CB"], t["ne3_XB"] = n.B, n.C, n.CB, n.XB
t["claim1"] = t.mean_CB_without.abs() <= 0.03
t["claim2"] = (t.ne3_CB <= -0.33) & (t.ne3_XB / t.ne3_CB >= 0.8)
t["negative"], t["negative_CX"] = t.mean_CB < 0, t.mean_CX < 0
t = t.reset_index().merge(m, on="config")
t.to_csv(R / "summary.csv", index=False); full.to_csv(R / "season_means.csv", index=False)
q = lambda p: (lambda v: v.quantile(p))
for c in ("mean_B", "mean_C", "mean_CB", "mean_XB", "mean_CX", "mean_CB_without", "ne3_B", "ne3_C", "ne3_CB"):
    g = t.groupby(["ref", "kind"])[c]
    print(c); print(pd.DataFrame(dict(min=g.min(), q025=g.quantile(.025), median=g.median(), mean=g.mean(), q975=g.quantile(.975), max=g.max())))
print(t.groupby(["ref", "kind"])[["negative", "negative_CX", "claim1", "claim2"]].agg(["sum", "size"]).to_string())
f = t[t.kind == "fixed25_scene50"]
w = f.groupby(["direction", "ref"]).mean_CB.agg(["min", "mean", "max"]).unstack("ref")
print("directions 0=E 1=NE 2=N ... 7=SE"); print(w)
stable = (t[t.kind == "scene_50"].groupby("ref").negative.mean() >= 0.95).all()
persists = any((w["mean"].loc[i] > 0).all() for i in (1, 2))
print("random_only:", "stable" if stable else "unstable", "| fixed_plus_random:", "persists" if persists else "does not persist")
b = t[t.kind == "scene_50"].groupby("config")[["claim1", "claim2"]].all().mean()
for c in b.index:
    print(c, round(b[c], 3), "robust" if b[c] >= 0.9 else "position-sensitive")
