"""Frozen rules of WP3a. python analyse_position.py run01"""
import sys
from pathlib import Path

import pandas as pd

pd.set_option("display.width", 230, "display.max_columns", 30, "display.max_rows", 200, "display.float_format", "{:.3f}".format)
R = Path(sys.argv[1])
d, m = pd.read_parquet(R / "scores.parquet"), pd.read_csv(R / "configs.csv")
s = d.groupby(["deleted", "config", "ref", "season", "arm"]).rmse.mean().unstack("arm").reset_index()
s["CB"], s["XB"], s["CX"] = s.C - s.B, s.B10 - s.B, s.C - s.B10
full, dele = s[s.deleted == "none"], s[s.deleted != "none"]
k = ["config", "ref"]
t = full.groupby(k)[["CB", "XB", "CX"]].mean().add_prefix("mean_")
t["mean_CB_without"] = dele.groupby(k).CB.mean()
n = full[full.season == "US-Ne3-2013"].set_index(k)
t["ne3_B"], t["ne3_CB"], t["ne3_XB"] = n.B, n.CB, n.XB
t["ne3_fraction"] = t.ne3_XB / t.ne3_CB
t["claim1"] = t.mean_CB_without.abs() <= 0.03
t["claim2"] = (t.ne3_CB <= -0.33) & (t.ne3_fraction >= 0.8)
t = t.reset_index().merge(m, on="config")
t.to_csv(R / "summary.csv", index=False)
full.to_csv(R / "season_means.csv", index=False)
print(t[t.kind != "random"][["kind", "ref", "dx_US-Ne3", "dy_US-Ne3", "days", "ne3_2013_second_share_max", "ne3_2013_cells_mean", "mean_CB", "mean_XB", "mean_CX",
      "mean_CB_without", "ne3_B", "ne3_CB", "ne3_XB", "ne3_fraction", "claim1", "claim2"]].to_string(index=False))
b = t.groupby(["config", "kind"])[["claim1", "claim2"]].all().reset_index()
print(b.groupby("kind")[["claim1", "claim2"]].agg(["sum", "size"]))
print(t.groupby(["kind", "ref"])[["mean_CB", "mean_CX", "mean_CB_without", "ne3_CB", "ne3_fraction"]].describe(percentiles=[.5]).T.to_string())
r = b.groupby("kind")[["claim1", "claim2"]].mean()
for c in ("claim1", "claim2"):
    print(c, "robust" if r.loc["common_50", c] == 1 and r.loc["common_100", c] >= .9 and r.loc["random", c] >= .9 else "position-sensitive")
