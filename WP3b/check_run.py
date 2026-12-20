"""After the result: reproduce configuration 'none', seed noise, refit one draw directly, neighbour share at US-Ne3-2013."""
import sys
sys.path.insert(0, "../WP3a")
import numpy as np, pandas as pd
import run_position as P
L = P.L
d = pd.read_parquet("run01/scores.parquet"); a = pd.read_parquet("../WP3a/run02_ground/scores.parquet")
k = ["arm", "deleted", "ref", "seed", "season"]
z = d[d.config == 0].set_index(k).rmse - a[(a.config == 0) & (a.seed < 1003)].set_index(k).rmse
print("none vs WP3a configuration 0:", len(z), "max diff", z.abs().max(), "missing", z.isna().sum())
w = d[d.deleted == "none"].pivot_table(index=["config", "ref", "seed", "season"], columns="arm", values="rmse")
m = (w.C - w.B).groupby(level=[0, 1, 2]).mean().groupby(level=[0, 1]).std(); print("seed SD median/max", m.median(), m.max())
# direct refit with sklearn, outside run_position.job
from sklearn.ensemble import RandomForestRegressor
X = np.load("run01/inputs.npy"); c = 7; out = []
for i, arm in enumerate(P.ARMS):
    x = L.pooled(P.SRC, "B", "VUT_REF").copy(); x["NDVI_modis"] = X[c][i]; tr, te = x[x.season != "US-Ne3-2013"], x[x.season == "US-Ne3-2013"]
    est = L.estimator("rf2000", 1001); pr = est.get_params() if not hasattr(est, "steps") else est[-1].get_params()
    r = RandomForestRegressor(**{**pr, "n_jobs": 32}).fit(tr[L.FEATURES].to_numpy(float), tr[L.TARGET].to_numpy(float))
    e = np.sqrt(np.mean((r.predict(te[L.FEATURES].to_numpy(float)) - te[L.TARGET].to_numpy(float)) ** 2))
    s = d[(d.config == c) & (d.arm == arm) & (d.deleted == "none") & (d.ref == "VUT_REF") & (d.seed == 1001) & (d.season == "US-Ne3-2013")].rmse.iloc[0]
    out.append((arm, round(e, 6), abs(e - s)))
print("direct refit", out)
s = pd.read_csv("run01/season_means.csv").merge(pd.read_csv("run01/configs.csv"))
v = s[(s.ref == "VUT_REF")]
print(v[v.kind.isin(["none", "scene_50", "scene_25"])].groupby(["kind", "season"]).CB.agg(["mean", "min", "max", lambda q: (q < 0).mean()]).round(3).to_string())
t = pd.read_csv("run01/summary.csv"); q = t[(t.kind == "scene_50")]
q = q.assign(zero_in=lambda x: x.mean_CB_without.abs() <= .03)
print(q.groupby("ref")[["mean_CB", "mean_CB_without", "mean_CX", "ne3_CB"]].agg(["mean", "std"]).round(3).to_string())
print("season-level wins", (v[v.kind == "scene_50"].groupby("config").CB.apply(lambda x: (x < 0).sum())).describe().to_string())
