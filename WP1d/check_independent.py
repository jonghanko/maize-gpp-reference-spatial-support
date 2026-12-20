"""Independent WP1d recheck: refit a few arms from the saved inputs, recompute p values, test other thresholds."""
import itertools
import sys
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor

sys.path[:0] = ["../WP1b", "../WP2"]
import run_loso as L
import run_mechanism as M
import run_placebo as P

SRC = "../WP1a/ref/sources"
arms = pd.read_csv("run01/arms.csv", dtype={"label": str})
inp = np.load("run01/inputs.npy")
sc = pd.read_parquet("run01/season_scores.parquet")

# 1. Direct refits (sklearn called here, 2000 trees) for six arms, one season each
rng = np.random.default_rng(1)
pick = [3, 5] + [int(arms.index[(arms.kind == k) & (arms.label == l)][0]) for k, l in
                 (("flip_year", "1111"), ("flip_month", "17"), ("dirichlet", "5"), ("dirichlet", "80"))]
worst = 0.0
for i in pick:
    ref, seed, s = rng.choice(L.REFS), int(rng.integers(1000, 1005)), rng.choice(sorted(L.EXPECTED))
    x = L.pooled(SRC, "C", ref)
    X = np.column_stack([inp[i], x[L.FEATURES[1:]].to_numpy()])
    y, te = x[L.TARGET].to_numpy(float), (x.season == s).to_numpy()
    f = RandomForestRegressor(n_estimators=2000, min_samples_leaf=5, max_features=1.0, random_state=seed, n_jobs=16).fit(X[~te], y[~te])
    r = np.sqrt(np.mean((f.predict(X[te]) - y[te]) ** 2))
    q = sc[(sc.arm == i) & (sc.design == "loso") & (sc.ref == ref) & (sc.seed == seed) & (sc.season == s)].rmse.iloc[0]
    worst = max(worst, abs(r - q))
print("max refit difference", worst)

# 2. p values recomputed from raw scores
g = sc.groupby(["arm", "design", "ref"]).rmse.mean().unstack(["design", "ref"])
t = pd.read_csv("results01/placebo_tests.csv")
w = 0.0
for _, r in t.iterrows():
    v = g[(r.design, r.ref)]
    pl = v[arms.index[(arms.kind == r.placebo) & (arms.label != "0000")]]
    w = max(w, abs((1 + (pl <= v[arms.index[arms.kind == r.real][0]]).sum()) / (len(pl) + 1) - r.p))
print("max p difference", w)

# 3. Flip inputs: 0000 equals C10; same size of weighting
a = {(k, l): i for i, k, l in zip(arms.arm, arms.kind, arms.label)}
print("flip_year 0000 = C10:", np.array_equal(inp[a["flip_year", "0000"]], inp[a["C10", "C10"]]))

# 4. Would another threshold change the uniform baseline on the 1079 cases?
scenes, _ = P.load_scenes(M)
base = L.pooled(SRC, "B", "VUT_REF")
orig = P.weights_for
for th in (0.05, 0.0952, 0.10, 0.15, 0.20, 0.25, 0.30):
    P.weights_for = lambda arm, n, s, th=th: (s["w"] >= th) / (s["w"] >= th).sum()
    x = P.arm_input(M, ("x", None), scenes, base)
    k = np.abs(x - inp[2]) > 1e-12
    print("threshold", th, "cases that differ from B10:", int(k.sum()), base.season[k].value_counts().to_dict(), "max", float(np.abs(x - inp[2]).max()))
