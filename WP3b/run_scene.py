"""WP3b refits. python run_scene.py ../WP1b ../WP2 ../WP1a/ref/sources shares.csv.gz run01"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, "../WP3a")
import run_position as P

import numpy as np
import pandas as pd

L, M, OUT, SEEDS = P.L, P.M, Path(sys.argv[5]), range(1000, 1003)


def inputs(sc, sh, base):
    daily, lost, out = {a: {} for a in P.ARMS}, 0.0, 0
    by = {k: q for k, q in sh.groupby(["season", "anchor"])}
    for name, s in sc.items():
        vals = {a: [] for a in P.ARMS}
        for anchor, red, nir, good in s["rows"]:
            m = by[name, str(anchor.date())]
            i, j, w = m.grow.to_numpy() - s["r0"], m.gcol.to_numpy() - s["c0"], m.share.to_numpy()
            k = (i >= 0) & (j >= 0) & (i < red.shape[0]) & (j < red.shape[1])
            lost = max(lost, float(w[~k].sum()))
            if w[~k].sum() > 0.10:
                out += 1
                for a in P.ARMS:
                    vals[a].append(np.nan)
                continue
            i, j, w = i[k], j[k], w[k] / w[k].sum()
            ok, big = good[s["tower"]] and good[i, j].all(), w >= 0.10
            for a, v in (("B", np.full(len(w), 1 / len(w))), ("B10", big / big.sum()), ("C", w)):
                vals[a].append(M.ndvi(v, red[i, j], nir[i, j]) if ok else np.nan)
        dates = pd.date_range(f"{name[-4:]}-01-01", f"{name[-4:]}-12-31")
        for a in P.ARMS:
            for d, v in zip(dates, M.interpolate([r[0] for r in s["rows"]], np.array(vals[a]), dates)):
                daily[a][name, d] = v
    key = list(zip(base.season, pd.to_datetime(base.date)))
    return np.array([[daily[a][k] for k in key] for a in P.ARMS]), lost, out


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=False)
    sh, plan = pd.read_csv(sys.argv[4]), pd.read_csv("plan.csv")
    base, sc = L.pooled(P.SRC, "B", "VUT_REF"), P.scenes()
    X, meta = [], []
    for c, q in sh.groupby("config"):
        x, lost, out = inputs(sc, q, base)
        X.append(x); meta.append((c, lost, out, int(np.isfinite(x).all(axis=0).sum())))
    m = plan.merge(pd.DataFrame(meta, columns=["config", "max_share_outside", "scenes_outside", "days"]), on="config")
    assert len(m) == len(plan) == len(X)
    m.to_csv(OUT / "configs.csv", index=False)
    old = pd.read_parquet(Path(sys.argv[2]) / "run01/daily_inputs.parquet").set_index(["season", "date"])
    key = pd.MultiIndex.from_arrays([base.season, pd.to_datetime(base.date)])
    d0 = max(np.abs(X[0][i] - old[a].reindex(key).to_numpy()).max() for i, a in enumerate(P.ARMS))
    print("published position: max input difference", d0, flush=True)
    print(m.groupby("kind")[["max_share_outside", "scenes_outside", "days"]].agg(["min", "median", "max"]).to_string(), flush=True)
    assert d0 < 1e-6
    P.G["X"] = X
    np.save(OUT / "inputs.npy", np.array(X))
    S = sorted(L.EXPECTED)
    folds = [("none", s) for s in S] + [(P.DROP, s) for s in S if s != P.DROP]
    tasks = [(c, a, f, ref, s) for c in range(len(X)) for a in range(3) for f in folds for ref in L.REFS for s in SEEDS]
    t0, rows = time.time(), []
    with ProcessPoolExecutor(64) as ex:
        for n, r in enumerate(ex.map(P.job, tasks, chunksize=4), 1):
            rows.append(r)
            if n % 4000 == 0:
                print(n, "/", len(tasks), round(time.time() - t0), "s", flush=True)
    pd.DataFrame(rows, columns=["config", "arm", "deleted", "ref", "seed", "season", "rmse", "days"]).to_parquet(OUT / "scores.parquet", index=False)
    print("done", len(tasks), "fits", round(time.time() - t0), "s")
