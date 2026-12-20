"""WP3a refits with shifted footprints. python run_position.py ../WP1b ../WP2 ../WP1a/ref/sources shares.csv.gz run01"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path[:0] = sys.argv[1:3]
import run_loso as L
import run_mechanism as M

SRC, OUT = sys.argv[3], Path(sys.argv[5])
ARMS, SEEDS, DROP = ("B", "B10", "C"), range(1000, 1005), "US-Ne3-2013"
G = {}


def scenes():
    pilot = json.loads((M.PILOT / "weights.json").read_text())["sites"]
    a1 = json.loads((M.PILOT / "acquisition_manifest.json").read_text())["scenes"]
    cfg = json.loads((M.EARLY / "FROZEN_OPTICAL_PROTOCOL.json").read_text())
    a2 = json.loads((M.EARLY / "ACQUISITION_RECEIPT.json").read_text())["scenes"]
    src = [(s, s["window"], [a for a in a1 if (a["site_id"], a["year"]) == (s["site_id"], s["year"])]) for s in pilot]
    src += [(s, cfg["year_union_windows"][str(s["year"])], [a for a in a2 if a["year"] == s["year"]]) for s in cfg["sites"]]
    out = {}
    for s, win, acq in src:
        g, rows = s["geometry"], []
        for it in sorted(acq, key=lambda a: a["anchor"]):
            with np.load(it["path"], allow_pickle=False) as z:
                refl = {b: M.scale(z[b]) for b in M.BANDS}
                good = M.qa(z["sur_refl_state_500m"])
            for v in refl.values():
                good &= np.isfinite(v)
            rows.append((pd.Timestamp(it["anchor"]), refl["sur_refl_b01"], refl["sur_refl_b02"], good))
        out[f"{s['site_id']}-{s['year']}"] = dict(r0=win["row_off"] + g["tile_v"] * 2400, c0=win["col_off"] + g["tile_h"] * 2400,
            tower=(g["row"] - win["row_off"], g["column"] - win["col_off"]), rows=rows)
    return out


def inputs(sc, sh, base):
    """NDVI per arm for the pooled rows under one configuration."""
    daily, lost = {a: {} for a in ARMS}, 0.0
    for name, s in sc.items():
        vals, q = {a: [] for a in ARMS}, sh[sh.season == name]
        for anchor, red, nir, good in s["rows"]:
            m = q[q.month == anchor.month]
            i, j, w = m.grow.to_numpy() - s["r0"], m.gcol.to_numpy() - s["c0"], m.share.to_numpy()
            k = (i >= 0) & (j >= 0) & (i < red.shape[0]) & (j < red.shape[1])
            lost = max(lost, float(w[~k].sum()))
            i, j, w = i[k], j[k], w[k] / w[k].sum()
            ok = good[s["tower"]] and good[i, j].all()
            big = w >= 0.10
            for a, v in (("B", np.full(len(w), 1 / len(w))), ("B10", big / big.sum()), ("C", w)):
                vals[a].append(M.ndvi(v, red[i, j], nir[i, j]) if ok else np.nan)
        dates = pd.date_range(f"{name[-4:]}-01-01", f"{name[-4:]}-12-31")
        for a in ARMS:
            for d, v in zip(dates, M.interpolate([r[0] for r in s["rows"]], np.array(vals[a]), dates)):
                daily[a][name, d] = v
    key = list(zip(base.season, pd.to_datetime(base.date)))
    return np.array([[daily[a][k] for k in key] for a in ARMS]), lost


def job(task):
    c, a, (dele, test), ref, seed = task
    x = L.pooled(SRC, "B", ref).copy()
    x["NDVI_modis"] = G["X"][c][a]
    x = x[np.isfinite(G["X"][c]).all(axis=0)]
    tr, te = x[~x.season.isin([test, dele])], x[x.season == test]
    est = L.estimator("rf2000", seed).fit(tr[L.FEATURES], tr[L.TARGET].to_numpy(float))
    e = est.predict(te[L.FEATURES]) - te[L.TARGET].to_numpy(float)
    return c, ARMS[a], dele, ref, seed, test, float(np.sqrt(np.mean(e ** 2))), len(te)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=False)
    sh = pd.read_csv(sys.argv[4])
    base, sc = L.pooled(SRC, "B", "VUT_REF"), scenes()
    meta, X = [], []
    for c, q in sh.groupby("config"):
        x, lost = inputs(sc, q, base)
        X.append(x)
        fin = np.isfinite(x).all(axis=0)
        n3 = q[(q.season == DROP) & q.month.between(6, 9)]
        r = dict(config=c, kind=q.kind.iloc[0], max_share_outside=lost, days=int(fin.sum()))
        for s in ("US-Ne1", "US-Ne3", "US-Ro1"):
            r[f"dx_{s}"], r[f"dy_{s}"] = q[q.season.str.startswith(s)][["dx", "dy"]].iloc[0]
        r["ne3_2013_second_share_max"] = float(n3.groupby("month").share.agg(lambda v: np.sort(v)[-2] if len(v) > 1 else 0).max())
        r["ne3_2013_cells_mean"] = float(n3.groupby("month").size().mean())
        meta.append(r)
    pd.DataFrame(meta).to_csv(OUT / "configs.csv", index=False)
    old = pd.read_parquet(Path(sys.argv[2]) / "run01/daily_inputs.parquet").set_index(["season", "date"])
    key = pd.MultiIndex.from_arrays([base.season, pd.to_datetime(base.date)])
    d0 = max(np.abs(X[0][i] - old[a].reindex(key).to_numpy()).max() for i, a in enumerate(ARMS))
    print("configuration 0: max input difference", d0, "| fewest days", min(m["days"] for m in meta), "| max share outside", max(m["max_share_outside"] for m in meta), flush=True)
    assert d0 < 1e-6
    G["X"] = X
    np.save(OUT / "inputs.npy", np.array(X))
    S = sorted(L.EXPECTED)
    folds = [("none", s) for s in S] + [(DROP, s) for s in S if s != DROP]
    tasks = [(c, a, f, ref, s) for c in range(len(X)) for a in range(3) for f in folds for ref in L.REFS for s in SEEDS]
    t0, rows = time.time(), []
    with ProcessPoolExecutor(64) as ex:
        for n, r in enumerate(ex.map(job, tasks, chunksize=4), 1):
            rows.append(r)
            if n % 4000 == 0:
                print(n, "/", len(tasks), round(time.time() - t0), "s", flush=True)
    pd.DataFrame(rows, columns=["config", "arm", "deleted", "ref", "seed", "season", "rmse", "days"]).to_parquet(OUT / "scores.parquet", index=False)
    print("done", len(tasks), "fits", round(time.time() - t0), "s")
