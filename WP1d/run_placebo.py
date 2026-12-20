"""WP1d: placebo weights. Run on WS3; the archive under /data is only read.

python run_placebo.py --wp1b ../WP1b --wp2 ../WP2 --sources ../WP1a/ref/sources --out run01
"""
import argparse
import itertools
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

SEEDS = range(1000, 1005)
G = {}


def load_scenes(M):
    """Per site-season: usable scenes with red/NIR reflectance, core weights and cell ids."""
    pilot = json.loads((M.PILOT / "weights.json").read_text())["sites"]
    acq1 = json.loads((M.PILOT / "acquisition_manifest.json").read_text())["scenes"]
    cfg = json.loads((M.EARLY / "FROZEN_OPTICAL_PROTOCOL.json").read_text())
    acq2 = json.loads((M.EARLY / "ACQUISITION_RECEIPT.json").read_text())["scenes"]
    src = [(s, s["window"], [a for a in acq1 if a["site_id"] == s["site_id"] and a["year"] == s["year"]]) for s in pilot]
    src += [(s, cfg["year_union_windows"][str(s["year"])], [a for a in acq2 if a["year"] == s["year"]]) for s in cfg["sites"]]
    out, weights = {}, {}
    for s, win, acq in src:
        name = f"{s['site_id']}-{s['year']}"
        weights[name] = {m["month"]: [p["conditional_core_weight"] for p in m["pixels"]] for m in s["maps"]}
        rows = []
        for it in sorted(acq, key=lambda a: a["anchor"]):
            month = pd.Timestamp(it["anchor"]).month
            px = s["maps"][month - 1]["pixels"]
            with np.load(it["path"], allow_pickle=False) as z:
                refl = {b: M.scale(z[b]) for b in M.BANDS}
                good = M.qa(z["sur_refl_state_500m"])
            for v in refl.values():
                good &= np.isfinite(v)
            rr = np.array([p["row"] - win["row_off"] for p in px])
            cc = np.array([p["col"] - win["col_off"] for p in px])
            ok = good[s["geometry"]["row"] - win["row_off"], s["geometry"]["column"] - win["col_off"]] and good[rr, cc].all()
            w = np.array([p["conditional_core_weight"] for p in px])
            rows.append(dict(anchor=pd.Timestamp(it["anchor"]), month=month, ok=bool(ok), w=w / w.sum(),
                             ids=[(p["row"], p["col"]) for p in px], red=refl["sur_refl_b01"][rr, cc],
                             nir=refl["sur_refl_b02"][rr, cc]))
        out[name] = rows
    return out, weights


def weights_for(arm, name, s):
    """Weights for one scene under one arm specification (kind, data)."""
    kind, data = arm
    w, n = s["w"], len(s["w"])
    if kind == "B":
        return np.full(n, 1 / n)
    if kind == "C":
        return w
    if kind in ("B5", "B10"):
        k = w >= (0.05 if kind == "B5" else 0.10)
        return k / k.sum()
    if kind == "MAX":
        return np.eye(n)[int(np.argmax(w))]
    if kind == "dirichlet":
        g = np.array([data[name][c] for c in s["ids"]])
        return g / g.sum()
    k = w >= 0.10                      # C10 and its flips
    v = np.where(k, w, 0)
    v = v / v.sum()
    if kind != "C10" and name.startswith("US-Ne1") and data[name][s["month"]]:
        i = np.flatnonzero(k)
        assert len(i) == 2
        v[i] = v[i[::-1]]
    return v


def arm_input(M, arm, scenes, base):
    """NDVI for the 1079 pooled rows."""
    daily = {}
    for name, rows in scenes.items():
        vals = np.array([M.ndvi(weights_for(arm, name, s), s["red"], s["nir"]) if s["ok"] else np.nan for s in rows])
        dates = pd.date_range(f"{name[-4:]}-01-01", f"{name[-4:]}-12-31")
        daily[name] = dict(zip(dates, M.interpolate([s["anchor"] for s in rows], vals, dates)))
    x = np.array([daily[s][d] for s, d in zip(base.season, pd.to_datetime(base.date))])
    assert np.isfinite(x).all()
    return x


def job(task):
    i, (design, test, train), ref, seed = task
    L = G["L"]
    x = L.pooled(G["sources"], "B", ref).copy()
    x["NDVI_modis"] = G["inputs"][i]
    tr = x[x.season.isin(train)]
    est = L.estimator("rf2000", seed).fit(tr[L.FEATURES], tr[L.TARGET].to_numpy(float))
    out = []
    for s in test:
        te = x[x.season == s]
        e = est.predict(te[L.FEATURES]) - te[L.TARGET].to_numpy(float)
        out.append((i, design, ref, seed, s, float(np.sqrt(np.mean(e ** 2))), float(e.mean())))
    return out


def main():
    p = argparse.ArgumentParser()
    for k in ("wp1b", "wp2", "sources"):
        p.add_argument("--" + k, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--workers", type=int, default=64)
    a = p.parse_args()
    sys.path[:0] = [a.wp1b, a.wp2]
    import run_loso as L
    import run_mechanism as M
    a.out.mkdir(parents=True, exist_ok=False)
    scenes, weights = load_scenes(M)

    # Threshold check: which thresholds give the same cell set as 10%?
    allw = np.sort([v for s in weights.values() for m in s.values() for v in m])
    gap = {"largest_weight_below_10pct": float(allw[allw < 0.10].max()), "smallest_weight_from_10pct": float(allw[allw >= 0.10].min())}
    print("threshold gap", gap, flush=True)

    rng = np.random.default_rng(20261221)
    ne1 = [s for s in sorted(scenes) if s.startswith("US-Ne1")]
    arms = [(k, k, None) for k in ("B", "C", "B10", "C10", "B5", "MAX")]
    for j, pat in enumerate(itertools.product((0, 1), repeat=4)):
        arms.append(("flip_year", "".join(map(str, pat)), {s: {m: f for m in range(1, 13)} for s, f in zip(ne1, pat)}))
    for j in range(99):
        arms.append(("flip_month", str(j), {s: dict(zip(range(1, 13), rng.integers(0, 2, 12).tolist())) for s in ne1}))
    cells = {s: sorted({c for r in rows for c in r["ids"]}) for s, rows in sorted(scenes.items())}
    for j in range(99):
        arms.append(("dirichlet", str(j), {s: dict(zip(c, rng.exponential(size=len(c)))) for s, c in cells.items()}))

    base = L.pooled(a.sources, "B", "VUT_REF")
    for ref in L.REFS:
        assert L.pooled(a.sources, "B", ref).record_id.equals(base.record_id)
    inputs = [arm_input(M, (k, d), scenes, base) for k, _, d in arms]
    for i, arm in enumerate("BC"):
        assert np.abs(inputs[i] - L.pooled(a.sources, arm, "VUT_REF").NDVI_modis.to_numpy()).max() < 1e-9
    G.update(L=L, sources=a.sources, inputs=inputs)
    np.save(a.out / "inputs.npy", np.array(inputs))
    ref10 = inputs[2]
    meta = pd.DataFrame([dict(arm=i, kind=k, label=l, mean_abs_diff_from_B10=float(np.abs(x - ref10).mean()))
                         for i, ((k, l, _), x) in enumerate(zip(arms, inputs))])
    meta.to_csv(a.out / "arms.csv", index=False)

    # LOYO folds with a single test season equal LOSO folds, so only 2011 and 2013 are fitted again.
    folds = [(d, te, tr) for d, _, te, tr in L.folds() if d == "loso" or (d == "loyo" and len(te) > 1)]
    assert len(folds) == 9
    t0, rows = time.time(), []
    tasks = [(i, f, ref, s) for i in range(len(arms)) for f in folds for ref in L.REFS for s in SEEDS]
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for n, r in enumerate(pool.map(job, tasks, chunksize=4), 1):
            rows += r
            if n % 2000 == 0:
                print(n, "/", len(tasks), round(time.time() - t0), "s", flush=True)
    d = pd.DataFrame(rows, columns=["arm", "design", "ref", "seed", "season", "rmse", "bias"])
    single = d[(d.design == "loso") & d.season.isin(["US-Ne1-2010", "US-Ne1-2012", "US-Ro1-2015"])].assign(design="loyo")
    d = pd.concat([d, single], ignore_index=True)
    assert len(d) == len(arms) * 2 * 2 * 5 * 7
    d.to_parquet(a.out / "season_scores.parquet", index=False)
    (a.out / "RUN_RECEIPT.json").write_text(json.dumps({"fits": len(tasks), "arms": len(arms),
                                                       "seconds": round(time.time() - t0, 1), **gap}, indent=2))
    print("done", len(tasks), "fits", round(time.time() - t0), "s")


if __name__ == "__main__":
    main()
