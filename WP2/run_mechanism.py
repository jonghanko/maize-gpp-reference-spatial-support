"""WP2: cell-level inputs, mixing curves, alternative baseline refits and response curves.

Run on WS3: python run_mechanism.py --wp1b ../WP1b --sources ../WP1a/ref/sources --out run01
The archive under /data is only read.
"""
import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ARCH = Path("../archive")
PILOT, EARLY = ARCH / "matched_support_pilot_v0_1/spatial_experiment", ARCH / "early_mead_v0_1/optical_inputs"
WS = [round(0.1 * i, 1) for i in range(11)]
GRID = np.round(np.arange(0.20, 0.951, 0.05), 2)
SEEDS = range(1000, 1020)
BANDS = ["sur_refl_b01", "sur_refl_b02", "sur_refl_b04", "sur_refl_b06", "sur_refl_b07"]


def qa(word):
    word = np.asarray(word, dtype=np.int64)
    return ((word != 65535) & ~np.isin(word & 3, [1, 2]) & (((word >> 2) & 1) == 0) & (((word >> 8) & 3) < 1)
            & (((word >> 10) & 1) == 0) & (((word >> 12) & 1) == 0) & (((word >> 15) & 1) == 0))


def scale(dn):
    raw = np.asarray(dn, dtype=float)
    out = np.where((raw != -28672) & (raw >= -100) & (raw <= 16000), raw * 0.0001, np.nan)
    return np.where(out > 1, np.nan, np.where(out < 0, 0, out))


def interpolate(anchors, values, dates):
    ok = np.isfinite(values)
    anchors, values = pd.DatetimeIndex(anchors)[ok], np.asarray(values)[ok]
    out = np.full(len(dates), np.nan)
    for i, d in enumerate(dates):
        j = anchors.searchsorted(d, side="right") - 1
        if j >= 0 and d == anchors[j]:
            out[i] = values[j]
        elif j >= 0 and j + 1 < len(anchors) and (anchors[j + 1] - anchors[j]).days <= 24:
            r = (d - anchors[j]).days / (anchors[j + 1] - anchors[j]).days
            out[i] = (1 - r) * values[j] + r * values[j + 1]
    return out


def ndvi(w, red, nir):
    r, n = float(w @ red), float(w @ nir)
    return (n - r) / (n + r)


def build_inputs():
    """Scene table and daily NDVI for B, C, B10, tower cell (T), other cell (N) and Ne3 mixtures."""
    sites = []
    for s in json.loads((PILOT / "weights.json").read_text())["sites"]:
        sites.append((s, s["window"], json.loads((PILOT / "acquisition_manifest.json").read_text())["scenes"], True))
    cfg = json.loads((EARLY / "FROZEN_OPTICAL_PROTOCOL.json").read_text())
    for s in cfg["sites"]:
        sites.append((s, cfg["year_union_windows"][str(s["year"])],
                      json.loads((EARLY / "ACQUISITION_RECEIPT.json").read_text())["scenes"], False))
    scenes, daily = [], []
    for s, win, acq, pilot in sites:
        rows = []
        for it in sorted((a for a in acq if a["year"] == s["year"] and (not pilot or a["site_id"] == s["site_id"])),
                         key=lambda a: a["anchor"]):
            px = s["maps"][pd.Timestamp(it["anchor"]).month - 1]["pixels"]
            with np.load(it["path"], allow_pickle=False) as z:
                refl = {b: scale(z[b]) for b in BANDS}
                good = qa(z["sur_refl_state_500m"])
            for v in refl.values():
                good &= np.isfinite(v)
            rr = np.array([p["row"] - win["row_off"] for p in px])
            cc = np.array([p["col"] - win["col_off"] for p in px])
            m = np.array([p["conditional_core_weight"] for p in px])
            m = m / m.sum()
            pr, pc = s["geometry"]["row"] - win["row_off"], s["geometry"]["column"] - win["col_off"]
            row = {"season": f"{s['site_id']}-{s['year']}", "anchor": it["anchor"], "n_cells": len(px),
                   "usable": bool(good[pr, pc] and good[rr, cc].all())}
            if row["usable"]:
                red, nir = refl["sur_refl_b01"][rr, cc], refl["sur_refl_b02"][rr, cc]
                big = m >= 0.10
                row.update(B=(nir.mean() - red.mean()) / (nir.mean() + red.mean()), C=ndvi(m, red, nir),
                           B10=ndvi(big / big.sum(), red, nir), n_cells_10=int(big.sum()))
                if s["site_id"] == "US-Ne3":
                    ids = [(p["row"], p["col"]) for p in px]
                    t, n = ids.index((2116, 1779)), ids.index((2117, 1779))
                    row.update(T=ndvi(np.eye(len(m))[t], red, nir), N=ndvi(np.eye(len(m))[n], red, nir), w_other=m[n],
                               red_T=red[t], nir_T=nir[t], red_N=red[n], nir_N=nir[n])
                    for w in WS:
                        row[f"w{w}"] = ndvi((1 - w) * np.eye(len(m))[t] + w * np.eye(len(m))[n], red, nir)
            rows.append(row)
        c = pd.DataFrame(rows)
        dates = pd.date_range(f"{s['year']}-01-01", f"{s['year']}-12-31")
        f = pd.DataFrame({"season": c.season.iloc[0], "date": dates})
        for k in [k for k in c.columns if k in ("B", "C", "B10", "T", "N") or k.startswith("w0") or k == "w1.0"]:
            f[k] = interpolate(pd.to_datetime(c.anchor), c[k].to_numpy(float), dates)
        scenes.append(c)
        daily.append(f)
    return pd.concat(scenes, ignore_index=True), pd.concat(daily, ignore_index=True)


def variant(base, daily, col, only=None):
    """Pooled cohort with NDVI replaced by one daily input column."""
    key = pd.MultiIndex.from_arrays([base.season, pd.to_datetime(base.date)])
    v = daily.set_index(["season", "date"])[col].reindex(key).to_numpy()
    x = base.copy()
    x["NDVI_modis"] = v
    return x if only is None else x[x.season.isin(only)]


def job(task):
    kind, design, test, train, arm, ref, seed = task
    L = G["L"]
    src = L.pooled(G["sources"], "B", ref)
    tr = variant(src, G["daily"], arm)
    tr = tr[tr.season.isin(train)]
    est = L.estimator("rf2000", seed).fit(tr[L.FEATURES], tr[L.TARGET].to_numpy(float))
    out = []
    for col in (["B10"] if kind == "b10" else [f"w{w}" for w in WS]):
        te = variant(src, G["daily"], col, test)
        assert np.isfinite(te.NDVI_modis).all()
        out.append(pd.DataFrame({"kind": kind, "design": design, "train": arm, "test": col, "ref": ref, "seed": seed,
                                 "season": te.season, "record_id": te.record_id, "y_true": te[L.TARGET].to_numpy(float),
                                 "y_pred": est.predict(te[L.FEATURES])}))
    resp = None
    if kind == "mix" and design == "loso" and seed < 1005:
        te = src[src.season.isin(test)]
        resp = []
        for g in GRID:
            q = te[L.FEATURES].copy()
            q["NDVI_modis"] = g
            resp.append((test[0], arm, ref, seed, g, float(est.predict(q).mean())))
    return pd.concat(out, ignore_index=True), resp


G = {}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--wp1b", required=True)
    p.add_argument("--sources", required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--workers", type=int, default=60)
    a = p.parse_args()
    sys.path.insert(0, a.wp1b)
    import run_loso as L
    a.out.mkdir(parents=True, exist_ok=False)
    scenes, daily = build_inputs()
    G.update(L=L, sources=a.sources, daily=daily)
    worst = 0.0
    for arm in "BC":
        for ref in L.REFS:
            x = L.pooled(a.sources, arm, ref)
            worst = max(worst, float(np.abs(variant(x, daily, arm).NDVI_modis - x.NDVI_modis).max()))
    print("max rebuilt NDVI difference", worst, flush=True)
    assert worst < 1e-9
    scenes.to_csv(a.out / "scenes.csv", index=False)
    daily.to_parquet(a.out / "daily_inputs.parquet", index=False)

    tasks = []
    for design, _, test, train in L.folds():
        if design == "delete1":
            continue
        for ref in L.REFS:
            for s in SEEDS:
                tasks.append(("b10", design, test, train, "B10", ref, s))
                ne3 = [k for k in test if k.startswith("US-Ne3")]
                if ne3:
                    tasks += [("mix", design, ne3, train, arm, ref, s) for arm in "BC"]
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        res = list(pool.map(job, tasks, chunksize=1))
    pd.concat([r[0] for r in res], ignore_index=True).to_parquet(a.out / "predictions_wp2.parquet", index=False)
    pd.DataFrame([x for r in res if r[1] for x in r[1]],
                 columns=["season", "train", "ref", "seed", "ndvi", "mean_pred"]).to_csv(a.out / "response.csv", index=False)
    (a.out / "RUN_RECEIPT.json").write_text(json.dumps({"fits": len(tasks), "seconds": round(time.time() - t0, 1),
                                                       "max_rebuilt_ndvi_difference": worst}, indent=2))
    print("fits", len(tasks), "seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
