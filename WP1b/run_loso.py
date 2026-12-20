"""WP1b: pooled seven-site-season refits (LOSO, LOYO, delete-one).

Usage: python run_loso.py --sources <crossprediction/sources> --wp1a <WP1a run dir> --out <new dir> --workers 60
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
import argparse
import json
import platform
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import sklearn
from sklearn.ensemble import HistGradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

FEATURES = ["NDVI_modis", "EA_kPa_agera5", "WS_ms_agera5", "P_mm_agera5",
            "TA_max_C_agera5", "TA_min_C_agera5", "SW_IN_MJ_m2_d_agera5", "VPD_kPa_agera5"]
TARGET = "gpp_gC_m2_d"
ARMS = {"B": "B_uniform_pixels", "C": "C_core_weighted"}
REFS = ["VUT_REF", "CUT_REF"]
PRINCIPAL = "manuscript_integration_v0_1/factorial_experiment/plan01"
HINDCAST = "early_mead_v0_1/plan01"
EXPECTED = {"US-Ne1-2010": 128, "US-Ne1-2011": 148, "US-Ne1-2012": 156, "US-Ne1-2013": 167,
            "US-Ne3-2011": 161, "US-Ne3-2013": 157, "US-Ro1-2015": 162}
_CACHE = {}


def pooled(src, arm, ref):
    if (arm, ref) not in _CACHE:
        cols = ["record_id", "site_id", "date", "harvest_year", TARGET] + FEATURES
        p, h = (pd.read_parquet(Path(src) / d / f"{ARMS[arm]}__{ref}_snapshot.parquet")[cols]
                for d in (PRINCIPAL, HINDCAST))
        both = p.merge(h, on="record_id", suffixes=("", "_h"))
        assert len(both) == 480
        for c in [TARGET] + FEATURES:
            assert np.array_equal(both[c].to_numpy(), both[c + "_h"].to_numpy())
        x = pd.concat([p, h[~h.record_id.isin(p.record_id)]], ignore_index=True)
        x["season"] = x.site_id.astype(str) + "-" + x.harvest_year.astype(int).astype(str)
        assert x.record_id.is_unique and x.season.value_counts().to_dict() == EXPECTED
        assert np.isfinite(x[FEATURES + [TARGET]].to_numpy(float)).all()
        _CACHE[arm, ref] = x
    return _CACHE[arm, ref]


def folds():
    s = sorted(EXPECTED)
    out = [("loso", "none", [t], [k for k in s if k != t]) for t in s]
    for y in sorted({k[-4:] for k in s}):
        out.append(("loyo", "none", [k for k in s if k[-4:] == y], [k for k in s if k[-4:] != y]))
    out += [("delete1", d, [t], [k for k in s if k not in (t, d)]) for d in s for t in s if t != d]
    return out


def estimator(group, seed):
    if group == "hgb":
        return HistGradientBoostingRegressor(max_iter=200, learning_rate=0.05, max_leaf_nodes=15,
                                             min_samples_leaf=20, l2_regularization=1.0,
                                             early_stopping=False, random_state=seed)
    if group == "ridge":
        return make_pipeline(StandardScaler(), Ridge(alpha=10.0, fit_intercept=True))
    return RandomForestRegressor(n_estimators=2000 if group == "rf2000" else 200, min_samples_leaf=5,
                                 max_features=1.0, bootstrap=True, random_state=seed, n_jobs=1)


def fit(task):
    src, (design, deleted, test, train), arm, ref, group, seed = task
    x, b, c = pooled(src, arm, ref), pooled(src, "B", ref), pooled(src, "C", ref)
    assert not set(test) & set(train)
    assert x.record_id.equals(b.record_id) and x.record_id.equals(c.record_id)
    assert np.array_equal(b[FEATURES[1:] + [TARGET]].to_numpy(), c[FEATURES[1:] + [TARGET]].to_numpy())
    tr, m = x[x.season.isin(train)], b.season.isin(test)
    est = estimator(group, seed).fit(tr[FEATURES], tr[TARGET].to_numpy(float))
    return pd.concat([pd.DataFrame({
        "group": group, "seed": seed, "design": design, "deleted": deleted, "ref": ref, "train": arm,
        "test": a, "season": te.season.to_numpy(), "record_id": te.record_id.to_numpy(),
        "date": pd.to_datetime(te.date).dt.strftime("%Y-%m-%d").to_numpy(),
        "y_true": te[TARGET].to_numpy(float), "y_pred": est.predict(te[FEATURES])})
        for a, te in (("B", b[m]), ("C", c[m]))], ignore_index=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--sources", required=True)
    p.add_argument("--wp1a", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--workers", type=int, default=60)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    allf, loso = folds(), [f for f in folds() if f[0] == "loso"]
    assert len(allf) == 54
    princ = ["US-Ne1-2012", "US-Ne1-2013", "US-Ne3-2013", "US-Ro1-2015"]
    orig = [("repro", "none", [k for k in princ if k[-4:] == y], [k for k in princ if k[-4:] != y])
            for y in ("2012", "2013", "2015")]
    plan = {"repro": (orig, [42]), "ridge": (allf, [42]), "hgb": (allf, [42]),
            "rf200": (loso, range(100)), "rf2000": (allf, range(1000, 1020))}
    receipt = {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__,
               "sklearn": sklearn.__version__, "groups": {}}
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for group, (fs, seeds) in plan.items():
            t0 = time.time()
            tasks = [(a.sources, f, arm, ref, group, s) for s in seeds for f in fs for arm in ARMS for ref in REFS]
            out = pd.concat(pool.map(fit, tasks, chunksize=1), ignore_index=True)
            out.to_parquet(a.out / f"predictions_{group}.parquet", index=False)
            receipt["groups"][group] = {"fits": len(tasks), "rows": len(out), "seconds": round(time.time() - t0, 1)}
            print(group, receipt["groups"][group], flush=True)
            if group == "repro":
                old = pd.read_parquet(a.wp1a / "predictions_rf200.parquet")
                old = old[old.seed.eq(42) & old.cohort.eq("principal")]
                k = ["ref", "train", "test", "record_id"]
                j = out.merge(old, on=k, suffixes=("", "_old"), validate="one_to_one")
                assert len(j) == len(out) == len(old)
                receipt["repro_max_abs_prediction_difference"] = d = float((j.y_pred - j.y_pred_old).abs().max())
                print("repro max difference", d, flush=True)
                assert d < 1e-9
    (a.out / "RUN_RECEIPT.json").write_text(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
