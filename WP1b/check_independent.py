"""Independent recheck of WP1b: RMSEs by numpy bincount, bootstrap by brute-force enumeration (7^7).

Shares no code with analyse_loso.py. Usage: python check_independent.py <run dir> <results dir>
"""
import sys
import numpy as np
import pandas as pd

run, res = sys.argv[1], sys.argv[2]
ref_table = pd.read_csv(f"{res}/site_season_by_seed.csv")
crit = pd.read_csv(f"{res}/criteria.csv").set_index(["ref", "contrast"])
dele = pd.read_csv(f"{res}/delete_one.csv").set_index(["group", "ref", "deleted"])
keys = ["design", "deleted", "ref", "season", "seed"]
idx = np.stack(np.meshgrid(*[np.arange(7)] * 7, indexing="ij"), -1).reshape(-1, 7)
worst_rmse = worst_boot = worst_del = 0.0
for group in ("ridge", "hgb", "rf200", "rf2000"):
    p = pd.read_parquet(f"{run}/predictions_{group}.parquet")
    # Each case is scored exactly once per design/deleted/ref/arm/test/seed.
    assert not p.duplicated(["design", "deleted", "ref", "train", "test", "seed", "record_id"]).any()
    code, uniq = pd.factorize(pd.MultiIndex.from_frame(p[keys + ["train", "test"]]))
    err = p.y_pred.to_numpy() - p.y_true.to_numpy()
    rmse = np.sqrt(np.bincount(code, err * err) / np.bincount(code))
    t = pd.Series(rmse, index=pd.MultiIndex.from_tuples(uniq, names=keys + ["train", "test"])).unstack(["train", "test"])
    t.columns = ["".join(c) for c in t.columns]
    m = ref_table[ref_table.group == group].set_index(keys)
    assert len(m) == len(t)
    worst_rmse = max(worst_rmse, (t[["BB", "BC", "CB", "CC"]] - m[["BB", "BC", "CB", "CC"]]).abs().to_numpy().max())
    pipe = t.CC - t.BB
    if group != "rf200":
        d = pipe.groupby(["design", "deleted", "ref", "season"]).mean().groupby(["design", "deleted", "ref"]).mean()
        for (g, r, k), row in dele.iterrows():
            if g == group:
                worst_del = max(worst_del, abs(d["delete1", k, r] - row.refit_without), abs(d["loso", "none", r] - row.full))
    if group == "rf2000":
        for r in ("VUT_REF", "CUT_REF"):
            q = t.loc["loso", "none", r].groupby("season").mean()
            for name, v in (("pipeline", q.CC - q.BB), ("training|testB", q.CB - q.BB), ("training|testC", q.CC - q.BC),
                            ("test|trainB", q.BC - q.BB), ("test|trainC", q.CC - q.CB), ("interaction", q.CC - q.CB - q.BC + q.BB)):
                b = np.sort(v.to_numpy()[idx].mean(1))
                lo, hi = b[int(np.ceil(0.025 * len(b))) - 1], b[int(np.ceil(0.975 * len(b))) - 1]
                worst_boot = max(worst_boot, abs(lo - crit.loc[(r, name), "boot_lo"]), abs(hi - crit.loc[(r, name), "boot_hi"]))
print("max RMSE difference", worst_rmse)
print("max bootstrap limit difference", worst_boot)
print("max delete-one difference", worst_del)
