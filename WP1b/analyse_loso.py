"""WP1b scoring and frozen criteria. Usage: python analyse_loso.py --run <dir> --out <dir>"""
import argparse
from itertools import combinations_with_replacement, product
from math import factorial
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

CELLS = ["BB", "BC", "CB", "CC"]
CON = ["training|testB", "training|testC", "test|trainB", "test|trainC", "interaction", "pipeline"]
KEY = ["group", "design", "deleted", "ref"]


def contrasts(d):
    d = d.copy()
    d[CON[0]], d[CON[1]] = d.CB - d.BB, d.CC - d.BC
    d[CON[2]], d[CON[3]] = d.BC - d.BB, d.CC - d.CB
    d[CON[4]], d[CON[5]] = d.CC - d.CB - d.BC + d.BB, d.CC - d.BB
    return d


def exact_bootstrap(x):
    """Exact percentile interval of the mean over all n^n resamples (as weighted multisets)."""
    x, n = np.asarray(x, float), len(x)
    m, w = [], []
    for c in combinations_with_replacement(range(n), n):
        k = np.bincount(c, minlength=n)
        m.append(k @ x / n)
        w.append(factorial(n) / np.prod([factorial(int(i)) for i in k]))
    o = np.argsort(m)
    m, cdf = np.array(m)[o], np.cumsum(np.array(w)[o]) / n ** n
    return m[np.searchsorted(cdf, 0.025)], m[np.searchsorted(cdf, 0.975)]


def year_bootstrap(s, reps=20000):
    """Resample harvest years; each draw brings all its site-seasons."""
    rng, g = np.random.default_rng(20261220), [v.to_numpy() for _, v in s.groupby(s.index.str[-4:])]
    tot, cnt = np.array([v.sum() for v in g]), np.array([len(v) for v in g])
    i = rng.integers(0, len(g), (reps, len(g)))
    return np.percentile(tot[i].sum(1) / cnt[i].sum(1), [2.5, 97.5])


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    parts = []
    for g in ("ridge", "hgb", "rf200", "rf2000"):
        d = pd.read_parquet(a.run / f"predictions_{g}.parquet")
        d["se"], d["cell"] = (d.y_pred - d.y_true) ** 2, d.train + d.test
        parts.append(np.sqrt(d.groupby(KEY + ["seed", "season", "cell"]).se.mean()).unstack("cell")[CELLS].reset_index())
    season = contrasts(pd.concat(parts, ignore_index=True))
    season.to_csv(a.out / "site_season_by_seed.csv", index=False)
    smean = season.groupby(KEY + ["season"])[CELLS + CON].mean().reset_index()
    smean.to_csv(a.out / "site_season_seed_mean.csv", index=False)
    macro = season.groupby(KEY + ["seed"])[CELLS + CON].mean().reset_index()
    macro.to_csv(a.out / "macro_by_seed.csv", index=False)
    agg = macro.groupby(KEY)[CELLS + CON].agg(["mean", "std"])
    agg.columns = [f"{x}_{y}" for x, y in agg.columns]
    agg.reset_index().to_csv(a.out / "macro_summary.csv", index=False)

    rows = []
    for ref, c in product(("VUT_REF", "CUT_REF"), CON):
        def get(group, design="loso"):
            return macro[macro.group.eq(group) & macro.design.eq(design) & macro.ref.eq(ref)][c]
        r2, big, yo = get("rf200"), get("rf2000"), get("rf2000", "loyo")
        s = smean[smean.group.eq("rf2000") & smean.design.eq("loso") & smean.ref.eq(ref)].set_index("season")[c]
        assert len(r2) == 100 and len(big) == 20 and len(yo) == 20 and len(s) == 7
        lo, hi = exact_bootstrap(s)
        ylo, yhi = year_bootstrap(s)
        tlo, thi = stats.t.interval(0.95, 6, s.mean(), s.std(ddof=1) / np.sqrt(7))
        flips = np.array(list(product((-1, 1), repeat=7))) @ s.to_numpy() / 7
        se = big.std(ddof=1) / np.sqrt(len(big))
        rows.append(dict(ref=ref, contrast=c, rf200_mean=r2.mean(), rf200_sd=r2.std(ddof=1), rf2000_mean=big.mean(),
                         rf2000_se=se, boot_lo=lo, boot_hi=hi, t_lo=tlo, t_hi=thi, year_lo=ylo, year_hi=yhi,
                         signflip_p=float(np.mean(np.abs(flips) >= abs(s.mean()) - 1e-12)),
                         n_neg=int((s < -1e-12).sum()), n_pos=int((s > 1e-12).sum()), loyo_mean=yo.mean(),
                         loyo_se=yo.std(ddof=1) / np.sqrt(20), hgb=get("hgb").iloc[0], ridge=get("ridge").iloc[0],
                         i=bool(abs(r2.mean()) >= 2 * r2.std(ddof=1)),
                         ii=bool(np.sign(big.mean()) == np.sign(r2.mean()) and abs(big.mean()) >= 2 * se),
                         iii=bool(lo > 0 or hi < 0)))
    crit = pd.DataFrame(rows)
    crit["signal_ref"] = crit.i & crit.ii & crit.iii
    crit["signal"] = crit.groupby("contrast").signal_ref.transform("all")
    crit.to_csv(a.out / "criteria.csv", index=False)

    dele = []
    for group, ref in product(("rf2000", "hgb", "ridge"), ("VUT_REF", "CUT_REF")):
        q = macro[macro.group.eq(group) & macro.ref.eq(ref)]
        full = q[q.design.eq("loso")].pipeline.mean()
        fs = smean[smean.group.eq(group) & smean.design.eq("loso") & smean.ref.eq(ref)].set_index("season").pipeline
        for k, g in q[q.design.eq("delete1")].groupby("deleted"):
            v = g.pipeline.mean()
            dele.append(dict(group=group, ref=ref, deleted=k, full=full, refit_without=v,
                             seed_se=g.pipeline.std(ddof=1) / np.sqrt(len(g)) if len(g) > 1 else np.nan,
                             average_without_no_refit=fs.drop(k).mean(),
                             dependent=bool(np.sign(v) != np.sign(full) or abs(v) <= abs(full) / 2),
                             **{c: g[c].mean() for c in CON[:5]}))
    dele = pd.DataFrame(dele)
    dele.to_csv(a.out / "delete_one.csv", index=False)

    pd.set_option("display.width", 260, "display.max_columns", 50, "display.max_rows", 200,
                  "display.float_format", "{:.4f}".format)
    print(crit.to_string(index=False))
    print(dele.to_string(index=False))
    print(smean[smean.group.eq("rf2000") & smean.design.isin(["loso", "loyo"])].drop(columns=["group", "deleted"]).to_string(index=False))
    print(smean[smean.group.isin(["hgb", "ridge"]) & smean.design.eq("loso")][["group", "ref", "season", "BB", "CC"] + CON].to_string(index=False))
    print(agg.reset_index()[lambda d: d.design.ne("delete1")][KEY + [f"{c}_mean" for c in CELLS]].to_string(index=False))


if __name__ == "__main__":
    main()
