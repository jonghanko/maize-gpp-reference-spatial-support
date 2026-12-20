"""WP2 tables. Usage: python analyse_mechanism.py --wp1b ../WP1b --sources <sources> --run run01 --out results01"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import wasserstein_distance

NE3 = ["US-Ne3-2011", "US-Ne3-2013"]


def ols_r2(x, y):
    x = np.column_stack([np.ones(len(x)), (x - x.mean(0)) / x.std(0)])
    r = y - x @ np.linalg.lstsq(x, y, rcond=None)[0]
    return 1 - r @ r / ((y - y.mean()) @ (y - y.mean()))


def main():
    p = argparse.ArgumentParser()
    for k in ("wp1b", "sources", "run", "out"):
        p.add_argument("--" + k, required=True)
    a = p.parse_args()
    run, out = Path(a.run), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, a.wp1b)
    import run_loso as L
    pd.set_option("display.width", 230, "display.max_columns", 40, "display.max_rows", 300, "display.float_format", "{:.4f}".format)

    def show(name, d):
        d.to_csv(out / f"{name}.csv", index=False)
        print(f"\n== {name}\n{d.to_string(index=False)}")

    # A. Cells
    sc = pd.read_csv(run / "scenes.csv")
    s3 = sc[sc.season.isin(NE3) & sc.usable].copy()
    s3["month"] = s3.anchor.str[5:7].astype(int)
    show("A_ne3_cells_by_scene", s3[s3.month.between(4, 11)][["season", "anchor", "n_cells", "w_other", "T", "N", "B", "C"]])
    show("A_cell_counts", sc[sc.usable].groupby(["season"]).agg(scenes=("B", "size"), cells_min=("n_cells", "min"),
         cells_max=("n_cells", "max"), cells10_min=("n_cells_10", "min"), cells10_max=("n_cells_10", "max")).reset_index())

    # B and C. Error identity and centred RMSE from the stored WP1b predictions
    w = pd.read_parquet(Path(a.wp1b) / "run01/predictions_rf2000.parquet")
    w = w[w.design.isin(["loso", "loyo"])]
    w["cell"] = w.train + w.test
    k = ["design", "ref", "season", "seed", "record_id", "date", "y_true"]
    d = w.set_index(k + ["cell"]).y_pred.unstack("cell").reset_index()
    d["month"] = d.date.str[5:7].astype(int)
    d["e"], d["d"] = d.BB - d.y_true, d.CC - d.BB
    d["dMSE"] = (d.CC - d.y_true) ** 2 - d.e ** 2
    d["cross"], d["square"] = 2 * d.e * d.d, d.d ** 2
    d["d_test"], d["d_train"] = d.BC - d.BB, d.CC - d.BC
    d["dMSE_test"] = (d.BC - d.y_true) ** 2 - d.e ** 2
    cols = ["e", "d", "d_test", "d_train", "dMSE", "cross", "square", "dMSE_test"]
    show("B_identity_season", d.groupby(["design", "ref", "season"])[cols].mean().reset_index())
    x = d[d.season.isin(NE3)]
    mon = x.groupby(["design", "ref", "season", "month"])[cols].mean().reset_index()
    mon.insert(4, "days", x[x.seed == 1000].groupby(["design", "ref", "season", "month"]).size().to_numpy())
    show("B_identity_ne3_month", mon)
    rows = []
    for g, q in d.groupby(["design", "ref", "season", "seed"]):
        r = {c: q[c] - q.y_true for c in ("BB", "BC", "CC")}
        rows.append(g + tuple(np.sqrt((v ** 2).mean()) for v in r.values()) + tuple(v.std(ddof=0) for v in r.values()))
    cen = pd.DataFrame(rows, columns=["design", "ref", "season", "seed", "BB", "BC", "CC", "cen_BB", "cen_BC", "cen_CC"])
    cen = cen.groupby(["design", "ref", "season"])[list(cen.columns[4:])].mean().reset_index()
    cen["cen_test"], cen["cen_pipeline"] = cen.cen_BC - cen.cen_BB, cen.cen_CC - cen.cen_BB
    show("C_centred_rmse", cen)

    # D. Model-free fit inside each Ne3 season
    daily = pd.read_parquet(run / "daily_inputs.parquet").set_index(["season", "date"])
    rows = []
    for ref in L.REFS:
        x = L.pooled(a.sources, "B", ref)
        for s in NE3:
            q = x[x.season == s]
            v = daily.loc[s].reindex(pd.to_datetime(q.date))
            y = q[L.TARGET].to_numpy(float)
            met = q[L.FEATURES[1:]].to_numpy(float)
            for arm in ("B", "C", "T", "N"):
                n = v[arm].to_numpy()
                rows.append((ref, s, arm, n.mean(), ols_r2(np.column_stack([n, met]), y), np.corrcoef(n, y)[0, 1]))
            rows.append((ref, s, "weather only", np.nan, ols_r2(met, y), np.nan))
    free = pd.DataFrame(rows, columns=["ref", "season", "input", "mean_ndvi", "ols_r2", "corr"])
    show("D_model_free", free)

    # E. Mixing curve
    m = pd.read_parquet(run / "predictions_wp2.parquet")
    m["se"] = (m.y_pred - m.y_true) ** 2
    r = np.sqrt(m.groupby(["kind", "design", "ref", "season", "train", "test", "seed"]).se.mean())
    r = r.groupby(level=list(range(6))).mean().reset_index(name="rmse")
    e = r[r.kind == "mix"].pivot(index=["design", "ref", "season", "train"], columns="test", values="rmse").reset_index()
    show("E_mixing_curve", e)

    # F. Alternative baseline
    f = r[r.kind == "b10"][["design", "ref", "season", "rmse"]].rename(columns={"rmse": "B10B10"})
    f = f.merge(cen[["design", "ref", "season", "BB", "CC"]], on=["design", "ref", "season"], validate="one_to_one")
    f["CC-BB"], f["CC-B10B10"] = f.CC - f.BB, f.CC - f.B10B10
    show("F_alternative_baseline", f)
    show("F_macro", f.groupby(["design", "ref"])[["BB", "B10B10", "CC", "CC-BB", "CC-B10B10"]].mean().reset_index())

    # G. Response
    g = pd.read_csv(run / "response.csv").groupby(["season", "ref", "ndvi", "train"]).mean_pred.mean().unstack("train")
    g["C-B"] = g.C - g.B
    show("G_response", g.reset_index())
    rows = []
    for ref in L.REFS:
        for arm in "BC":
            x = L.pooled(a.sources, arm, ref)
            for s in NE3:
                est = L.estimator("ridge", 42).fit(x.loc[x.season != s, L.FEATURES], x.loc[x.season != s, L.TARGET])
                rows.append((ref, arm, s, est[-1].coef_[0] / est[0].scale_[0]))
    show("G_ridge_slope", pd.DataFrame(rows, columns=["ref", "train", "test_season", "gpp_per_unit_ndvi"]))

    # H. Shift
    rows = []
    x = L.pooled(a.sources, "B", "VUT_REF")
    for s in sorted(L.EXPECTED):
        te, tr = x.loc[x.season == s, L.FEATURES].to_numpy(float), x.loc[x.season != s, L.FEATURES].to_numpy(float)
        mu, sd = tr.mean(0), tr.std(0)
        te, tr = (te - mu) / sd, (tr - mu) / sd
        en = 2 * cdist(te, tr).mean() - cdist(te, te).mean() - cdist(tr, tr).mean()
        rows.append([s, en] + [wasserstein_distance(te[:, i], tr[:, i]) for i in range(8)])
    show("H_shift", pd.DataFrame(rows, columns=["season", "energy"] + L.FEATURES))

    # Frozen decision rules
    cl = cen[(cen.design == "loso") & cen.season.isin(NE3)]
    fr = free.set_index(["ref", "season", "input"]).ols_r2
    r2ok = all(fr[ref, s, "C"] > fr[ref, s, "B"] for ref in L.REFS for s in NE3)
    rep = bool((cl.cen_test < 0).all() and r2ok)
    idn = d[(d.design == "loso") & d.season.isin(NE3)].groupby(["ref", "season"])[["dMSE", "cross"]].mean()
    sign = bool((np.sign(idn.dMSE) == np.sign(idn.cross)).all())
    q = f[(f.design == "loso") & (f.season == "US-Ne3-2013")]
    print("\n== DECISIONS")
    print("representation_supported", rep, "| centred all lower", bool((cl.cen_test < 0).all()), "| R2 all higher", r2ok)
    print("cross term gives sign", sign, "| bias_cancellation_supported", sign and not rep)
    print("marginal_cell_dependence", bool((q["CC-B10B10"].abs() <= q["CC-BB"].abs() / 2).all()))


if __name__ == "__main__":
    main()
