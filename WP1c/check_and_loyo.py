"""Written after the intervals were seen. (1) independent recomputation, (2) same intervals for the leave-one-year-out design (post hoc)."""
import numpy as np, pandas as pd
P = pd.read_parquet("../WP1b/run01/predictions_rf2000.parquet"); W = pd.read_parquet("../WP2/run01/predictions_wp2.parquet")
P = P[P.train == P.test]; dates = P.drop_duplicates("record_id").set_index("record_id").date
W = W[W.kind == "b10"]; W = W.assign(date=W.record_id.map(dates))
def season(design, ref, s):
    o = {}
    for a, q in (("B", P[P.train == "B"]), ("C", P[P.train == "C"]), ("B10", W)):
        q = q[(q.design == design) & (q.ref == ref) & (q.season == s)]
        o[a] = {(d, k): (y - t) ** 2 for d, k, y, t in zip(q.date, q.seed, q.y_pred, q.y_true)}
    ds = sorted({d for d, _ in o["B"]}); ks = sorted({k for _, k in o["B"]})
    assert all(len(v) == len(ds) * 20 for v in o.values())
    return ds, {a: np.array([[v[d, k] for k in ks] for d in ds]) for a, v in o.items()}
rng = np.random.default_rng(1); st = pd.read_csv("results01/intervals.csv")
for s in ("US-Ne3-2013", "US-Ne1-2010"):                      # plain (non-circular) blocks, explicit index lists
    ds, E = season("loso", "VUT_REF", s); t = (pd.to_datetime(ds) - pd.to_datetime(ds[0])).days.to_numpy(); T = t[-1] + 1; v = []
    for _ in range(4000):
        idx = np.concatenate([np.flatnonzero((t >= a) & (t < a + 14)) for a in rng.integers(0, T - 13, int(np.ceil(T / 14)))])
        r = {a: np.sqrt(e[idx].mean(0)).mean() for a, e in E.items()}; v.append((r["C"] - r["B"], r["B10"] - r["B"], r["C"] - r["B10"]))
    print(s, "plain blocks", np.quantile(v, [.025, .975], axis=0).T.round(3).tolist())
    q = st[(st.ref == "VUT_REF") & (st.block == 14) & (st.level == s)]; print("   stored", q[["estimate", "lo", "hi"]].round(3).values.tolist())
    e = [np.sqrt(E[a].mean(0)).mean() for a in ("C", "B", "B10")]; print("   point difference from stored", abs(e[0] - e[1] - q.estimate.iloc[0]), abs(e[2] - e[1] - q.estimate.iloc[1]))
S = sorted(P.season.unique())
for ref in ("VUT_REF", "CUT_REF"):
    B, pt = [], []
    for s in S:
        ds, E = season("loyo", ref, s); t = (pd.to_datetime(ds) - pd.to_datetime(ds[0])).days.to_numpy(); T = t[-1] + 1; n = int(np.ceil(T / 14)); v = []
        for _ in range(4000):
            idx = np.concatenate([np.flatnonzero((t - a) % T < 14) for a in rng.integers(0, T, n)])
            r = {a: np.sqrt(e[idx].mean(0)).mean() for a, e in E.items()}; v.append((r["C"] - r["B"], r["B10"] - r["B"], r["C"] - r["B10"]))
        r = {a: np.sqrt(e.mean(0)).mean() for a, e in E.items()}; pt.append((r["C"] - r["B"], r["B10"] - r["B"], r["C"] - r["B10"])); B.append(v)
    B = np.array(B); two = np.array([np.mean([B[j, rng.integers(4000)] for j in rng.integers(0, 7, 7)], axis=0) for _ in range(10000)])
    for i, n in enumerate(("C-B", "B10-B", "C-B10")):
        print("LOYO", ref, n, round(np.mean(pt, 0)[i], 3), "fixed", np.quantile(B.mean(0)[:, i], [.025, .975]).round(3), "two-level", np.quantile(two[:, i], [.025, .975]).round(3), "Ne3-2013", np.array(pt)[S.index("US-Ne3-2013"), i].round(3), np.quantile(B[S.index("US-Ne3-2013"), :, i], [.025, .975]).round(3))
