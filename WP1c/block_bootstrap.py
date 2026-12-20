"""WP1c: python block_bootstrap.py ../WP1b/run01 ../WP2/run01 results01"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

pd.set_option("display.width", 200, "display.max_rows", 300, "display.float_format", "{:.3f}".format)
OUT = Path(sys.argv[3]); OUT.mkdir(exist_ok=False)
N, Q = 10000, {"C-B": ("C", "B"), "B10-B": ("B10", "B"), "C-B10": ("C", "B10")}
p = pd.read_parquet(Path(sys.argv[1]) / "predictions_rf2000.parquet")
p = p[(p.design == "loso") & (p.train == p.test)].assign(arm=lambda q: q.train)
b = pd.read_parquet(Path(sys.argv[2]) / "predictions_wp2.parquet")
b = b[(b.kind == "b10") & (b.design == "loso") & (b.train == "B10")].assign(arm="B10")
b["date"] = b.record_id.map(p.drop_duplicates("record_id").set_index("record_id").date)
d = pd.concat([p, b])[["arm", "ref", "seed", "season", "record_id", "date", "y_true", "y_pred"]]
assert len(d) == 3 * 2 * 20 * 1079 and not d.isna().any().any()
d["se"] = (d.y_pred - d.y_true) ** 2
rng, rows, acf = np.random.default_rng(20261223), [], []
seasons = sorted(d.season.unique())
for ref in sorted(d.ref.unique()):
    E, day = {}, {}
    for s in seasons:
        w = {a: d[(d.ref == ref) & (d.season == s) & (d.arm == a)].pivot(index="date", columns="seed", values="se").sort_index() for a in ("B", "B10", "C")}
        t = pd.to_datetime(w["B"].index)
        assert all(x.index.equals(w["B"].index) and x.shape[1] == 20 for x in w.values())
        E[s], day[s] = {a: x.to_numpy() for a, x in w.items()}, (t - t[0]).days.to_numpy()
        for n, (x, y) in Q.items():
            v = pd.Series((E[s][x] - E[s][y]).mean(1), index=day[s]).reindex(range(day[s][-1] + 1))
            acf.append((ref, s, n, v.corr(v.shift(1)), v.corr(v.shift(7)), v.corr(v.shift(14))))
    point = {s: {a: np.sqrt(E[s][a].mean(0)).mean() for a in E[s]} for s in seasons}
    for L in (1, 7, 14, 28):
        boot = {}
        for s in seasons:
            T = day[s][-1] + 1
            cnt = np.zeros((N, T))
            st = rng.integers(0, T, (N, int(np.ceil(T / L))))
            for k in range(st.shape[1]):
                for h in range(L if k < st.shape[1] - 1 else T - L * (st.shape[1] - 1)):
                    np.add.at(cnt, (np.arange(N), (st[:, k] + h) % T), 1)
            c = cnt[:, day[s]]
            c = c / c.sum(1, keepdims=True)
            boot[s] = {a: np.sqrt(c @ E[s][a]).mean(1) for a in E[s]}
        pick = rng.integers(0, 7, (N, 7))
        for n, (x, y) in Q.items():
            D = np.array([boot[s][x] - boot[s][y] for s in seasons])
            P = np.array([point[s][x] - point[s][y] for s in seasons])
            two = np.array([D[pick[:, j], rng.integers(0, N, N)] for j in range(7)]).mean(0)
            for lev, est, v in [(s, P[i], D[i]) for i, s in enumerate(seasons)] + [("mean_fixed", P.mean(), D.mean(0)), ("mean_two_level", P.mean(), two)]:
                rows.append((ref, L, n, lev, est, *np.quantile(v, [.025, .975])))
r = pd.DataFrame(rows, columns=["ref", "block", "contrast", "level", "estimate", "lo", "hi"])
r["excludes0"] = (r.lo > 0) | (r.hi < 0)
r.to_csv(OUT / "intervals.csv", index=False)
pd.DataFrame(acf, columns=["ref", "season", "contrast", "acf1", "acf7", "acf14"]).to_csv(OUT / "autocorrelation.csv", index=False)
v = r[r.block.isin([7, 14, 28])].groupby(["contrast", "level"]).excludes0.all().rename("resolved").reset_index()
v.to_csv(OUT / "resolved.csv", index=False)
print(r[r.block == 14].to_string(index=False)); print(v.pivot(index="level", columns="contrast", values="resolved"))
z = v.set_index(["contrast", "level"]).resolved
print("claim2:", "holds" if z["C-B", "US-Ne3-2013"] and z["B10-B", "US-Ne3-2013"] else "does not hold")
