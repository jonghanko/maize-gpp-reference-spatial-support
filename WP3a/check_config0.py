"""Configuration 0 against stored predictions of WP1b (B, C) and WP2 (B10), seeds 1000-1004."""
import sys
import numpy as np
import pandas as pd
p = pd.read_parquet("../WP1b/run01/predictions_rf2000.parquet")
p = p[(p.train == p.test) & p.seed.lt(1005) & ((p.design == "loso") | ((p.design == "delete1") & (p.deleted == "US-Ne3-2013")))].assign(arm=lambda q: q.train)
b = pd.read_parquet("../WP2/run01/predictions_wp2.parquet")
b = b[(b.kind == "b10") & (b.design == "loso") & (b.train == "B10") & b.seed.lt(1005)].assign(arm="B10", deleted="none")
d = pd.concat([p, b])
d["se"] = (d.y_pred - d.y_true) ** 2
k = ["deleted", "ref", "seed", "season", "arm"]
old = np.sqrt(d.groupby(k).se.mean())
for r in sys.argv[1:]:
    s = pd.read_parquet(f"{r}/scores.parquet")
    new = s[s.config == 0].set_index(k).rmse
    z = (new - old.reindex(new.index)).dropna()
    print(r, "matched", len(z), "of", len(new), "max RMSE difference", z.abs().max())
