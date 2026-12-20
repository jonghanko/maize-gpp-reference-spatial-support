"""Written after freezing. Point-sample check of scene shares, shift applied in lon/lat; offset statistics; shared draws."""
import numpy as np, pandas as pd, pyproj, rasterio
MAPS = "../archive/footprint_maps"
sh, o, pl = pd.read_csv("shares.csv.gz"), pd.read_csv("offsets.csv.gz"), pd.read_csv("plan.csv")
print(o.merge(pl).groupby("kind")[["east", "north"]].agg(["mean", "std"]).round(2).to_string())
g = sh.groupby(["config", "season", "anchor"]).share.sum(); print("share sums", g.min(), g.max(), "groups", len(g), "expected", 161 * 277)
rng = np.random.default_rng(7); R = 6371007.181; CELL = 2 * np.pi * R / 36 / 2400; worst = 0; K = 400
pick = sh[["config", "season", "anchor"]].drop_duplicates().sample(150, random_state=3)
for c, s, a in pick.itertuples(index=False):
    e, n = o[(o.config == c) & (o.key == ("RO" if s.startswith("US-Ro") else "NE") + a)][["east", "north"]].iloc[0]
    with rasterio.open(f"{MAPS}/{s[:6]}_{s[-4:]}_{a[5:7]}_DAY_fpt_weight.tif") as ds:
        A, t, crs = ds.read(1, masked=True).filled(0).astype(float), ds.transform, ds.crs
    rr, cc = np.nonzero(A > 0); w = A[rr, cc] / A[rr, cc].sum()
    x = t.c + (cc[:, None] + rng.random((len(cc), K))) * t.a; y = t.f + (rr[:, None] + rng.random((len(rr), K))) * t.e
    lon, lat = pyproj.Transformer.from_crs(crs, 4326, always_xy=True).transform(x, y)
    la = np.radians(lat) + n / R; lo = np.radians(lon) + e / (R * np.cos(la))
    gc = np.floor((R * lo * np.cos(la) + np.pi * R) / CELL).astype(int); gr = np.floor((np.pi * R / 2 - R * la) / CELL).astype(int)
    p = pd.DataFrame(dict(grow=gr.ravel(), gcol=gc.ravel(), p=np.repeat(w / K, K))).groupby(["grow", "gcol"]).p.sum()
    q = sh[(sh.config == c) & (sh.season == s) & (sh.anchor == a)].set_index(["grow", "gcol"]).share
    worst = max(worst, q.sub(p, fill_value=0).abs().max())
print("scenes checked", len(pick), "largest share difference", worst)
