"""Independent share check: random points inside map pixels instead of polygon overlap, shift applied in lon/lat.
python check_shares_points.py shares_ground.csv.gz"""
import sys
import numpy as np, pandas as pd, pyproj, rasterio
MAPS = "../archive/footprint_maps"
sh = pd.read_csv(sys.argv[1]); rng = np.random.default_rng(1); R = 6371007.181; worst = 0; n = 0
for season in sorted(sh.season.unique()):
    for m in (6, 8):
        with rasterio.open(f"{MAPS}/{season[:6]}_{season[-4:]}_{m:02d}_DAY_fpt_weight.tif") as ds:
            a, t, crs = ds.read(1, masked=True).filled(0).astype(float), ds.transform, ds.crs
        rr, cc = np.nonzero(a > 0); w = a[rr, cc] / a[rr, cc].sum(); K = 400
        x = t.c + (cc[:, None] + rng.random((len(cc), K))) * t.a; y = t.f + (rr[:, None] + rng.random((len(rr), K))) * t.e
        lon, lat = pyproj.Transformer.from_crs(crs, 4326, always_xy=True).transform(x, y)
        for c in (0, 2, 3, 6, 11, 14, 25, 60):
            q = sh[(sh.config == c) & (sh.season == season) & (sh.month == m)]
            dx, dy = q[["dx", "dy"]].iloc[0]
            la = np.radians(lat) + dy / R
            lo = np.radians(lon) + dx / (R * np.cos(la))
            gc = np.floor((R * lo * np.cos(la) + np.pi * R) / (np.pi * R / 43200)).astype(int) 
            CELL = 2 * np.pi * R / 36 / 2400
            gc = np.floor((R * lo * np.cos(la) + np.pi * R) / CELL).astype(int); gr = np.floor((np.pi * R / 2 - R * la) / CELL).astype(int)
            p = pd.DataFrame(dict(grow=gr.ravel(), gcol=gc.ravel(), p=np.repeat(w / K, K))).groupby(["grow", "gcol"]).p.sum()
            z = q.set_index(["grow", "gcol"]).share.sub(p, fill_value=0).abs().max(); worst = max(worst, z); n += 1
print("maps x shifts", n, "largest share difference", worst)
