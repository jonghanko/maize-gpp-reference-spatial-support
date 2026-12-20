"""Post-screen checks (written after the result was seen). Part 'points' runs on WS3, part 'tables' locally."""
import sys
import numpy as np
import pandas as pd

cand = [("US-Ne2", (2010, 2011, 2012, 2013)), ("US-Tw2", (2012,)), ("US-Bi2", (2017, 2018)), ("US-Ro2", (2015, 2016)),
        ("US-Bo1", (2003, 2005)), ("US-Bo2", (2004, 2006)), ("US-ARM", (2010, 2011, 2013, 2017))]
if sys.argv[1] == "points":
    # Independent route: forward sinusoidal formula, 20 x 20 points per map pixel, count points per cell.
    import zipfile
    from rasterio.io import MemoryFile
    from compute_cell_shares import ZIP
    R, C = 6371007.181, 463.31271652749973
    d = pd.read_csv("cell_shares.csv.gz").set_index(["site", "year", "month", "grow", "gcol"]).share
    z = zipfile.ZipFile(ZIP); worst = 0; n = 0; flips = 0
    for s, ys in cand:
        for y in ys:
            for m in range(6, 10):
                nm = f"monthly_footprint_climatology_weight_map/{s}_{y}_{m:02d}_DAY_fpt_weight.tif"
                if nm not in z.namelist():
                    continue
                with MemoryFile(z.read(nm)) as mf, mf.open() as ds:
                    a = ds.read(1, masked=True).filled(0).astype(float); t = ds.transform
                    assert ds.crs.to_epsg() == 4326
                a = np.nan_to_num(a); r, c = np.nonzero(a > 0); k = (np.arange(20) + .5) / 20
                u, v = [q.ravel() for q in np.meshgrid(k, k)]
                lon = np.radians(t.c + (c[:, None] + u) * t.a); lat = np.radians(t.f + (r[:, None] + v) * t.e)
                gc = np.floor((R * lon * np.cos(lat) + 20015109.354) / C).astype(int); gr = np.floor((10007554.677 - R * lat) / C).astype(int)
                w = np.repeat(a[r, c] / 400, 400) / a[r, c].sum()
                q = pd.Series(w).groupby([gr.ravel(), gc.ravel()]).sum()
                e = d.loc[(s, y, m)]; j = pd.concat([q, e], axis=1).fillna(0)
                worst = max(worst, (j.iloc[:, 0] - j.iloc[:, 1]).abs().max()); flips += int(((j.iloc[:, 0] < .1) != (j.iloc[:, 1] < .1)).sum()); n += 1
    print("point-count check: maps", n, "max share difference", worst, "cells changing side of 10%:", flips)
else:
    d = pd.read_csv("cell_shares.csv.gz"); d = d[d.month.between(6, 9)]
    c = pd.read_csv("maize_candidates.csv")
    for th in (.05, .10, .15):
        x = d.groupby(["site", "year", "month"]).share.agg(lambda q: (q < th).mean()).groupby(["site", "year"]).agg(["mean", "size"]).reset_index()
        for cut in (.25, .40, .50):
            k = c[(c.crop == "confirmed")].merge(x[(x["mean"] >= cut) & (x["size"] >= 3)], on=["site", "year"])
            t1 = k[k.tier == 1]
            print(f"marginal <{th:.0%}, exposed >= {cut}: tier 1 {len(t1)} at {t1.location.nunique()} locations {[f'{a}-{b}' for a, b in zip(t1.site, t1.year)]}; tier 1+2 {len(k)} at {k.location.nunique()}")
    for s in ("US-Ne1", "US-Ne2", "US-Ne3", "US-Bi2", "US-Tw2", "US-Ro2"):
        print(s, d[d.site == s].groupby(["grow", "gcol"]).share.agg(["size", "min", "max"]).round(4).reset_index().values.tolist())
    def km(a, b): 
        p, q = np.radians(a), np.radians(b); return 6371 * np.hypot(q[0] - p[0], (q[1] - p[1]) * np.cos(p[0]))
    L = c.drop_duplicates("site").set_index("site")[["lat", "lon"]]
    print("Tw2-Bi2 km", km(L.loc["US-Tw2"].values, L.loc["US-Bi2"].values))
