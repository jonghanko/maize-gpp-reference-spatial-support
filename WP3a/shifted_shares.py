"""Core share per MODIS cell for shifted footprint maps. Needs rasterio/shapely. Usage: python shifted_shares.py ../WP4a shares.parquet.csv.gz"""
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import shapely

sys.path.insert(0, sys.argv[1])
import pyproj
import rasterio
from compute_cell_shares import CELL, OFF, SIN, X0, Y0

MAPS = "../archive/footprint_maps"
SEASONS = [("US-Ne1", y) for y in (2010, 2011, 2012, 2013)] + [("US-Ne3", 2011), ("US-Ne3", 2013), ("US-Ro1", 2015)]


def configs():
    out = [("none", {s: (0.0, 0.0) for s in ("US-Ne1", "US-Ne3", "US-Ro1")})]
    for d in (50, 100):
        for k in range(8):
            v = (d * np.cos(k * np.pi / 4), d * np.sin(k * np.pi / 4))
            out.append((f"common_{d}", {s: v for s in ("US-Ne1", "US-Ne3", "US-Ro1")}))
    rng = np.random.default_rng(20261222)
    for _ in range(40):
        r, a = 100 * np.sqrt(rng.random(3)), 2 * np.pi * rng.random(3)
        out.append(("random", {s: (r[i] * np.cos(a[i]), r[i] * np.sin(a[i])) for i, s in enumerate(("US-Ne1", "US-Ne3", "US-Ro1"))}))
    return out


def one(task):
    site, year, month = task
    with rasterio.open(f"{MAPS}/{site}_{year}_{month:02d}_DAY_fpt_weight.tif") as ds:
        a, t, crs = ds.read(1, masked=True).filled(0).astype(float), ds.transform, ds.crs
    rr, cc = np.nonzero(a > 0)
    w = a[rr, cc] / a[rr, cc].sum()
    x, y = t.c + (cc[:, None] + OFF[None, :, 0]) * t.a, t.f + (rr[:, None] + OFF[None, :, 1]) * t.e
    x, y = pyproj.Transformer.from_crs(crs, SIN, always_xy=True).transform(x, y)
    area, out = shapely.area(shapely.polygons(np.stack([x, y], -1))), []
    for i, (kind, sh) in enumerate(configs()):
        dx, dy = sh[site]
        p = shapely.polygons(np.stack([x + dx, y + dy], -1))
        b = shapely.total_bounds(p)
        for r in range(int((Y0 - b[3]) // CELL), int((Y0 - b[1]) // CELL) + 1):
            for c in range(int((b[0] - X0) // CELL), int((b[2] - X0) // CELL) + 1):
                q = shapely.box(X0 + c * CELL, Y0 - (r + 1) * CELL, X0 + (c + 1) * CELL, Y0 - r * CELL)
                m = float((w * shapely.area(shapely.intersection(p, q)) / area).sum())
                if m > 0:
                    out.append((i, kind, dx, dy, f"{site}-{year}", month, r, c, m))
    return out


if __name__ == "__main__":
    with ProcessPoolExecutor(60) as ex:
        rows = [x for r in ex.map(one, [(s, y, m) for s, y in SEASONS for m in range(1, 13)]) for x in r]
    pd.DataFrame(rows, columns=["config", "kind", "dx", "dy", "season", "month", "grow", "gcol", "share"]).to_csv(sys.argv[2], index=False)
    print("rows", len(rows), "configs", len(configs()))
