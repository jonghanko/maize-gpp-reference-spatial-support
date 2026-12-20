"""Share of each published DAY footprint core in every 500 m MODIS cell, all mapped site-months.

Reads the Chu et al. (2021) map archive held on WS3 (read only). Output: one row per site, year, month, cell.
Usage: python compute_cell_shares.py out.csv.gz
"""
import io
import re
import sys
import zipfile
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import pyproj
import rasterio
import shapely
from rasterio.io import MemoryFile

ZIP = "../archive/monthly_footprint_climatology_weight_map.zip"
SIN = pyproj.CRS.from_proj4("+proj=sinu +lon_0=0 +x_0=0 +y_0=0 +R=6371007.181 +units=m +no_defs")
CELL, X0, Y0 = 463.31271652749973, -20015109.354, 10007554.677
OFF = np.array([(0, 0), (.25, 0), (.5, 0), (.75, 0), (1, 0), (1, .25), (1, .5), (1, .75), (1, 1), (.75, 1), (.5, 1),
                (.25, 1), (0, 1), (0, .75), (0, .5), (0, .25)])


def one(name):
    site, year, month = re.search(r"([A-Z]{2}-\w+)_(\d{4})_(\d\d)_DAY", name).groups()
    with zipfile.ZipFile(ZIP) as z, MemoryFile(z.read(name)) as mf, mf.open() as ds:
        a, t, crs = ds.read(1, masked=True).filled(0).astype(float), ds.transform, ds.crs
    a = np.where(np.isfinite(a), a, 0)
    rr, cc = np.nonzero(a > 0)
    if len(rr) == 0:
        return []
    w = a[rr, cc]
    x, y = t.c + (cc[:, None] + OFF[None, :, 0]) * t.a, t.f + (rr[:, None] + OFF[None, :, 1]) * t.e
    x, y = pyproj.Transformer.from_crs(crs, SIN, always_xy=True).transform(x, y)
    poly = shapely.polygons(np.stack([x, y], -1))
    area = shapely.area(poly)
    c0, c1 = int((x.min() - X0) // CELL), int((x.max() - X0) // CELL)
    r0, r1 = int((Y0 - y.max()) // CELL), int((Y0 - y.min()) // CELL)
    out = []
    for r in range(r0, r1 + 1):
        for c in range(c0, c1 + 1):
            b = shapely.box(X0 + c * CELL, Y0 - (r + 1) * CELL, X0 + (c + 1) * CELL, Y0 - r * CELL)
            m = float((w * shapely.area(shapely.intersection(poly, b)) / area).sum() / w.sum())
            if m > 0:
                out.append((site, int(year), int(month), r, c, m, len(rr)))
    return out


if __name__ == "__main__":
    with zipfile.ZipFile(ZIP) as z:
        names = sorted(n for n in z.namelist() if n.endswith("_DAY_fpt_weight.tif"))
    with ProcessPoolExecutor(60) as p:
        rows = [x for r in p.map(one, names, chunksize=8) for x in r]
    d = pd.DataFrame(rows, columns=["site", "year", "month", "grow", "gcol", "share", "map_pixels"])
    s = d.groupby(["site", "year", "month"]).share.sum()
    print("maps", len(names), "with data", len(s), "share sum range", s.min(), s.max())
    d.to_csv(sys.argv[1], index=False)
