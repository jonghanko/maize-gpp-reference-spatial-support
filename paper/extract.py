"""Server side: July 2013 US-Ne3 footprint pixels in ground metres about the tower, MODIS cell corners, cell summary, Table 1 inputs."""
import sys, json
sys.path[:0] = ["../WP4a", "../WP3a"]
import numpy as np, pandas as pd, pyproj, rasterio
from compute_cell_shares import CELL, SIN, X0, Y0
M = "../archive/footprint_maps"
lon0, lat0 = -96.4397, 41.1797
R = 6371007.181
def local(lon, lat): return np.radians(lon - lon0) * R * np.cos(np.radians(lat0)), np.radians(lat - lat0) * R
with rasterio.open(f"{M}/US-Ne3_2013_07_DAY_fpt_weight.tif") as ds:
    a, t, crs = ds.read(1, masked=True).filled(0).astype(float), ds.transform, ds.crs
rr, cc = np.nonzero(a > 0)
P = []
for dx, dy in ((0, 0), (1, 0), (1, 1), (0, 1)):
    lo, la = pyproj.Transformer.from_crs(crs, 4326, always_xy=True).transform(t.c + (cc + dx) * t.a, t.f + (rr + dy) * t.e)
    P.append(np.stack(local(lo, la), -1))
w = a[rr, cc] / a[rr, cc].sum()
sx, sy = pyproj.Transformer.from_crs(4326, SIN, always_xy=True).transform(lon0, lat0)
c0, r0 = int((sx - X0) // CELL), int((Y0 - sy) // CELL)
cells = {}
inv = pyproj.Transformer.from_crs(SIN, 4326, always_xy=True)
for r in range(r0 - 2, r0 + 3):
    for c in range(c0 - 2, c0 + 3):
        x = X0 + (c + np.array([0, 1, 1, 0])) * CELL; y = Y0 - (r + np.array([0, 0, 1, 1])) * CELL
        cells[f"{r},{c}"] = np.stack(local(*inv.transform(x, y)), -1).tolist()
json.dump(dict(pixels=np.stack(P, 1).tolist(), weight=w.tolist(), cells=cells, tower_cell=[r0, c0]), open("fig1.json", "w"))
print(len(w), r0, c0, w.sum())
