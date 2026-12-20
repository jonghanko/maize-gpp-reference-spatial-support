"""Core shares for shifts given in ground metres. python ground_shares.py ../WP4a shares_ground.csv.gz"""
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import pyproj

import shifted_shares as S

LONLAT = {"US-Ne1": (-96.4766, 41.1651), "US-Ne3": (-96.4397, 41.1797), "US-Ro1": (-93.0898, 44.7143)}


def to_grid(site, e, n):
    lon, lat = LONLAT[site]
    return e - np.radians(lon) * np.sin(np.radians(lat)) * n, n


old = S.configs()
GROUND = list(old)
GROUND += [("common_25", {s: (25 * np.cos(k * np.pi / 4), 25 * np.sin(k * np.pi / 4)) for s in LONLAT}) for k in range(8)]
GRID = [(k, {s: to_grid(s, *v) for s, v in d.items()}) for k, d in GROUND]
S.configs = lambda: GRID

if __name__ == "__main__":
    t, g = pyproj.Transformer.from_crs(4326, S.SIN, always_xy=True), pyproj.Geod(a=6371007.181, b=6371007.181)
    worst = 0
    for (_, a), (_, b) in zip(GROUND, GRID):
        for s in LONLAT:
            x, y = t.transform(*LONLAT[s])
            az, _, m = g.inv(*LONLAT[s], *t.transform(x + b[s][0], y + b[s][1], direction="INVERSE"))
            worst = max(worst, np.hypot(m * np.sin(np.radians(az)) - a[s][0], m * np.cos(np.radians(az)) - a[s][1]))
    print("largest error of the ground shift (m)", worst)
    assert worst < 0.5
    with ProcessPoolExecutor(60) as ex:
        rows = [x for r in ex.map(S.one, [(s, y, m) for s, y in S.SEASONS for m in range(1, 13)]) for x in r]
    d = pd.DataFrame(rows, columns=["config", "kind", "dx", "dy", "season", "month", "grow", "gcol", "share"])
    for i, j in (("dx", 0), ("dy", 1)):
        d[i] = [GROUND[c][1][s[:6]][j] for c, s in zip(d.config, d.season)]
    d.to_csv(sys.argv[2], index=False)
    print("rows", len(d), "configs", len(GRID))
