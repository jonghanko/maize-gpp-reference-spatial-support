"""Download small MOD09A1 windows for the nine approved site-seasons. Run on WS3: python acquire_modis.py cell_shares.csv.gz raw"""
import hashlib
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request, urlopen

import numpy as np
import pandas as pd
import planetary_computer
import rasterio
from rasterio.windows import Window

P = json.loads(Path("PROTOCOL_WP4a2.json").read_text())
API = "https://planetarycomputer.microsoft.com/api/stac/v1/collections/modis-09A1-061/items/"
BANDS = ["sur_refl_b01", "sur_refl_b02", "sur_refl_b04", "sur_refl_b06", "sur_refl_b07", "sur_refl_state_500m"]
SEARCH = "https://planetarycomputer.microsoft.com/api/stac/v1/search"
CELL = 463.31271652749973
LL = {"US-Ne2": (-96.4701, 41.1649), "US-Tw2": (-121.6365, 38.0969), "US-Bi2": (-121.5351, 38.1091),
      "US-Bo1": (-88.2904, 40.0062), "US-Bo2": (-88.2900, 40.0090)}
d = pd.read_csv(sys.argv[1])
out = Path(sys.argv[2])


def items(site, year, tile):
    body = {"collections": ["modis-09A1-061"], "intersects": {"type": "Point", "coordinates": LL[site]},
            "datetime": f"{year}-04-20T00:00:00Z/{year}-11-10T00:00:00Z", "limit": 250}
    with urlopen(Request(SEARCH, json.dumps(body).encode(), {"Content-Type": "application/json"}), timeout=60) as r:
        j = json.loads(r.read())
    assert not any(l["rel"] == "next" for l in j["links"])
    f = [i for i in j["features"] if i["id"].startswith(f"MOD09A1.A{year}") and tile in i["id"]
         and f"{year}-05-01" <= i["properties"]["start_datetime"][:10] <= f"{year}-10-31"]
    return sorted(f, key=lambda i: i["id"])


def get(task):
    site, year, item, (r0, c0, h, w), (tv, th) = task
    p = out / f"{site}_{year}" / (item["id"] + ".npz")
    arr = {}
    for b in BANDS:
        for k in range(4):
            try:
                with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_HTTP_TIMEOUT="60"), \
                        rasterio.open(planetary_computer.sign(item["assets"][b]["href"])) as ds:
                    t = ds.transform
                    assert ds.shape == (2400, 2400) and abs(t.c - (-20015109.354 + th * 2400 * CELL)) < .01 and abs(t.f - (10007554.677 - tv * 2400 * CELL)) < .01
                    arr[b] = ds.read(1, window=Window(c0, r0, w, h))
                break
            except rasterio.errors.RasterioIOError:
                if k == 3:
                    raise
                time.sleep(3 * (k + 1))
    p.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(p, **arr)
    return {"site": site, "year": year, "item": item["id"], "anchor": item["properties"]["start_datetime"][:10], "file": str(p),
            "row0": r0 + tv * 2400, "col0": c0 + th * 2400, "bytes": p.stat().st_size, "sha256": hashlib.sha256(p.read_bytes()).hexdigest()}


tasks = []
for site, years in P["site_seasons"].items():
    for y in years:
        q = d[(d.site == site) & (d.year == y) & d.month.between(5, 10)]
        tv, th = q.grow.iloc[0] // 2400, q.gcol.iloc[0] // 2400
        assert (q.grow // 2400 == tv).all() and (q.gcol // 2400 == th).all()
        r0, c0 = q.grow.min() - 1 - tv * 2400, q.gcol.min() - 1 - th * 2400
        r1, c1 = q.grow.max() + 2 - tv * 2400, q.gcol.max() + 2 - th * 2400
        r0, c0, r1, c1 = max(r0, 0), max(c0, 0), min(r1, 2400), min(c1, 2400)  # one-cell margin, clipped at the tile edge
        win = tuple(int(v) for v in (r0, c0, r1 - r0, c1 - c0))
        it = items(site, y, f".h{th:02d}v{tv:02d}.061.")
        days = [i["properties"]["start_datetime"][:10] for i in it]
        assert len(set(days)) == len(days), (site, y, "duplicate composites")
        print(site, y, f"h{th:02d}v{tv:02d}", win, len(it), "composites", flush=True)
        tasks += [(site, y, i, win, (int(tv), int(th))) for i in it]
with ThreadPoolExecutor(8) as ex:
    res = list(ex.map(get, tasks))
Path("ACQUISITION.json").write_text(json.dumps(res, indent=1))
print("files", len(res), "bytes", sum(r["bytes"] for r in res))
