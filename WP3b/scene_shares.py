"""Core shares per 8-day scene. python scene_shares.py ../WP4a ../WP2/run01/scenes.csv shares.csv.gz   (cwd WP3b, WP3a on path)"""
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

sys.path.insert(0, "../WP3a")
import ground_shares as Gd
import shifted_shares as S

TILE = {"US-Ne1": "NE", "US-Ne3": "NE", "US-Ro1": "RO"}
sc = pd.read_csv(sys.argv[2])[["season", "anchor"]].drop_duplicates().reset_index(drop=True)
sc["site"], sc["key"] = sc.season.str[:6], sc.season.str[:6].map(TILE) + sc.anchor


def plan():
    """One row per configuration: kind, direction, {key: (east, north)}."""
    rng, keys = np.random.default_rng(20261224), sorted(sc.key.unique())
    z = lambda sd, c=(0.0, 0.0): dict(zip(keys, rng.normal(0, sd, (len(keys), 2)) + np.array(c)))
    out = [("none", -1, {k: np.zeros(2) for k in keys})]
    for kind, sd, n in (("scene_50", 50, 60), ("scene_25", 25, 30), ("scene_100", 100, 30)):
        out += [(kind, -1, z(sd)) for _ in range(n)]
    for k in range(8):
        c = (25 * np.cos(k * np.pi / 4), 25 * np.sin(k * np.pi / 4))
        out += [("fixed25_scene50", k, z(50, c)) for _ in range(5)]
    return out


PLAN = plan()


def one(task):
    """All configurations for one scene; uses the map of the scene's month through S.one."""
    season, anchor, site, key = task
    grid = [(str(i), {site: Gd.to_grid(site, *p[2][key])}) for i, p in enumerate(PLAN)]
    S.configs = lambda: grid
    return [(r[0], season, anchor, r[6], r[7], r[8]) for r in S.one((site, int(season[-4:]), int(anchor[5:7])))]


if __name__ == "__main__":
    with ProcessPoolExecutor(64) as ex:
        rows = [x for r in ex.map(one, list(sc[["season", "anchor", "site", "key"]].itertuples(index=False, name=None))) for x in r]
    pd.DataFrame(rows, columns=["config", "season", "anchor", "grow", "gcol", "share"]).to_csv(sys.argv[3], index=False)
    pd.DataFrame([(i, p[0], p[1]) for i, p in enumerate(PLAN)], columns=["config", "kind", "direction"]).to_csv("plan.csv", index=False)
    pd.DataFrame([(i, k, *v) for i, p in enumerate(PLAN) for k, v in p[2].items()], columns=["config", "key", "east", "north"]).to_csv("offsets.csv.gz", index=False)
    print("rows", len(rows), "configs", len(PLAN), "scenes", len(sc))
