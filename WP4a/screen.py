"""WP4a screening with the frozen rules. Runs locally: python screen.py"""
import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd

A = Path("../archive")
pd.set_option("display.width", 220, "display.max_columns", 40, "display.max_rows", 200, "display.float_format", "{:.3f}".format)
d = pd.read_csv("cell_shares.csv.gz")

# Check against the archived weights (7 site-seasons, 84 maps)
old = json.loads((A / "matched_support_pilot_v0_1/spatial_experiment/weights.json").read_text())["sites"]
old += json.loads((A / "early_mead_v0_1/optical_inputs/FROZEN_OPTICAL_PROTOCOL.json").read_text())["sites"]
worst, n = 0, 0
for s in old:
    h, v = s["geometry"]["tile_h"], s["geometry"]["tile_v"]
    for m in s["maps"]:
        q = d[(d.site == s["site_id"]) & (d.year == s["year"]) & (d.month == m["month"])]
        new = {(r - v * 2400, c - h * 2400): w for r, c, w in zip(q.grow, q.gcol, q.share)}
        ref = {(p["row"], p["col"]): p["conditional_core_weight"] for p in m["pixels"]}
        worst = max([worst] + [abs(new.get(k, 0) - ref.get(k, 0)) for k in set(new) | set(ref)])
        n += 1
print("archived maps checked", n, "max share difference", worst)
assert n == 84 and worst < 1e-6

g = d.groupby(["site", "year", "month"])
mon = pd.DataFrame({"cells": g.size(), "marginal": g.share.agg(lambda x: (x < 0.10).sum()), "top": g.share.max(),
                    "marginal_core": g.share.agg(lambda x: x[x < 0.10].sum()),
                    "B_vs_C": g.share.agg(lambda x: 0.5 * np.abs(x - 1 / len(x)).sum())}).reset_index()
mon["marginal_share_B"] = mon.marginal / mon.cells
js = mon[mon.month.between(6, 9)].groupby(["site", "year"]).agg(
    months=("month", "size"), cells_max=("cells", "max"), marginal_share_B=("marginal_share_B", "mean"),
    marginal_core=("marginal_core", "mean"), top=("top", "mean"), B_vs_C=("B_vs_C", "mean")).reset_index()
js["exposed"] = (js.months >= 3) & (js.marginal_share_B >= 0.25)
js["control"] = (js.months >= 3) & (js.marginal_share_B == 0)

info = json.loads(Path("site_info.json").read_text(encoding="utf-8"))
info = {x["site_id"]: x for x in (info["values"] if "values" in info else info)}
js["igbp"] = [(info.get(s, {}).get("grp_igbp") or {}).get("igbp") for s in js.site]
js["fluxnet"] = [y in (info.get(s, {}).get("grp_publish_fluxnet") or []) for s, y in zip(js.site, js.year)]
js["base"] = [y in (info.get(s, {}).get("grp_publish_base") or []) for s, y in zip(js.site, js.year)]
js["lat"] = [float((info.get(s, {}).get("grp_location") or {}).get("location_lat") or np.nan) for s in js.site]
js["lon"] = [float((info.get(s, {}).get("grp_location") or {}).get("location_long") or np.nan) for s in js.site]
js.to_csv("all_site_years.csv", index=False)

# Maize site-years: (years, evidence, text basis, location group)
CROP = [
    ("US-Ne2", [2010, 2012], "confirmed", "AmeriFlux page: maize planted in 2010 and 2012", "Mead"),
    ("US-Ne2", [2011, 2013], "confirmed", "AmeriFlux page: maize in odd years", "Mead"),
    ("US-Tw2", [2012], "confirmed", "AmeriFlux page: corn planted May 2012, harvested Nov 2012", "Twitchell"),
    ("US-Bi2", [2017, 2018], "confirmed", "AmeriFlux page: corn 2017-2023", "Bouldin"),
    ("US-Ro6", [2018], "confirmed", "Chu et al. 2021: corn planted into clover, spring 2018", "Rosemount"),
    ("CA-ER1", [2015, 2016, 2017], "unconfirmed", "AmeriFlux page: 'typically grows corn'", "Elora"),
    ("US-Ro5", [2017, 2018], "unconfirmed", "corn/soybean rotation, year not stated", "Rosemount"),
    ("US-Ro2", [2015, 2016], "unconfirmed", "corn/soybean/clover rotation, year not stated", "Rosemount"),
    ("US-ARM", [2010, 2011, 2013, 2017], "unconfirmed", "winter wheat, corn, soy, alfalfa; year not stated", "Lamont"),
    ("US-Bo1", [2003, 2005], "confirmed", "AmeriFlux page: annual rotation, corn 2005 (2003 by the rule)", "Bondville"),
    ("US-Bo2", [2004, 2006], "confirmed", "AmeriFlux page: opposite crop to Bo1", "Bondville"),
    ("US-Br1", [2010, 2011], "unconfirmed", "corn/soybean rotation, year not stated", "Ames"),
    ("US-Br3", [2010, 2011], "unconfirmed", "corn/soybean rotation, year not stated", "Ames"),
    ("US-IB1", [2015, 2016, 2017], "unconfirmed", "corn/soybean rotation, year not stated", "Batavia"),
    ("US-SFP", [2008, 2009], "unconfirmed", "no crop description", "Sioux Falls"),
]
c = pd.DataFrame([(s, y, e, b, g) for s, ys, e, b, g in CROP for y in ys], columns=["site", "year", "crop", "basis", "location"])
c = c.merge(js, on=["site", "year"], how="left")
c["tier"] = np.where(c.fluxnet, 1, np.where(c.base, 2, 0))
c.to_csv("maize_candidates.csv", index=False)
show = ["site", "year", "location", "crop", "tier", "months", "cells_max", "marginal_share_B", "marginal_core", "top", "B_vs_C", "exposed", "control"]
print("\nNew maize candidates\n", c[show].to_string(index=False))
used = js[js.site.isin(["US-Ne1", "US-Ne3", "US-Ro1"])]
print("\nTowers already used\n", used[["site", "year", "months", "cells_max", "marginal_share_B", "marginal_core", "top", "B_vs_C", "exposed", "control"]].to_string(index=False))
mm = mon.merge(c[["site", "year"]], on=["site", "year"])
mm[mm.month.between(5, 10)].to_csv("maize_candidates_monthly.csv", index=False)


def tally(q, label):
    e = q[q.exposed.fillna(False).astype(bool)]
    print(f"{label}: candidates {len(q)}, exposed {len(e)} at {e.location.nunique()} locations {sorted(set(e.site))}, controls {int(q.control.fillna(False).sum())}")
    return len(e) >= 6 and e.location.nunique() >= 3


print()
t1 = tally(c[(c.crop == "confirmed") & (c.tier == 1)], "confirmed, tier 1")
t2 = tally(c[(c.crop == "confirmed")], "confirmed, tier 1+2")
t3 = tally(c[c.tier == 1], "tier 1, any crop evidence")
t4 = tally(c, "all")
print("DECISION:", "enough" if t1 else "possible_with_work" if (t2 or t3 or t4) else "not_enough")

print("\nExploratory: all mapped site-years with 3+ summer months")
q = js[js.months >= 3]
t = q.groupby("igbp").agg(site_years=("year", "size"), sites=("site", "nunique"), exposed=("exposed", "sum"), control=("control", "sum"))
f = q[q.fluxnet]
t["exposed_fluxnet"] = f.groupby("igbp").exposed.sum()
t["exposed_fluxnet_sites"] = f[f.exposed].groupby("igbp").site.nunique()
t["control_fluxnet"] = f.groupby("igbp").control.sum()
t = t.fillna(0).sort_values("site_years", ascending=False)
t.to_csv("exposure_by_class.csv")
print(t.to_string())
print("total", len(q), "exposed", int(q.exposed.sum()), "with FLUXNET", int(f.exposed.sum()), "at sites", f[f.exposed].site.nunique())
