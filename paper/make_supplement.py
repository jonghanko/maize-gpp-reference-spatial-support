"""Supplementary tables S1-S7 as CSV, copied or reduced from stored results."""
from pathlib import Path
import pandas as pd
R, O = Path(".."), Path("supplement")
def w(d, n): d.to_csv(O / f"{n}.csv", index=False, float_format="%.4f"); print(n, len(d), list(d.columns))
a = pd.read_csv(R / "WP3a/run02_ground/summary.csv")
a["kind"] = a.kind.replace({"none": "published", "common_25": "constant 25 m", "common_50": "constant 50 m", "common_100": "constant 100 m", "random": "one random shift per tower"})
w(a[["config", "kind", "ref"] + [c for c in a if c.startswith(("dx_", "dy_"))] + ["mean_CB", "mean_XB", "mean_CX", "mean_CB_without", "ne3_B", "ne3_CB", "ne3_XB", "max_share_outside", "claim1", "claim2"]].rename(columns=dict(mean_CB="mean_C_minus_B", mean_XB="mean_B10_minus_B", mean_CX="mean_C_minus_B10", mean_CB_without="mean_C_minus_B_without_Ne3_2013", ne3_CB="Ne3_2013_C_minus_B", ne3_XB="Ne3_2013_B10_minus_B", ne3_B="Ne3_2013_B")), "Table_S1_constant_shifts")
b = pd.read_csv(R / "WP3b/run01/summary.csv")
w(b[["config", "kind", "direction", "ref", "mean_B", "mean_B10", "mean_C", "mean_CB", "mean_CX", "mean_CB_without", "ne3_CB", "max_share_outside", "scenes_outside", "days"]].rename(columns=dict(mean_CB="mean_C_minus_B", mean_CX="mean_C_minus_B10", mean_CB_without="mean_C_minus_B_without_Ne3_2013", ne3_CB="Ne3_2013_C_minus_B")), "Table_S2_image_offsets")
w(pd.read_csv(R / "WP1c/results01/intervals.csv"), "Table_S3_block_bootstrap")
d = pd.read_csv(R / "WP1b/results01/delete_one.csv"); w(d[["group", "ref", "deleted", "full", "refit_without"]], "Table_S4_refit_without_one_season")
w(pd.read_csv(R / "WP1d/results01/placebo_tests.csv"), "Table_S5_random_weights")
w(pd.read_csv(R / "WP1d/results01/rules.csv"), "Table_S6_simple_rules")
n = pd.read_csv(R / "WP4a2/ndvi_contrast.csv"); w(n[["site", "year", "scenes", "usable", "D", "max_abs"]].rename(columns=dict(D="mean_abs_NDVI_B_minus_B10", max_abs="max_abs_NDVI_B_minus_B10")), "Table_S7_new_site_seasons")
g = pd.read_csv(R / "WP2/results01/F_alternative_baseline.csv"); w(g, "Table_S8_by_season_LOSO_LOYO")
w(pd.read_csv(R / "WP3a/run02_ground/ne3_2013_neighbour.csv"), "Table_S9_Ne3_2013_neighbour_share")
print(d[d.deleted == "US-Ne3-2013"].to_string()); print(n.to_string())
print(pd.read_csv(R / "WP1d/results01/rules.csv").to_string())
