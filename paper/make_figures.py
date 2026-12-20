"""Figures 1-4 and Tables 1-2 from stored results. Run from paper/."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D

R, F, T = Path(".."), Path("figures"), Path("tables")
INK, SEC, GRID, AX = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.edgecolor": AX, "axes.labelcolor": INK, "text.color": INK, "xtick.color": SEC,
                     "ytick.color": SEC, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .8, "xtick.major.width": .8,
                     "ytick.major.width": .8, "legend.frameon": False, "pdf.fonttype": 42, "axes.titlesize": 8.5, "axes.titlelocation": "left"})
S = ["US-Ne1-2010", "US-Ne1-2011", "US-Ne1-2012", "US-Ne1-2013", "US-Ne3-2011", "US-Ne3-2013", "US-Ro1-2015"]
name = lambda s: s[:6] + " " + s[-4:]
UNIT = "g C m$^{-2}$ d$^{-1}$"


def save(fig, n):
    fig.savefig(F / f"{n}.png", dpi=400, bbox_inches="tight"); fig.savefig(F / f"{n}.pdf", bbox_inches="tight"); plt.close(fig)


def fig1():
    g = json.loads(Path("fig1.json").read_text())
    px, w = np.array(g["pixels"]), np.array(g["weight"])
    sh = pd.read_csv(R / "WP3a/shares_ground.csv.gz")
    sh = sh[(sh.season == "US-Ne3-2013") & (sh.month == 7)]
    fig, ax = plt.subplots(1, 3, figsize=(7.1, 2.4), sharex=True, sharey=True)
    for a, (dy, title) in zip(ax, ((25, "(a) 25 m north"), (0, "(b) Published position"), (-25, "(c) 25 m south"))):
        q = sh[(sh.dx.abs() < 1e-6) & ((sh.dy - dy).abs() < 1e-6) & sh.kind.isin(["none", "common_25"])].set_index(["grow", "gcol"]).share
        for k, c in g["cells"].items():
            r = tuple(map(int, k.split(",")))
            a.add_patch(plt.Polygon(c, fc="#dceafb" if r in q.index else "white", ec=SEC if r in q.index else AX, lw=1.0 if r in q.index else .5, zorder=3 if r in q.index else 1, alpha=1))
        o = np.argsort(w)
        pc = PolyCollection(px[o] + np.array([0, dy]), array=w[o] / w.max(), cmap=matplotlib.colors.LinearSegmentedColormap.from_list("s", ["#84b9f3", "#0e3d7e"]), lw=0, zorder=4)
        a.add_collection(pc)
        for r in q.index:
            c = np.array(g["cells"][f"{r[0]},{r[1]}"])
            a.add_patch(plt.Polygon(c, fc="none", ec=INK, lw=1.0, zorder=5))
        a.plot(0, dy, "+", color="white", ms=6, mew=1.4, zorder=6)
        hi = q.idxmax()
        for r in q.index:
            main = r == hi
            a.text(-185 if main else -185, 162 if main else -135, f"{'Main' if main else 'Neighbour'} cell: {q[r]*100:.1f}% of core,\nequal weight {100/len(q):.0f}%", fontsize=7,
                   va="top", ha="left", zorder=7, linespacing=1.3, bbox=dict(fc="white", ec="none", pad=1.5))
        a.set_title(title); a.set_xlabel("East (m)"); a.set_aspect("equal")
        a.set_xlim(-200, 300); a.set_ylim(-200, 175); a.set_xticks([-100, 0, 100, 200])
        print("fig1", dy, q.round(4).to_dict())
    ax[0].set_ylabel("North (m)")
    fig.tight_layout(w_pad=.8); save(fig, "figure1")


def fig2():
    d = pd.read_csv(R / "WP1c/results01/intervals.csv"); d = d[d.block == 14]
    lev = S + ["mean_fixed", "mean_two_level"]
    lab = [name(s) for s in S] + ["Mean, season set fixed", "Mean, seasons resampled"]
    y = np.array([0, 1, 2, 3, 4, 5, 6, 7.6, 8.6])
    fig, ax = plt.subplots(1, 2, figsize=(7.1, 3.1), sharey=True, gridspec_kw=dict(width_ratios=[1.5, 1]))
    for a, (c, t) in zip(ax, (("C-B", "(a) Core-weighted minus equal weights"), ("C-B10", "(b) Core-weighted minus 10% cutoff"))):
        a.axvline(0, color=SEC, lw=.8, zorder=1); a.axhline(6.8, color=AX, lw=.8)
        for ref, off, col in (("VUT_REF", -.15, BLUE), ("CUT_REF", .15, ORANGE)):
            q = d[(d.contrast == c) & (d.ref == ref)].set_index("level").loc[lev]
            a.hlines(y + off, q.lo, q.hi, color=col, lw=1.6, zorder=2)
            a.plot(q.estimate, y + off, "o" if ref == "VUT_REF" else "s", color=col, ms=5, mec="white", mew=.8, zorder=3)
        a.set_title(t); a.set_xlabel(f"RMSE difference ({UNIT})"); a.grid(axis="x", color=GRID, lw=.6); a.set_axisbelow(True); a.tick_params(axis="y", length=0)
    ax[0].set_yticks(y, lab); ax[0].invert_yaxis()
    for t in ax[0].get_yticklabels(): t.set_color(INK)
    ax[0].legend(handles=[Line2D([], [], color=BLUE, marker="o", lw=1.6, ms=5, label="VUT reference"), Line2D([], [], color=ORANGE, marker="s", lw=1.6, ms=5, label="CUT reference")], loc="upper left", bbox_to_anchor=(0, .98), fontsize=7.5)
    fig.tight_layout(w_pad=1.2); save(fig, "figure2")


def fig3():
    a3 = pd.read_csv(R / "WP3a/run02_ground/summary.csv"); b3 = pd.read_csv(R / "WP3b/run01/summary.csv")
    a3, b3 = a3[a3.ref == "VUT_REF"], b3[b3.ref == "VUT_REF"]
    pub = a3[a3.kind == "none"].mean_CB.iloc[0]
    fig, ax = plt.subplots(1, 2, figsize=(7.1, 3.0), sharey=True)
    a = ax[0]
    for k, col, m in (("common_25", "#84b9f3", "o"), ("common_50", "#257de0", "s"), ("common_100", "#0e3d7e", "^")):
        q = a3[a3.kind == k].copy(); ang = np.round(np.degrees(np.arctan2(q["dy_US-Ne3"], q["dx_US-Ne3"])) / 45).astype(int) % 8
        v = q.set_index(ang).mean_CB.sort_index(); v = np.r_[v.values, v.values[0]]
        a.plot(range(9), v, color=col, marker=m, lw=2, ms=6, mec="white", mew=.8, label=k[7:] + " m")
    a.set_xticks(range(9), ["E", "NE", "N", "NW", "W", "SW", "S", "SE", "E"]); a.set_xlabel("Direction of a constant shift"); a.set_title("(a) Same shift for every image")
    a.legend(title="Shift distance", loc="upper right", fontsize=7.5, title_fontsize=7.5)
    b = ax[1]; rng = np.random.default_rng(0)
    for i, (k, l) in enumerate((("scene_25", "25 m"), ("scene_50", "50 m"), ("scene_100", "100 m"), ("fixed25_scene50", "Constant 25 m\n+ 50 m"))):
        v = b3[b3.kind == k].mean_CB.to_numpy()
        b.scatter(i + rng.uniform(-.2, .2, len(v)), v, s=20, color=BLUE, ec="white", lw=.6, zorder=3)
        b.hlines(v.mean(), i - .32, i + .32, color=INK, lw=2, zorder=4)
        b.text(i, .2, f"{(v < 0).sum()} of {len(v)}", ha="center", fontsize=7.5)
        print("fig3", k, len(v), (v < 0).sum(), v.mean())
    b.text(-.42, .225, "Draws favouring core weighting", fontsize=7.5, color=SEC)
    b.set_xticks(range(4), ["25 m", "50 m", "100 m", "Constant 25 m\n+ 50 m"]); b.set_xlabel("SD of the random offset per axis"); b.set_title("(b) New random offset for every image", pad=12)
    ax[0].set_title("(a) Same shift for every image", pad=12)
    for x in ax:
        x.axhline(0, color=SEC, lw=.8, zorder=1); x.axhline(pub, color=ORANGE, lw=1.4, ls=(0, (4, 2)), zorder=1); x.grid(axis="y", color=GRID, lw=.6); x.set_axisbelow(True)
    ax[0].text(0.05, pub + .006, "Published position", fontsize=7.5, color=INK)
    ax[0].set_ylabel(f"Mean RMSE difference, core-weighted\nminus equal weights ({UNIT})"); ax[0].set_ylim(-.16, .24)
    fig.tight_layout(w_pad=1.2); save(fig, "figure3")


def fig4():
    q = pd.read_csv(R / "WP3a/run02_ground/ne3_2013_neighbour.csv")
    fig, ax = plt.subplots(1, 3, figsize=(7.1, 2.6), sharex=True, sharey=True)
    for a, c, col, t in zip(ax, ("B", "B10", "C"), (BLUE, ORANGE, AQUA), ("(a) Equal weights, all cells", "(b) Equal weights, 10% cutoff", "(c) Core-weighted")):
        a.scatter(q.neighbour_mean * 100, q[c], s=22, color=col, ec="white", lw=.6, zorder=3)
        p = q[q.kind == "none"]; a.scatter(p.neighbour_mean * 100, p[c], s=60, fc="none", ec=INK, lw=1.2, zorder=4)
        a.set_xscale("symlog", linthresh=1, linscale=.6); a.set_xticks([0, 1, 10, 100], ["0", "1", "10", "100"]); a.set_xlim(-.12, 130); a.minorticks_off()
        a.grid(color=GRID, lw=.6); a.set_axisbelow(True); a.set_title(t)
    ax[1].set_xlabel("Share of the footprint core outside the main cell, June to September mean (%)"); ax[0].set_ylabel(f"RMSE at US-Ne3 2013\n({UNIT})")
    ax[0].annotate("Published\nposition", (1.8, 3.36), (2.6, 3.95), fontsize=7.5, arrowprops=dict(arrowstyle="-", color=SEC, lw=.8))
    fig.tight_layout(w_pad=1); save(fig, "figure4")


def tables():
    c = pd.read_csv("cases.csv", parse_dates=["date"]); sh = pd.read_csv(R / "WP3a/shares_ground.csv.gz"); sh = sh[sh.config == 0]
    rows = []
    for s in S:
        q = c[c.season == s]; m = sorted(q.date.dt.month.unique()); z = sh[(sh.season == s) & sh.month.isin(m)]
        n = z.groupby("month").size(); lo = z[z.share < .1].groupby("month").size()
        rows.append((name(s), len(q), f"{q.date.min():%d %b} to {q.date.max():%d %b}", f"{n.min()}" if n.min() == n.max() else f"{n.min()} to {n.max()}", f"{len(lo)} of {len(m)}", f"{(q.C - q.B).abs().mean():.3f}", f"{(q.C - q.B10).abs().mean():.3f}"))
    t1 = pd.DataFrame(rows, columns=["Site-season", "Days", "Period", "Cells touched per month", "Months with a cell below 10%", "Mean |NDVI C - B|", "Mean |NDVI C - B10|"])
    t1.to_csv(T / "table1.csv", index=False); print(t1.to_string())
    f = pd.read_csv(R / "WP2/results01/F_alternative_baseline.csv"); f = f[f.design == "loso"].set_index(["ref", "season"])
    mm = pd.read_csv(R / "WP2/results01/F_macro.csv"); mm = mm[mm.design == "loso"].set_index("ref")
    rows = []
    for s in S + ["Mean"]:
        r = [name(s) if s != "Mean" else s]
        for ref in ("VUT_REF", "CUT_REF"):
            z = mm.loc[ref] if s == "Mean" else f.loc[ref, s]
            r += [f"{z.BB:.3f}", f"{z.B10B10:.3f}", f"{z.CC:.3f}", f"{z['CC-BB']:+.3f}"]
        rows.append(r)
    t2 = pd.DataFrame(rows, columns=["Site-season"] + [f"{r} {k}" for r in ("VUT", "CUT") for k in ("B", "B10", "C", "C - B")]); t2.to_csv(T / "table2.csv", index=False); print(t2.to_string())


fig1(); fig2(); fig3(); fig4(); tables()
