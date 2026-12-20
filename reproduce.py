"""Check this release. Works on a copy and needs no network.

python reproduce.py verify                 file hashes of both records
python reproduce.py replay --work DIR      all tables from the stored predictions and scores
python reproduce.py inputs --work DIR      NDVI inputs of every footprint position from the MODIS windows
python reproduce.py refit  --work DIR      refit 18 random forests and compare the scores
python reproduce.py shares --work DIR      footprint shares for 14 maps (needs requirements-geo.txt)
"""
import argparse
import csv
import hashlib
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOL = 1e-9


def verify():
    n = bad = 0
    for m in ("MANIFEST_CODE.csv", "MANIFEST_DATA.csv"):
        if not (HERE / m).exists():
            sys.exit(f"{m} is missing: unpack the code and data archives into the same folder")
        for r in csv.DictReader(open(HERE / m, encoding="utf-8")):
            p = HERE / r["path"]
            n += 1
            if not p.exists() or hashlib.sha256(p.read_bytes()).hexdigest() != r["sha256"]:
                bad += 1
                print("different or missing:", r["path"])
    print("files checked", n, "problems", bad)
    return bad


def run(work, folder, *args):
    print(">", folder, *args[:6], flush=True)
    r = subprocess.run([sys.executable, *args], cwd=work / folder, capture_output=True, text=True)
    if r.returncode:
        sys.exit(r.stdout[-2000:] + r.stderr[-3000:])
    return r.stdout


def compare(new, old):
    """Largest absolute difference of numeric columns; text must be equal."""
    import pandas as pd
    a, b = pd.read_csv(new), pd.read_csv(old)
    if list(a.columns) != list(b.columns) or len(a) != len(b):
        return float("inf")
    worst = 0.0
    for c in a.columns:
        if pd.api.types.is_bool_dtype(b[c]) or not pd.api.types.is_numeric_dtype(b[c]):
            if not a[c].fillna("").astype(str).equals(b[c].fillna("").astype(str)):
                return float("inf")
        else:
            if not a[c].isna().equals(b[c].isna()):
                return float("inf")
            d = (a[c] - b[c]).abs().max()
            worst = max(worst, 0.0 if pd.isna(d) else float(d))
    return worst


def replay(work):
    pairs = []
    for wp, args in (("WP1b", ["analyse_loso.py", "--run", "run01", "--out", "new"]),
                     ("WP2", ["analyse_mechanism.py", "--wp1b", "../WP1b", "--sources", "../archive/sources", "--run", "run01", "--out", "new"]),
                     ("WP1c", ["block_bootstrap.py", "../WP1b/run01", "../WP2/run01", "new"]),
                     ("WP1d", ["analyse_placebo.py", "--run", "run01", "--out", "new", "--wp1b", "../WP1b", "--wp2", "../WP2"])):
        run(work, wp, *args)
        pairs += [(work / wp / "new" / p.name, p) for p in sorted((HERE / wp / "results01").glob("*.csv"))]
    for wp, runs in (("WP3a", ["run01", "run02_ground"]), ("WP3b", ["run01"])):
        for r in runs:
            names = ["summary.csv", "season_means.csv"]
            for n in names:
                (work / wp / r / n).unlink()
            run(work, wp, "analyse_position.py" if wp == "WP3a" else "analyse_scene.py", r)
            pairs += [(work / wp / r / n, HERE / wp / r / n) for n in names]
    f = "run02_ground/ne3_2013_neighbour.csv"
    (work / "WP3a" / f).unlink()
    run(work, "WP3a", "describe_ground.py")
    pairs.append((work / "WP3a" / f, HERE / "WP3a" / f))
    for n in ("ndvi_contrast.csv", "scenes_new.csv"):
        (work / "WP4a2" / n).unlink()
    run(work, "WP4a2", "analyse_ndvi.py", "../WP4a/cell_shares.csv.gz", "../WP2")
    pairs += [(work / "WP4a2" / n, HERE / "WP4a2" / n) for n in ("ndvi_contrast.csv", "scenes_new.csv")]
    for d in ("tables", "supplement"):
        for p in (work / "paper" / d).glob("*.csv"):
            p.unlink()
    run(work, "paper", "make_figures.py")
    run(work, "paper", "make_supplement.py")
    for d in ("tables", "supplement"):
        pairs += [(work / "paper" / d / p.name, p) for p in sorted((HERE / "paper" / d).glob("*.csv"))]
    bad, worst = 0, 0.0
    for new, old in pairs:
        d = compare(new, old)
        worst = max(worst, d)
        if d > TOL:
            bad += 1
            print("DIFFERENT", old.relative_to(HERE), d)
    print("tables compared", len(pairs), "different", bad, "| largest absolute difference", worst)
    return bad


INPUTS = r'''
import sys
import numpy as np, pandas as pd
sys.argv = ["x", "../WP1b", "../WP2", "../archive/sources", "", "unused"]
sys.path.insert(0, "../WP3a")
import run_position as P
base, sc = P.L.pooled(P.SRC, "B", "VUT_REF"), P.scenes()
for run, shares in (("run01", "shares.csv.gz"), ("run02_ground", "shares_ground.csv.gz")):
    old = np.load(f"../WP3a/{run}/inputs.npy")
    new = np.array([P.inputs(sc, q, base)[0] for _, q in pd.read_csv(f"../WP3a/{shares}").groupby("config")])
    assert new.shape == old.shape and np.array_equal(np.isnan(new), np.isnan(old))
    print("WP3a", run, new.shape, "largest difference", np.nanmax(np.abs(new - old)))
    assert np.nanmax(np.abs(new - old)) < 1e-9
sys.path.insert(0, ".")
import run_scene as S
old = np.load("run01/inputs.npy")
new = np.array([S.inputs(sc, q, base)[0] for _, q in pd.read_csv("shares.csv.gz").groupby("config")])
assert new.shape == old.shape and np.array_equal(np.isnan(new), np.isnan(old))
print("WP3b run01", new.shape, "largest difference", np.nanmax(np.abs(new - old)))
assert np.nanmax(np.abs(new - old)) < 1e-9
c = pd.read_csv("../paper/cases.csv").set_index(["season", "date"])
w = 0.0
for r in ("VUT_REF", "CUT_REF"):
    x = P.L.pooled(P.SRC, "B", r)
    k = pd.MultiIndex.from_arrays([x.season, pd.to_datetime(x.date).dt.strftime("%Y-%m-%d")])
    w = max(w, np.abs(c[r].reindex(k).to_numpy() - x[P.L.TARGET].to_numpy(float)).max())
print("cases.csv against the snapshots", len(c), "days, largest GPP difference", w)
assert w < 1e-6
'''
REFIT = r'''
import sys
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
sys.argv = ["x", "../WP1b", "../WP2", "../archive/sources", "", "unused"]
sys.path.insert(0, "../WP3a")
import run_position as P
W = int(sys.argv[0] == "x") * __WORKERS__
k = ["config", "arm", "deleted", "ref", "seed", "season"]
for name, folder, configs in (("constant shifts", "../WP3a/run02_ground", (0, 3)), ("image offsets", "../WP3b/run01", (7,))):
    P.G["X"] = np.load(f"{folder}/inputs.npy")
    old = pd.read_parquet(f"{folder}/scores.parquet").set_index(k).rmse
    t = [(c, a, ("none", "US-Ne3-2013"), r, 1000) for c in configs for a in range(3) for r in P.L.REFS]
    with ProcessPoolExecutor(W) as ex:
        out = list(ex.map(P.job, t))
    d = max(abs(r[6] - old[r[:6]]) for r in out)
    print(name, "refits", len(out), "largest RMSE difference", d)
    assert d < 1e-6
'''
SHARES = r'''
import sys
import pandas as pd
sys.argv = ["x", "../WP4a", "unused"]
import ground_shares as G
import shifted_shares as S
d = pd.read_csv("shares_ground.csv.gz").set_index(["config", "season", "month", "grow", "gcol"]).share
w = n = 0
for site, year in S.SEASONS:
    for m in (6, 8):
        new = pd.Series({(r[0], r[4], r[5], r[6], r[7]): r[8] for r in S.one((site, year, m))})
        old = d[(d.index.get_level_values("season") == f"{site}-{year}") & (d.index.get_level_values("month") == m)]
        w = max(w, new.sub(old, fill_value=0).abs().max()); n += 1
print("maps", n, "positions", len(G.GRID), "largest share difference", w)
assert w < 1e-6
'''


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("mode", choices=["verify", "replay", "inputs", "refit", "shares"])
    p.add_argument("--work", type=Path, help="new folder for the working copy")
    p.add_argument("--workers", type=int, default=6)
    a = p.parse_args()
    bad = verify()
    if bad or a.mode == "verify":
        sys.exit(bool(bad))
    if a.work is None or a.work.exists() or HERE in a.work.resolve().parents:
        sys.exit("--work must be a new folder outside the release")
    shutil.copytree(HERE, a.work)
    work = a.work.resolve()
    if a.mode == "replay":
        sys.exit(bool(replay(work)))
    folder, text = {"inputs": ("WP3b", INPUTS), "refit": ("WP3b", REFIT), "shares": ("WP3a", SHARES)}[a.mode]
    (work / folder / "_check.py").write_text(text.replace("__WORKERS__", str(a.workers)))
    print(run(work, folder, "_check.py"))


if __name__ == "__main__":
    main()
