# Maize GPP benchmark: footprint weighting and footprint position

Version 2.0.0. Code for the manuscript **"Footprint-weighting gains in a maize GPP benchmark depend on tens of metres of footprint-to-grid alignment"** by Jonghan Ko, submitted to Environmental Research Communications on 20 December 2026. The [data record of the same version](https://doi.org/10.5281/zenodo.25439155) holds the inputs, stored predictions, scores and tables. This code is archived at [10.5281/zenodo.25439167](https://doi.org/10.5281/zenodo.25439167).

Versions 1.0.x belong to an earlier and broader analysis of the same benchmark. They remain available and are not replaced: [software 1.0.2](https://doi.org/10.5281/zenodo.23689895), [data 1.0.2](https://doi.org/10.5281/zenodo.23689996), and in this repository the tag [`v1.0.2`](https://github.com/jonghanko/maize-gpp-reference-spatial-support/tree/v1.0.2) and the branch [`v1`](https://github.com/jonghanko/maize-gpp-reference-spatial-support/tree/v1). If an article cites version 1.0.2, use those. Version 2.0.0 does not need them.

## Relationship to the submitted manuscript

The submitted Tables S1, S2 and S9 report selected RMSE contrasts to eight decimal places. The archived supplementary CSV files report four. Rounding can turn a small negative difference into `-0.0000`. For example, in Table S2 (VUT, configuration 40), C − B is approximately −0.00000681. Counting negative differences before rounding gives 30 of 60 draws at 50 m SD per axis for each reference. Counting from the rounded S2 file gives 29 for VUT and 30 for CUT.

For sign counts, use the full-precision results in the data archive:

- S1: `WP3a/run02_ground/summary.csv`
- S2: `WP3b/run01/summary.csv` (filter `kind` to `scene_50` and count `mean_CB < 0` separately for each `ref`)
- S9: `WP3a/run02_ground/ne3_2013_neighbour.csv`

The submitted figures use revised layouts and panel labels. The additional checks on regional weighting and image exclusions use the archived results. The replay command below reproduces the archived tables at their original precision.

## Set up and check

Unpack the code and data archives **into the same place**. Both use the folder `maize-gpp-footprint-position/`. If you cloned the GitHub repository instead, copy the content of that folder from the data archive into the clone. Install `requirements.txt` in a separate Python 3.11 environment, then run:

```console
python reproduce.py verify
python reproduce.py replay --work ../check_replay
python reproduce.py inputs --work ../check_inputs
python reproduce.py refit  --work ../check_refit --workers 6
python reproduce.py shares --work ../check_shares
```

| Check | What it does |
|---|---|
| `verify` | compares every file with the two manifests |
| `replay` | recalculates all result tables, Tables 1 and 2 and Tables S1 to S9 from the stored predictions and scores, and compares them with the stored tables |
| `inputs` | rebuilds the NDVI inputs for every footprint position from the MODIS windows and stored shares |
| `refit` | refits 18 random forests (2,000 trees each) and compares their scores |
| `shares` | recalculates footprint shares for 14 maps and 65 positions; needs the environment in `requirements-geo.txt` |

Each check works on a copy. None uses the network. Load only the files supplied here.

## Folders

Scripts use relative paths and must be started inside their own folder.

| Folder | Content | Article |
|---|---|---|
| `WP1b` | refits with site-seasons or years held out, and refits without one site-season | 3.1, Tables 2, S4 |
| `WP1c` | block-bootstrap intervals | 3.1, Figure 2, Table S3 |
| `WP1d` | randomly weighted controls and simple averaging rules | 3.1, Tables S5, S6 |
| `WP2` | 10% cutoff, cell-level inputs and error decomposition | 3.1, Tables 2, S8 |
| `WP3a` | constant footprint shifts. `run02_ground` is reported in the article; `run01` is the first run, with shifts measured in the sheared MODIS plane | 3.2, 3.3, Figures 3a, 4, Tables S1, S9 |
| `WP3b` | a new offset for every 8-day image | 3.2, Figure 3b, Table S2 |
| `WP4a`, `WP4a2` | search for further maize site-seasons and their NDVI differences | 2.5, Table S7 |
| `paper` | figures and tables of the article | all |
| `archive`, `WP1a` | inputs from the earlier analysis (data record) | |

Input names: `B`, equal weights for all touched cells; `B10`, equal weights with a 10% cutoff; `C`, core weights. `VUT` and `CUT` are two versions of the GPP reference from the same measurements and are not independent.

## Full refits

The stored runs used a 72-thread Linux machine. Example for the image-specific offsets, from `WP3b`:

```console
python scene_shares.py ../WP4a ../WP2/run01/scenes.csv shares.csv.gz
python run_scene.py ../WP1b ../WP2 ../archive/sources shares.csv.gz run_new
python analyse_scene.py run_new
```

`run_loso.py` first repeats 12 earlier fits and compares them with `WP1a/run01/predictions_rf200.parquet`. That file holds only the rows needed for the check (seed 42).

## Rules and checksums

`PROTOCOL_*.json` and `AMENDMENT_*.json` give the questions, designs and decision rules. They and the main scripts were stored with SHA-256 values before each run. This is the author's own record, not an external preregistration, and the results of earlier analyses of these data were known when the rules were written. Amendments state what was already known. Two scripts (`WP3b/run_scene.py`, `WP4a2/acquire_modis.py`) stopped with an error at the first start, before any score or download existed. They were corrected and stored again, and the table gives the second value.

For this release only file locations in the scripts were changed. `SCRIPT_CHECKSUMS.csv` lists the value stored before the run, the value in this release and the number of edited locations. Scripts without a stored value (checks, descriptions and figures) were written after the results were seen.

## Limits

- The data cover seven site-seasons at three towers in two US regions.
- The footprint maps are published monthly daytime maps. No new footprints were modelled. The true position error is not known, so shares of draws are not probabilities.
- Flux processing and full satellite and weather downloads are not repeated here. `WP4a2/acquire_modis.py` downloads MODIS windows and is kept for the record.
- `WP4a/compute_cell_shares.py` needs the full footprint archive (https://doi.org/10.5281/zenodo.4015350) in `archive/`. `WP4a/screen.py` also needs a site list exported from AmeriFlux, which is not included. Their results are included.
- Results may differ in the last digits with other library versions.

## Rights and credit

Scripts are under the MIT licence (`LICENSE`). Documentation and project data are under CC BY 4.0. Source data keep their own terms; see `LICENSE-DATA.md` and `DATA_SOURCES.csv` in the data record and cite the original providers. AI coding assistants were used to write and check the code under the author's direction.

This work was supported by Chonnam National University (Grant No. 2026-1417-01) and the Basic Science Research Program through the National Research Foundation of Korea (Grant No. NRF-2021R1A2C2004459). The funders had no role in the study.
