#!/usr/bin/env python3
"""Figure S5h: the NP-rich fraction across development under the S5d / S5i rule.

Rule (ASB 2026-11-12: S5d, S5h and S5i use one rule at one depth): a cell is NP-rich when it has
>= 1 read of the switch gene (three_region_rule_calibration.SWITCH_GENE, Nplp1) after binomial
thinning to the common depth. The depth is read from the chosen switch row of
data/derived/single_cell/cord_rule_transfer.csv (the S5d bars), not typed. Cells below the depth are
excluded, never counted as negatives; every row reports how many were kept.

Arms, each from the table its own figure already reads:
  embryo      stages 12/14/16, Seroka et al. 2022 (GSE202987), elav+ cells at the common depth:
              the `drawn`-style rows of data/derived/single_cell/developmental_rule_arms.csv
              (python/single_cell/developmental_arms.py, the S5d embryo bar). Copied, not recomputed.
  nerve cord  6/24/36/48 h APF, Cachero et al. 2026, mature hemilineage-annotated cells:
              `nplp1_detected_<depth>` of cachero_percell_birthtime.csv.gz
              (python/single_cell/cachero_birthtime_scores.py, the S5i quantity). Copied, not recomputed.
  optic lobe  24-96 h APF in 12 h steps, Kurmangaliyev et al. 2020 (GSE156455), W1118 and DGRP
              samples pooled per stage. The stage is the authors' `time` column of
              data/single_cell/GSE156455_metadata_main.tsv.gz (GEO supplementary file, committed);
              the W1118 sample named "Adult" is 96 h there. A cell with no metadata row stops the run.
  adult brain central brain, Allen et al. 2026.
  The optic and brain cells come from data/single_cell/percell_machinery_brain_optic.csv.gz (the S5d
  optic and brain bars). They are thinned here with three_region_rule_calibration.thin() and its
  seed, so the recipe matches S5d exactly.

Out: data/derived/single_cell/nplp1_trajectory_arms.csv (read by R/analysis/np_rich_developmental_trajectory.R)
Run from the repo root: python3 python/single_cell/np_rich_nplp1_trajectory.py
"""
import csv
import gzip
import os
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common.dcv_paths import dcv_path, repo_file  # noqa: E402
from three_region_rule_calibration import (OUT_TRANSFER, PERCELL, SWITCH_GENE,  # noqa: E402
                                           CHOSEN_SWITCH_NAME, thin)

DST = repo_file("data", "derived", "single_cell", "nplp1_trajectory_arms.csv")
DEV_ARMS = repo_file("data", "derived", "single_cell", "developmental_rule_arms.csv")
CORD = os.path.join(dcv_path("cachero_root"), "cachero_percell_birthtime.csv.gz")
OPTIC_META = repo_file("data", "single_cell", "GSE156455_metadata_main.tsv.gz")
SEED = 1   # the seed three_region_rule_calibration.py thins the S5d arms with

# ---- the common depth, from the S5d chosen switch row --------------------------------------
sw = [r for r in csv.DictReader(open(OUT_TRANSFER))
      if r["rule_gene"] == CHOSEN_SWITCH_NAME and r["chosen"] == "True"]
depths = {int(re.search(r"thinned to (\d+) UMI", r["normalisation"]).group(1)) for r in sw}
if len(depths) != 1:
    sys.exit(f"{OUT_TRANSFER}: expected one depth on the chosen '{CHOSEN_SWITCH_NAME}' rows, got {depths}")
DEPTH = depths.pop()
print(f"rule: >= 1 {SWITCH_GENE} read after thinning to {DEPTH} UMI (from {os.path.basename(OUT_TRANSFER)})")

rows = []


def add(region, stage, order, dataset, cell_set, n_total, n_kept, n_cells, frac, source):
    rows.append(dict(region=region, stage=stage, order=order, dataset=dataset, cell_set=cell_set,
                     n_cells_total=int(n_total), n_cells_kept=int(n_kept), n_cells=int(n_cells),
                     depth_umi=DEPTH, frac_np_rich=float(frac), source=source))


# ---- embryo: the S5d producer's rows -------------------------------------------------------
dev = pd.read_csv(DEV_ARMS)
if not (dev.depth_umi == DEPTH).all():
    sys.exit(f"{DEV_ARMS} was thinned to {sorted(dev.depth_umi.unique())} UMI, not {DEPTH}: "
             "re-run python/single_cell/developmental_arms.py")
col = f"{SWITCH_GENE}_pct"
for stage in (12, 14, 16):
    lab = f"embryo (stage {stage})"
    neu = dev[(dev.stage == lab) & (dev.cell_set == "elav+ neurons")]
    allc = dev[(dev.stage == lab) & (dev.cell_set == "all cells")]
    if len(neu) != 1 or len(allc) != 1:
        sys.exit(f"{DEV_ARMS}: no unique {lab} rows -- re-run python/single_cell/developmental_arms.py")
    neu, allc = neu.iloc[0], allc.iloc[0]
    add("whole embryo (elav+)", f"stage {stage}", (stage - 16) / 2, "Seroka et al. 2022",
        "elav+ cells (elav >= 1 read after thinning)", neu.n_cells_total, allc.n_cells,
        neu.n_cells, neu[col] / 100, os.path.basename(DEV_ARMS))

# ---- nerve cord: the S5i per-cell calls ----------------------------------------------------
cord = pd.read_csv(CORD)
ccol = f"{SWITCH_GENE.lower()}_detected_{DEPTH}"
if ccol not in cord:
    sys.exit(f"{CORD} has no {ccol}: re-run python/single_cell/cachero_birthtime_scores.py")
for stage, d in cord.groupby("Stage"):
    kept = d[ccol].notna()
    add("ventral nerve cord", f"{int(stage)} h APF", int(stage) + 1, "Cachero et al. 2026",
        "mature hemilineage-annotated cells", len(d), kept.sum(), kept.sum(),
        d.loc[kept, ccol].mean(), os.path.basename(CORD))

# ---- optic lobe and adult central brain: the S5d per-cell table, thinned here ---------------
reg, cell, numi, val = [], [], [], []
with gzip.open(PERCELL, "rt") as fh:
    for r in csv.DictReader(fh):
        if r["normalisation"] != "cp10k":
            sys.exit(f"{PERCELL}: {r['region']} is {r['normalisation']}, not cp10k; cannot thin")
        reg.append(r["region"]); cell.append(r["cell"])
        numi.append(float(r["nUMI"])); val.append(float(r[SWITCH_GENE] or 0))
reg, cell, numi, val = np.array(reg), np.array(cell), np.array(numi), np.array(val)
counts = val * numi / 1e4
assert np.max(np.abs(counts - np.rint(counts))) < 1e-3, "cp10k x nUMI does not give integer counts"
rng = np.random.default_rng(SEED)
thinned, keep = thin(np.rint(counts), numi, DEPTH, rng)
hit = thinned > 0

optic = reg == "optic lobe"
meta = pd.read_csv(OPTIC_META, sep="\t", usecols=["barcode", "set", "time"]).set_index("barcode")
missing = sorted(set(cell[optic]) - set(meta.index))
if missing:
    sys.exit(f"{OPTIC_META}: {len(missing):,} optic-lobe cells have no metadata row, e.g. {missing[:3]}")
otime = np.full(len(cell), "", dtype=object)
oset = np.full(len(cell), "", dtype=object)
otime[optic] = meta.loc[cell[optic], "time"].to_numpy()
oset[optic] = meta.loc[cell[optic], "set"].to_numpy()
for t in sorted(set(otime[optic]), key=lambda x: int(x.rstrip("h"))):
    m = optic & (otime == t)
    h = int(t.rstrip("h"))
    sets = "+".join(sorted(set(oset[m])))
    add("optic lobe", f"{h} h APF", h + 1, "Kurmangaliyev et al. 2020", f"{sets} cells, pooled",
        m.sum(), (m & keep).sum(), (m & keep).sum(), hit[m & keep].mean(), os.path.basename(PERCELL))
    by_set = ", ".join(f"{k} {hit[m & keep & (oset == k)].mean():.4f} (n={int((m & keep & (oset == k)).sum()):,})"
                       for k in sorted(set(oset[m])))
    print(f"optic lobe {t}: {by_set}")
m = reg == "central brain"
add("central brain", "adult", 100, "Allen et al. 2026", "central-brain cells of the S5d table",
    m.sum(), (m & keep).sum(), (m & keep).sum(), hit[m & keep].mean(), os.path.basename(PERCELL))

out = pd.DataFrame(rows)
out.to_csv(DST, index=False)
print(out[["region", "stage", "n_cells_total", "n_cells_kept", "n_cells", "frac_np_rich"]].to_string(index=False))
print(f"wrote {DST}")
