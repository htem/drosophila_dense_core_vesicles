#!/usr/bin/env python3
"""Transcriptome-only developmental arms for figure 2(e): larva and embryo (no connectome counterpart).

  LARVA   GSE134722 (Brunet Avalos 2019), first-instar larval brain, 10X mtx.
  EMBRYO  GSE202987 (Seroka 2022, Dev Biol, doi 10.1016/j.ydbio.2022.05.018), whole embryos at stages
          12, 14, 16 (the tar is extracted on first run). Not GSE208324: despite its title, its samples
          are astrocyte-sorted larval cells.
Neurons only (elav+ at the matched depth; neither dataset ships a cell-class annotation), so the arms are
commensurable with the neuron-restricted adult and pupal arms. Cells are thinned to 2,817 UMI. The embryo
magnitude is depth-sensitive (stage 16 keeps few cells at 2,817), so a depth sweep 800-2,817 UMI is
written too; its direction (stage 12 ~0, rising to stage 16) is robust. Stage 16 is the drawn arm.
Each dataset and stage has its own seed, so a value does not depend on run order.
Out: data/derived/single_cell/developmental_rule_arms.csv, data/derived/single_cell/developmental_depth_sweep.csv
Run from the repo root: python3 python/single_cell/developmental_arms.py
"""
import os
import sys
import tarfile

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common.dcv_paths import dcv_path  # noqa: E402
from single_cell.sc_10x import SEROKA_DIR as SK, SEROKA_SAMPLES, load_10x, seroka_files, thin  # noqa: E402
NA = dcv_path("singlecell_root")
BA = os.path.join(NA, "GSE134722_brunetavalos_2019_et_al")
DEPTH = 2817
TRIO = ["amon", "Pal2", "7B2"]
EXTRA = ["Nplp1", "dimm", "CrebA", "svr", "Phm"]
NEED = TRIO + EXTRA + ["elav", "repo"]
DST = "data/derived/single_cell/developmental_rule_arms.csv"
SWEEP_DST = "data/derived/single_cell/developmental_depth_sweep.csv"


def score(M, gi, totals, target, seed, stage, region, dataset, source, drawn_set):
    """Thin cells with >= target UMI and return % detecting the trio (>= 2 of 3) and each extra gene,
    for elav+ neurons (the drawn set), all cells and repo+ glia (diagnostics)."""
    cols = np.where(totals >= target)[0]
    det = thin(M, gi, cols, totals, target, seed)
    neuron = det["elav"]
    trio = np.vstack([det[g] for g in TRIO]).sum(0) >= 2
    rows = []
    for lab, mask in [("elav+ neurons", neuron),
                      ("all cells", np.ones(len(cols), bool)),
                      ("repo+ glia", det["repo"] & ~neuron)]:
        n = int(mask.sum())
        if n < 20:
            continue
        rows.append(dict(
            stage=stage, region=region, dataset=dataset, source=source,
            cell_set=lab, n_cells=n, n_cells_total=int(len(totals)),
            pct_retained_at_depth=round(100 * len(cols) / len(totals), 1),
            median_umi=int(np.median(totals)), depth_umi=target,
            trio_ge2_pct=round(100 * float(trio[mask].mean()), 3),
            **{f"{g}_pct": round(100 * float(det[g][mask].mean()), 3)
               for g in EXTRA},
            drawn=(lab == "elav+ neurons" and (stage, lab) in drawn_set),
            note=("neuron-restricted to match the other arms; elav+ because neither dataset "
                  "ships a cell-class annotation" if lab == "elav+ neurons" else
                  "diagnostic only -- not commensurable with the neuron-restricted arms")))
    return rows


if not os.path.isdir(BA):
    sys.exit(f"larval matrix not found at {BA} (public GEO accession GSE134722).")

rows = []

# ---- LARVA -----------------------------------------------------------------------------------
stem = "GSE134722_FirstInstarLarvalBrainNormalCondition_finalaggr_10X"
M, gi, tot = load_10x(os.path.join(BA, f"{stem}_matrix.mtx.gz"),
                      os.path.join(BA, f"{stem}_genes.tsv.gz"), NEED)
rows += score(M, gi, tot, DEPTH, 101, "larva (L1)", "larva", "GSE134722",
              "Brunet Avalos 2019", {("larva (L1)", "elav+ neurons")})

# ---- EMBRYO ----------------------------------------------------------------------------------
# Stage 16 is the drawn arm; 12 and 14 are written unmarked because the trajectory is the result.
sweep = []
if os.path.isdir(SK):
    tar = os.path.join(SK, "GSE202987_RAW.tar")
    if os.path.exists(tar) and not os.path.exists(
            os.path.join(SK, "GSM6145582_stg12_aggregated_matrix.mtx.gz")):
        with tarfile.open(tar) as tf:
            tf.extractall(SK)
    for seed, (stg, gsm) in enumerate(SEROKA_SAMPLES):
        mtx, features = seroka_files(stg, gsm)
        if not os.path.exists(mtx):
            print(f"  {stg}: matrix absent, skipped")
            continue
        Me, gie, tote = load_10x(mtx, features, NEED)
        lab = f"embryo ({stg.replace('stg', 'stage ')})"
        rows += score(Me, gie, tote, DEPTH, 201 + seed, lab, "embryo", "GSE202987",
                      "Seroka 2022", {("embryo (stage 16)", "elav+ neurons")})
        # depth sweep, written for the panel sidecar to quote
        for target in (800, 1000, 1500, 2000, DEPTH):
            cols = np.where(tote >= target)[0]
            if len(cols) < 50:
                continue
            det = thin(Me, gie, cols, tote, target, 301 + seed)
            neu = det["elav"]
            tr = np.vstack([det[g] for g in TRIO]).sum(0) >= 2
            sweep.append(dict(stage=lab, depth_umi=target, n_kept=int(len(cols)),
                              pct_kept=round(100 * len(cols) / len(tote), 1),
                              trio_ge2_pct=round(100 * float(tr[neu].mean()), 3),
                              Nplp1_pct=round(100 * float(det["Nplp1"][neu].mean()), 3)))
else:
    print(f"  EMBRYO: {SK} absent -- no embryo rows written.")

out = pd.DataFrame(rows)
out.to_csv(DST, index=False)
print(out[["stage", "cell_set", "n_cells", "pct_retained_at_depth",
           "trio_ge2_pct", "Nplp1_pct", "drawn"]].to_string(index=False))
print(f"\nwrote {DST}")
if sweep:
    sw = pd.DataFrame(sweep)
    sw.to_csv(SWEEP_DST, index=False)
    print(f"\ndepth sweep (why the embryo magnitude is not firm) -> {SWEEP_DST}")
    print(sw.pivot(index="depth_umi", columns="stage", values="trio_ge2_pct").to_string())
