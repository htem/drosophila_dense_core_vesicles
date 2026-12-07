#!/usr/bin/env python3
"""Does DCV appearance differ between axon, dendrite, trunk and perisomatic arbour within a neuron?

FAFB cell-model DCVs (the only detector covering the whole arbour) in the 6,944 neurons of
data/derived/presynapse/cell_dcv_extrasynaptic_per_neuron.csv. Each detection takes its nearest SWC node's class
(python/presynapse/offsynapse_pool_by_compartment.py's rule): perisomatic (within PERI_UM geodesic of the SWC
root, any label), else axon (label 2), dendrite (3) or trunk (4 linker, 7 primary neurite).
Perisomatic is split off because DCVs are packaged at the soma and it dominates the pool.
Appearance = the ten hand metrics in
data/derived/dcv_appearance/appearance_features_fafbcellcore3_full.parquet (row-aligned with
the coordinates file).

The comparison is WITHIN neuron, so between-neuron confounds cannot drive it: per neuron and class,
the median of each metric (classes with >= MIN_N detections); per metric and class pair, the paired
difference in pooled within-class SD units, Wilcoxon signed-rank over neurons, and the share of
neurons where the first class is higher. Reproducibility: within type (types with >= 3 neurons;
median share agreeing in sign) and between hemispheres (share of types whose L and R differences
agree in sign). FAFB only.

Writes data/fafb/fafb_783_appearance_by_compartment_{per_neuron,summary}.csv (DCV_APPEAR_OUT_DIR: another folder).
Run on O2 (~2 min; needs 64 GB, 25 GB is killed):
    ~/.conda/envs/dcvssl/bin/python python/presynapse/appearance_by_compartment.py
DCV_ISOLATED_NM=250  isolated detections only (segmentation check) -> *_isolated250nm_*.
DCV_NP_ONLY=1        NP-DCVs only -> *_nponly_*: the per-DCV NP-DCV call of settings/np_dcv_source.csv, joined on
                     (root_id, group_id) (python/common/np_dcv_source.py np_dcv_join); a DCV with no call is not NP. Under a
                     partial source only neurons whose every DCV carries a call are kept, with a WARNING. The _nponly_
                     per-neuron table is what R/figures/panels_dcv_size_gradient.R reads (data/derived/presynapse/).
"""
import os
import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd
import pyarrow.compute as pc
import pyarrow.dataset as ds
from scipy import stats
from scipy.spatial import cKDTree

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from offsynapse_pool_by_compartment import _read_swc, SWC, REF  # noqa: E402  (DET is this script's own, below)

DET = os.path.join(REPO, "data", "derived", "dcv_appearance", "appearance_space_fafbcellcore3_full_detections.parquet")   # the 30-class fit
FEAT = os.path.join(REPO, "data", "derived", "dcv_appearance", "appearance_features_fafbcellcore3_full.parquet")
META = os.path.join(REPO, "data", "fafb", "fafb_783_meta.feather")
OUT = os.path.join(os.environ.get("DCV_APPEAR_OUT_DIR") or os.path.join(REPO, "data", "fafb"),
                   "fafb_783_appearance_by_compartment_per_neuron.csv")
if float(os.environ.get("DCV_ISOLATED_NM", 0)):
    OUT = OUT.replace("_per_neuron.csv", f"_isolated{int(float(os.environ['DCV_ISOLATED_NM']))}nm_per_neuron.csv")
NP_ONLY = os.environ.get("DCV_NP_ONLY", "0") == "1"
if NP_ONLY:
    OUT = OUT.replace("_per_neuron.csv", "_nponly_per_neuron.csv")
OUT_SUM = OUT.replace("_per_neuron.csv", "_summary.csv")
METRICS = ["equiv_diam", "cal_p50", "cal_contrast", "contrast_cnr", "cal_spread", "shell_mean",
           "core_frac", "eccentricity", "axis_ratio", "circularity"]
CLASSES = ["perisomatic", "axon", "dendrite", "trunk"]
PAIRS = [("axon", "dendrite"), ("axon", "perisomatic"), ("dendrite", "perisomatic"), ("trunk", "perisomatic")]
PERI_UM = 5.0
ISOLATED_NM = float(os.environ.get("DCV_ISOLATED_NM", 0))   # 0 = every detection (the default run)
MIN_N = 20
_G = {}


def _one(rid):
    X, F = _G["xyz"][rid], _G["feat"][rid]
    try:
        lab, xyz, geo = _read_swc(os.path.join(SWC, rid + ".swc"))
    except Exception:
        return None
    _, ni = cKDTree(xyz).query(X, k=1)
    L, g = lab[ni], geo[ni]
    if ISOLATED_NM:
        # Segmentation check: keep only detections with no other detection
        # of this neuron within ISOLATED_NM, so a merged pair of touching vesicles in a crowded soma
        # cannot pose as one large irregular DCV.
        nn = cKDTree(X).query(X, k=2)[0][:, 1] if len(X) > 1 else np.full(len(X), np.inf)
        iso = nn > ISOLATED_NM
        X, F, L, g = X[iso], F[iso], L[iso], g[iso]
    cls = np.where(g <= PERI_UM, 0, np.where(L == 2, 1, np.where(L == 3, 2, np.where(np.isin(L, (4, 7)), 3, -1))))
    rows = []
    for k, name in enumerate(CLASSES):
        m = cls == k
        if m.sum() >= MIN_N:
            rows.append({"root_783": rid, "cls": name, "n": int(m.sum()),
                         **{mt: float(np.nanmedian(F[m, j])) for j, mt in enumerate(METRICS)}})
    return rows, np.bincount(cls[cls >= 0], minlength=4), [(np.nanstd(F[cls == k], axis=0), int((cls == k).sum())) for k in range(4)]


def main():
    t0 = time.time()
    ids = pd.read_csv(REF, dtype={"root_783": str}).root_783.tolist()
    if NP_ONLY:
        from common.np_dcv_source import np_dcv_complete_roots, np_dcv_join, np_dcv_vintage
        done = np_dcv_complete_roots("fafb")
        if done is not None:
            n0 = len(ids); ids = [i for i in ids if i in done]
            print(f"WARNING: PARTIAL NP source ({np_dcv_vintage()}): {n0 - len(ids):,} of {n0:,} cohort neurons have only a sample "
                  f"of their DCVs called and are LEFT OUT; the output covers the other {len(ids):,}", flush=True)
            if not ids:
                sys.exit("FATAL: no cohort neuron has every DCV called under this source")
        if "group_id" not in ds.dataset(DET).schema.names:
            sys.exit(f"FATAL: {DET} carries no group_id, so the per-DCV NP-DCV call cannot be joined to its rows")
    flt = pc.field("nucleus_id").isin([int(i) for i in ids])
    a = ds.dataset(DET).to_table(columns=["nucleus_id", "global_x_nm", "global_y_nm", "global_z_nm"] + (["group_id"] if NP_ONLY else []),
                                 filter=flt)
    b = ds.dataset(FEAT).to_table(columns=["nucleus_id"] + METRICS, filter=flt)
    if not np.array_equal(a.column(0).to_numpy(), b.column(0).to_numpy()):
        sys.exit("FATAL: coordinates and features are not row-aligned after filtering")
    ida = a.column(0).to_numpy().astype(str)
    xyz = np.column_stack([a.column(c).to_numpy() for c in ("global_x_nm", "global_y_nm", "global_z_nm")]).astype(np.float64)
    F = np.column_stack([b.column(m).to_numpy() for m in METRICS]).astype(np.float32)
    if NP_ONLY:
        gid = a.column("group_id").to_numpy()
        if gid.dtype.kind == "i" and (gid < 0).any():
            sys.exit(f"FATAL: {DET} has negative group_ids; they cannot be read as uint64")
        keep, _ = np_dcv_join("fafb", a.column(0).to_numpy(), gid)
        print(f"NP ONLY ({np_dcv_vintage()}): keeping the {keep.sum():,} NP-DCVs of {len(keep):,} cohort detections "
              f"({keep.mean():.3f}) in {len(np.unique(ida[keep])):,} of {len(np.unique(ida)):,} neurons", flush=True)
        ida, xyz, F = ida[keep], xyz[keep], F[keep]
    del a, b   # the Arrow tables are ~4 GB; the job has 25 GB and the fork below must fit too
    order = np.argsort(ida, kind="stable")
    ida, xyz, F = ida[order], xyz[order], F[order]
    u, start = np.unique(ida, return_index=True)
    end = np.r_[start[1:], len(ida)]
    _G["xyz"] = {k: xyz[s:e] for k, s, e in zip(u, start, end)}
    _G["feat"] = {k: F[s:e] for k, s, e in zip(u, start, end)}
    print(f"{len(ida):,} detections over {len(u):,} neurons loaded ({time.time()-t0:.0f}s)", flush=True)
    with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", 1))) as P:
        res = P.map(_one, list(u), chunksize=20)
    ok = [r for r in res if r is not None]
    print(f"scored {len(ok):,} neurons; {len(res) - len(ok)} had no readable SWC ({time.time()-t0:.0f}s)", flush=True)
    per = pd.DataFrame([row for r in ok for row in r[0]])
    tot = np.sum([r[1] for r in ok], axis=0)
    print("detections per class: " + ", ".join(f"{c} {int(n):,}" for c, n in zip(CLASSES, tot)))
    # pooled within-class SD per metric: the unit the paired differences are expressed in
    sd = np.sqrt(np.nansum([s ** 2 * n for r in ok for s, n in r[2] if n > 1], axis=0)
                 / sum(n for r in ok for _, n in r[2] if n > 1))
    sd = dict(zip(METRICS, sd))
    meta = (pd.read_feather(META, columns=["fafb_783_id", "cell_type", "side"])
            .rename(columns={"fafb_783_id": "root_783"}).astype({"root_783": str}))
    per = per.merge(meta, on="root_783", how="left")
    per.to_csv(OUT, index=False)

    rows = []
    for c1, c2 in PAIRS:
        w = per[per.cls.isin([c1, c2])].pivot_table(index=["root_783", "cell_type", "side"], columns="cls",
                                                    values=METRICS, dropna=False)
        for mt in METRICS:
            d = (w[(mt, c1)] - w[(mt, c2)]).dropna() / sd[mt] if (mt, c1) in w and (mt, c2) in w else pd.Series(dtype=float)
            if len(d) < 20:
                continue
            p = stats.wilcoxon(d).pvalue
            sgn = np.sign(d.median())
            dd = d.reset_index()
            dd.columns = ["root_783", "cell_type", "side", "d"]
            tt = dd.dropna(subset=["cell_type"]).groupby("cell_type")
            within = tt.d.apply(lambda x: (np.sign(x) == sgn).mean() if len(x) >= 3 else np.nan).dropna()
            lr = dd[dd.side.isin(["left", "right"])].groupby(["cell_type", "side"]).d.median().unstack().dropna()
            rows.append({"pair": f"{c1} - {c2}", "metric": mt, "n_neurons": len(d),
                         "median_diff_sd": round(float(d.median()), 4), "iqr_lo": round(float(d.quantile(.25)), 4),
                         "iqr_hi": round(float(d.quantile(.75)), 4), "frac_first_higher": round(float((d > 0).mean()), 4),
                         "wilcoxon_p": p, "n_types_ge3": len(within),
                         "within_type_sign_agreement_median": round(float(within.median()), 4) if len(within) else np.nan,
                         "n_types_lr": len(lr),
                         "lr_same_sign_frac": round(float((np.sign(lr["left"]) == np.sign(lr["right"])).mean()), 4) if len(lr) else np.nan})
    S = pd.DataFrame(rows)
    S.to_csv(OUT_SUM, index=False)
    with pd.option_context("display.width", 220, "display.max_rows", 100):
        print(S.assign(wilcoxon_p=S.wilcoxon_p.map(lambda x: f"{x:.1e}")).to_string(index=False))
    print(f"wrote {OUT} and {OUT_SUM} ({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
