#!/usr/bin/env python3
"""Does vesicle-appearance COMPOSITION separate DCV-rich neurons better than ABUNDANCE alone?

    ~/.conda/envs/dcvssl/bin/python python/dcv_appearance/composition_vs_abundance_auc.py [--write]

Source for a figure-2 Results sentence. Logistic-regression AUC (3-fold CV) for three feature
sets on BANC somata: the K=15 appearance-class shares, log10 detection count alone, and both.
Composition shares come from the same detections whose number is abundance, so the count-only
AUC is always reported beside composition's (without it the comparison is circular).

Label: default is each NEURON's own soma NP-DCV density (soma DCV density x its NP share) above the
BANC NP cut (comparable to the original claim, but not the paper's DCV-rich definition). --type-level
labels each neuron by its cell type's median soma NP-DCV density against the same cut (the paper's
definition), drops soma-out-of-volume neurons, and groups the CV folds by cell type.
CAVEAT: the NP share comes from the triage network's per-detection NP calls, which are themselves an
appearance read-out, so composition now enters the label as well as the features; the count-only
AUC beside it is the baseline, and the json says so.

Inputs: data/derived/dcv_appearance/appearance_class_neuron_shares.parquet, BANC soma density parquet,
data/derived/dcv_calls/np_dcv_soma_density_banc.csv.gz (per-nucleus NP share), BANC annotations (type-level only). Writes data/derived/dcv_appearance/composition_vs_abundance_auc_k15.json
(or ..._celltype.json) only with --write; default is compare-and-print.
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold, cross_val_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SHARES = os.path.join(REPO, "data", "derived", "dcv_appearance", "appearance_class_neuron_shares.parquet")
DENS = os.path.join(REPO, "data", "banc", "banc_888_soma_dcv_density_scores_v2.parquet")   # v2: the vintage the cut is fitted on
OUT = os.path.join(REPO, "data", "derived", "dcv_appearance", "composition_vs_abundance_auc_k15.json")
ANNO = os.path.join(REPO, "data", "banc", "banc_888_annotations_cache.feather")
NP_SHARE = os.path.join(REPO, "data", "derived", "dcv_calls", "np_dcv_soma_density_banc.csv.gz")
# Neurons without an in-volume soma are excluded here (the loaders do this, but this script
# reads the parquet directly).
# The NP cut, compared with soma NP-DCV density; read, never typed (a literal here went stale at 0.00599).
_TJ = json.load(open(os.path.join(REPO, "data", "thresholds", "peptidergic_threshold.json")))
if _TJ.get("density_metric") != "soma_np_dcv_density":
    sys.exit(f"FATAL: data/thresholds/peptidergic_threshold.json density_metric={_TJ.get('density_metric')!r}; the label compares "
             "soma NP-DCV density, so the cut must be fitted on it.")
BANC_THRESHOLD = float(_TJ["banc"])
K = 15
SEED = 42


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true", help="write the JSON (default: compare only)")
    ap.add_argument("--type-level", action="store_true",
                    help="label each neuron by its CELL TYPE's call (median density above the "
                         "threshold), which is the paper's actual definition of DCV-rich, and "
                         "cross-validate GROUPED BY cell type so a type cannot sit in train and "
                         "test at once. Without it the label is this neuron's own density, which "
                         "is what the original per-neuron claim used.")
    A = ap.parse_args()
    for p in (SHARES, DENS, NP_SHARE):
        if not os.path.exists(p):
            sys.exit(f"missing input: {p}")

    sh = pd.read_parquet(SHARES)
    de = pd.read_parquet(DENS)[["nucleus_id", "dcv_density_score", "soma_voxels"]]
    sh["nucleus_id"] = sh["nucleus_id"].astype(str)
    de["nucleus_id"] = de["nucleus_id"].astype(str)
    d = sh.merge(de, on="nucleus_id", how="inner")
    n_join = len(d)
    d = d[(d["soma_voxels"].fillna(0) > 0) & d["dcv_density_score"].notna() & (d["n_det"] > 0)]
    npd = pd.read_csv(NP_SHARE, usecols=["nucleus_id", "np_share"], dtype={"nucleus_id": str}).drop_duplicates("nucleus_id")
    d = d.merge(npd, on="nucleus_id", how="left")
    n_no_share = int(d["np_share"].isna().sum())
    if n_no_share:
        print(f"WARNING: {n_no_share:,} of {len(d):,} scored neurons have no NP share in "
              f"{os.path.relpath(NP_SHARE, REPO)}; dropped (their NP-DCV density is NA)")
    d = d[d["np_share"].notna()].copy()
    d["np_dcv_density"] = d["dcv_density_score"] * d["np_share"]

    groups = None
    if A.type_level:
        an = pd.read_feather(ANNO)[["nucleus_id", "cell_type", "super_class", "flow"]]
        an["nucleus_id"] = an["nucleus_id"].astype(str)
        d = d.merge(an, on="nucleus_id", how="inner")
        n_pre = len(d)
        d = d[d["flow"].fillna("") != "afferent"]   # rule of 2026-10-19: no-soma neurons by flow, not super_class
        d = d[d["cell_type"].notna() & (d["cell_type"].astype(str).str.len() > 0)]
        print(f"type-level: {n_pre:,} joined to annotations -> {len(d):,} after dropping "
              f"soma-out-of-volume (sensory / afferent) and unnamed types")
        med = d.groupby("cell_type")["np_dcv_density"].transform("median")   # type median NP-DCV density vs the NP cut
        y = (med > BANC_THRESHOLD).astype(int).values
        groups = d["cell_type"].to_numpy()
        print(f"            {d['cell_type'].nunique():,} cell types; "
              f"{int(pd.Series(y).groupby(groups).first().sum()):,} of them DCV-rich")
    else:
        y = (d["np_dcv_density"] > BANC_THRESHOLD).astype(int).values   # NP-DCV density vs the NP cut
    if y.sum() == 0 or y.sum() == len(y):
        sys.exit("FATAL: the threshold puts every neuron in one class; check banc_threshold.")

    cols = [f"class_share_{i}" for i in range(K)]
    Xc = d[cols].to_numpy(dtype=float)
    Xn = np.log10(d["n_det"].to_numpy(dtype=float) + 1.0).reshape(-1, 1)
    # Type-level arm MUST group folds by cell type: every neuron of a type shares a label, so an
    # ungrouped split lets the model recognise the type, inflating the richer feature set most.
    cv = (StratifiedGroupKFold(3, shuffle=True, random_state=SEED) if groups is not None
          else StratifiedKFold(3, shuffle=True, random_state=SEED))

    def auc(X):
        m = make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000))
        s = cross_val_score(m, X, y, cv=cv, groups=groups, scoring="roc_auc")
        return float(s.mean()), [float(v) for v in s]

    a_c, f_c = auc(Xc)
    a_n, f_n = auc(Xn)
    a_b, f_b = auc(np.hstack([Xc, Xn]))
    rho = float(pd.Series(d["n_det"]).corr(pd.Series(d["dcv_density_score"]), method="spearman"))

    print(f"joined {n_join:,}; scored {len(d):,}; DCV-rich {int(y.sum()):,} ({y.mean()*100:.1f}%)")
    print(f"  K={K} composition alone      AUC {a_c:.4f}")
    print(f"  log10 detection count alone  AUC {a_n:.4f}   <- the baseline that decides it")
    print(f"  composition + count          AUC {a_b:.4f}")
    print(f"  composition - count          {a_c - a_n:+.4f}")
    print(f"  spearman(n_det, density)     {rho:.3f}")

    blob = {
        "k": K, "seed": SEED, "label_level": "cell_type" if A.type_level else "neuron",
        "cv_grouped_by_cell_type": groups is not None, "cv": "3-fold stratified", "model": "logistic regression, standardised",
        "banc_threshold": BANC_THRESHOLD, "density_metric": "soma_np_dcv_density", "n_no_np_share": n_no_share,
        "n_joined": n_join, "n_scored": int(len(d)),
        "n_rich": int(y.sum()), "rich_frac": float(y.mean()),
        "auc_composition": a_c, "auc_count": a_n, "auc_composition_plus_count": a_b,
        "auc_folds": {"composition": f_c, "count": f_n, "composition_plus_count": f_b},
        "composition_minus_count": a_c - a_n,
        "spearman_ndet_density": rho,
        "label_caveat": (("y is the paper's CELL-TYPE call: type median soma NP-DCV density above the NP cut. "
                          if A.type_level else
                          "y is a PER-NEURON application of the NP cut to the neuron's own soma NP-DCV density, matching "
                          "the original per-neuron claim, not the paper's cell-type call. ")
                         + "The NP share is an appearance read-out (triage network), so composition enters the label too."),
        "inputs": [os.path.relpath(SHARES, REPO), os.path.relpath(DENS, REPO), os.path.relpath(NP_SHARE, REPO),
                   "data/thresholds/peptidergic_threshold.json"],
    }
    out = OUT.replace(".json", "_celltype.json") if A.type_level else OUT
    if A.write:
        with open(out, "w") as fh:
            json.dump(blob, fh, indent=1)
        print(f"wrote {os.path.relpath(out, REPO)}")
    else:
        print("(compare only -- pass --write to update the JSON)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
