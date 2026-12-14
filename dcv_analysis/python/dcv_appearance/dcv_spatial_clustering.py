#!/usr/bin/env python3
"""Do DCVs cluster in space, and do they cluster AT PRESYNAPSES? (FAFB, cell-model detections)

DCVs and presynapses both concentrate in axons, so a naive DCV-to-synapse distance test is
positive whatever the truth. Instead, WITHIN each neuron, compare each DCV's distance to the
nearest PREsynapse against the nearest POSTsynapse, with both marker sets subsampled to a common
count (nearest distance falls with marker count). Same arbour, so geometry and detection
sensitivity cancel. Presynaptic targeting predicts d_pre < d_post; mere co-location predicts equal.
Repeated within the axon only (both marker sets axonal).

Clustering: number of other DCVs within CLUSTER_NM of each DCV, compared between a neuron's own
DCVs nearer vs farther than its median presynapse distance; then within the axon (a DCV is
"axonal" if its nearest synapse is axon-labelled -- a proxy), and the controlled contrast:
crowding near axonal PRE- vs near axonal POSTsynapses, count-matched. Equality there means
clustering tracks cable density, not release sites.

Per-neuron statistics are ratios, tested by a sign test (raw-distance signed-rank is printed but
is dominated by arbour scale). The soma model is useless here: its detections sit in the soma.

  python3 python/dcv_appearance/dcv_spatial_clustering.py [--n 150]

Inputs: cell-DCV table via cell_dcv_source.py, data/fafb/fafb_783_synapses.parquet,
data/derived/presynapse/fafb_783_dcv_synapse_segregation.csv (neuron list).
OUTPUT  data/fafb/fafb_783_dcv_synapse_clustering.csv   per-neuron distances + cluster stats
"""
from __future__ import annotations
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import argparse
import os
import sys

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# Resolved via python/common/cell_dcv_source.py (v2 export only).
# Crowding columns are detection COUNTS, so they scale with detector sensitivity and are not
# comparable across detector models; distance ratios are.
from common import cell_dcv_source as _cds
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check
DCV = _cds.path()
SYN = os.path.join(REPO, "data", "fafb", "fafb_783_synapses.parquet")
OUT = os.path.join(REPO, "data", "fafb", "fafb_783_dcv_synapse_clustering.csv")

RNG = np.random.default_rng(1)
N_SUB = 40          # subsample draws for count-matching
MIN_DCV = 30        # per neuron
MIN_SYN = 30        # per marker type, per neuron
CLUSTER_NM = 500.0  # neighbourhood radius for the local-density/cluster statistic


def _knn_dist(pts: np.ndarray, ref: np.ndarray) -> np.ndarray:
    """Nearest-neighbour distance from each of `pts` to any of `ref`, brute force in blocks
    (per-neuron n is at most a few thousand)."""
    out = np.empty(len(pts), dtype=np.float32)
    B = 2048
    for i in range(0, len(pts), B):
        d = np.linalg.norm(pts[i:i + B, None, :] - ref[None, :, :], axis=2)
        out[i:i + B] = d.min(axis=1)
    return out


def matched_nn(dcv: np.ndarray, pre: np.ndarray, post: np.ndarray):
    """Median DCV->nearest-marker distance for pre and post, subsampled to a COMMON count.

    Returns (d_pre, d_post, n_used), averaged over N_SUB subsamples."""
    n = min(len(pre), len(post))
    if n < MIN_SYN:
        return np.nan, np.nan, 0
    dp, dq = [], []
    for _ in range(N_SUB):
        dp.append(np.median(_knn_dist(dcv, pre[RNG.choice(len(pre), n, replace=False)])))
        dq.append(np.median(_knn_dist(dcv, post[RNG.choice(len(post), n, replace=False)])))
    return float(np.mean(dp)), float(np.mean(dq)), n


def main(n_neurons: int) -> int:
    for p in (DCV, SYN):
        if not os.path.exists(p):
            sys.exit(f"missing {p}")
    import pyarrow.parquet as pq

    # Pick the neurons first, so neither big file is ever fully materialised.
    seg = os.path.join(REPO, "data", "derived", "presynapse", "fafb_783_dcv_synapse_segregation.csv")
    if not os.path.exists(seg):
        sys.exit(f"missing {seg} -- it supplies the DCV-rich neuron list")
    cand = pd.read_csv(seg, dtype={"id": str})
    cand = cand.loc[cand["n_syn_out"].fillna(0) >= MIN_SYN]
    cand = cand.sort_values("soma_dcv_density", ascending=False).head(n_neurons)
    want = set(cand["id"])
    print(f"{len(want)} candidate neurons (DCV-rich, >= {MIN_SYN} output synapses)")

    print("reading DCV detections (streaming) ...")
    # Stream record batches and filter IN ARROW (pc.is_in): the table has ~142M rows with x/y/z
    # stored as strings, so converting to pandas before filtering exhausts memory.
    # The v2 parquet has int32 x/y/z and keys on string root_783.
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.dataset as ds
    fmt = "parquet" if DCV.endswith(".parquet") else "feather"
    dset = ds.dataset(DCV, format=fmt)
    want_arr = pa.array(sorted(want), type=dset.schema.field("root_783").type)
    keep = [b for b in dset.to_batches(columns=["root_783", "x", "y", "z"],
                                        filter=pc.field("root_783").isin(want_arr)) if b.num_rows]
    keep = [pa.Table.from_batches([b]) for b in keep]
    if not keep:
        sys.exit("no detections matched the candidate neurons -- check the root-id join, "
                 "NOT a null result")
    dcv = pa.concat_tables(keep).to_pandas().rename(columns={"root_783": "root_id"})
    dcv["root_id"] = dcv["root_id"].astype(str)
    for c in "xyz":
        dcv[c] = pd.to_numeric(dcv[c], errors="coerce")
    dcv = dcv.dropna(subset=["x", "y", "z"])
    print(f"  {len(dcv):,} detections on {dcv['root_id'].nunique()} of {len(want)} neurons")

    print("reading synapses ...")
    syn = pq.read_table(pinned_input(SYN), columns=["pre", "post", "x", "y", "z",
                                      "pre_label", "post_label"]).to_pandas()
    syn["pre"] = syn["pre"].astype(str)
    syn["post"] = syn["post"].astype(str)

    rows = []
    for rid, g in dcv.groupby("root_id"):
        if len(g) < MIN_DCV:
            continue
        sp = syn.loc[syn["pre"] == rid]
        sq = syn.loc[syn["post"] == rid]
        P = sp[["x", "y", "z"]].to_numpy(np.float32)
        Q = sq[["x", "y", "z"]].to_numpy(np.float32)
        if len(P) < MIN_SYN or len(Q) < MIN_SYN:
            continue
        # within-axon test: both marker sets axonal, so "DCVs are merely axonal" predicts 1.0
        Pa = sp.loc[sp["pre_label"] == "axon", ["x", "y", "z"]].to_numpy(np.float32)
        Qa = sq.loc[sq["post_label"] == "axon", ["x", "y", "z"]].to_numpy(np.float32)
        d_pre_ax, d_post_ax, n_ax = (matched_nn(g[["x", "y", "z"]].to_numpy(np.float32), Pa, Qa)
                                     if min(len(Pa), len(Qa)) >= MIN_SYN
                                     else (np.nan, np.nan, 0))
        D = g[["x", "y", "z"]].to_numpy(np.float32)
        d_pre, d_post, n_used = matched_nn(D, P, Q)
        if not np.isfinite(d_pre):
            continue
        # crowding: other DCVs within CLUSTER_NM, for DCVs either side of this neuron's median
        # distance to its presynapses
        self_d = _knn_dist(D, P)
        near = self_d <= np.median(self_d)
        crowd = np.array([np.sum(np.linalg.norm(D - p, axis=1) <= CLUSTER_NM) - 1 for p in D])

        # within-axon crowding; a DCV is called axonal if its nearest synapse of any type is
        # axon-labelled (a proxy: detections carry no compartment)
        crowd_ax_near = crowd_ax_far = np.nan
        crowd_ax_nearpre = crowd_ax_nearpost = np.nan
        n_ax_dcv = 0
        if len(Pa) >= MIN_SYN:
            all_syn = np.vstack([P, Q])
            all_is_ax = np.concatenate([
                (sp["pre_label"] == "axon").to_numpy(), (sq["post_label"] == "axon").to_numpy()])
            nearest = np.array([np.argmin(np.linalg.norm(all_syn - d0, axis=1)) for d0 in D])
            is_ax_dcv = all_is_ax[nearest]
            n_ax_dcv = int(is_ax_dcv.sum())
            if n_ax_dcv >= MIN_DCV:
                Dax = D[is_ax_dcv]
                dax = _knn_dist(Dax, Pa)
                nax = dax <= np.median(dax)
                cax = crowd[is_ax_dcv]
                if nax.sum() and (~nax).sum():
                    crowd_ax_near = float(cax[nax].mean())
                    crowd_ax_far = float(cax[~nax].mean())
                # controlled contrast: crowding near axonal PRE vs near axonal POSTsynapses,
                # count-matched (near-vs-far alone is confounded: boutons are crowded and presynaptic)
                if len(Qa) >= MIN_SYN:
                    k = min(len(Pa), len(Qa))
                    cp, cq = [], []
                    for _ in range(10):
                        dp_ = _knn_dist(Dax, Pa[RNG.choice(len(Pa), k, replace=False)])
                        dq_ = _knn_dist(Dax, Qa[RNG.choice(len(Qa), k, replace=False)])
                        mp, mq = dp_ <= np.median(dp_), dq_ <= np.median(dq_)
                        if mp.sum() and mq.sum():
                            cp.append(cax[mp].mean())
                            cq.append(cax[mq].mean())
                    if cp:
                        crowd_ax_nearpre = float(np.mean(cp))
                        crowd_ax_nearpost = float(np.mean(cq))
        rows.append(dict(
            root_id=rid, n_dcv=len(g), n_pre=len(P), n_post=len(Q), n_matched=n_used,
            d_pre_nm=d_pre, d_post_nm=d_post, ratio=d_pre / d_post,
            n_axon_matched=n_ax, d_pre_axon_nm=d_pre_ax, d_post_axon_nm=d_post_ax,
            ratio_axon=(d_pre_ax / d_post_ax) if n_ax else np.nan,
            n_axon_dcv=n_ax_dcv,
            crowd_near_pre_axon=crowd_ax_near, crowd_far_pre_axon=crowd_ax_far,
            crowd_axon_nearpre=crowd_ax_nearpre, crowd_axon_nearpost=crowd_ax_nearpost,
            crowd_near_pre=float(crowd[near].mean()),
            crowd_far_pre=float(crowd[~near].mean()) if (~near).sum() else np.nan))
        if len(rows) % 25 == 0:
            print(f"  {len(rows)} neurons done")

    if not rows:
        sys.exit("no neuron met the thresholds -- nothing computed, and NOT reported as a null")
    d = pd.DataFrame(rows)
    d.to_csv(OUT, index=False)

    med = float(np.median(d["ratio"]))
    from scipy.stats import binomtest, wilcoxon
    # Test the per-neuron RATIO (sign test; signed-rank on log ratio as companion). A signed-rank
    # on raw distances is dominated by arbour scale; it is printed, labelled, for comparison.
    n_pre = int((d["ratio"] < 1).sum())
    p_sign = binomtest(n_pre, len(d), 0.5).pvalue
    p_logratio = wilcoxon(np.log(d["ratio"]))[1]
    p_rawdist = wilcoxon(d["d_pre_nm"], d["d_post_nm"])[1]
    print(f"\n{len(d)} neurons")
    print(f"  median DCV->presyn  {np.median(d['d_pre_nm']):>9,.0f} nm")
    print(f"  median DCV->postsyn {np.median(d['d_post_nm']):>9,.0f} nm  (count-matched)")
    print(f"  median ratio pre/post = {med:.3f}   IQR {d['ratio'].quantile(.25):.3f}"
          f"-{d['ratio'].quantile(.75):.3f}   range {d['ratio'].min():.3f}-{d['ratio'].max():.3f}")
    print(f"  PRE-biased in {n_pre}/{len(d)} neurons ({100 * n_pre / len(d):.0f}%)   "
          f"sign test P = {p_sign:.4g}   signed-rank on log ratio P = {p_logratio:.4g}")
    print(f"  (signed-rank on RAW distances P = {p_rawdist:.4g} -- scale-dominated, "
          "reported only so the discrepancy is visible)")
    print("  A ratio near 1.0 would mean DCVs are near synapses generally, i.e. co-location, "
          "NOT presynaptic targeting.")
    ax = d.dropna(subset=["ratio_axon"])
    if len(ax) >= 10:
        n_ax_pre = int((ax["ratio_axon"] < 1).sum())
        print(f"  WITHIN AXON ONLY (both marker sets in the axon, so compartment geometry "
              f"cannot explain it):")
        print(f"    n = {len(ax)} neurons; median ratio {ax['ratio_axon'].median():.3f}; "
              f"pre-biased {n_ax_pre}/{len(ax)} ({100 * n_ax_pre / len(ax):.0f}%); "
              f"sign P = {binomtest(n_ax_pre, len(ax), 0.5).pvalue:.3g}")
        print("    A return to ~1.0 here would mean the whole-neuron effect was just "
              "'DCVs are axonal'.")
    else:
        print(f"  WITHIN AXON ONLY: only {len(ax)} neurons had >= {MIN_SYN} axonal markers of "
              "BOTH types -- too few to test, NOT a null result.")
    cx = d.dropna(subset=["crowd_near_pre_axon", "crowd_far_pre_axon"])
    if len(cx) >= 10:
        nc_ax = int((cx["crowd_near_pre_axon"] > cx["crowd_far_pre_axon"]).sum())
        print(f"  WITHIN-AXON CROWDING (axonal DCVs only, split on distance to AXONAL "
              f"presynapses): {cx['crowd_near_pre_axon'].mean():.2f} near vs "
              f"{cx['crowd_far_pre_axon'].mean():.2f} far; higher near pre in {nc_ax}/{len(cx)} "
              f"({100 * nc_ax / len(cx):.0f}%); sign P = "
              f"{binomtest(nc_ax, len(cx), 0.5).pvalue:.3g}")
    else:
        print(f"  WITHIN-AXON CROWDING: only {len(cx)} neurons usable -- too few, NOT a null.")
    pp = d.dropna(subset=["crowd_axon_nearpre", "crowd_axon_nearpost"])
    if len(pp) >= 10:
        n_pp = int((pp["crowd_axon_nearpre"] > pp["crowd_axon_nearpost"]).sum())
        print(f"  *** WITHIN-AXON CROWDING, PRE vs POST (the controlled contrast): "
              f"{pp['crowd_axon_nearpre'].mean():.2f} near-pre vs "
              f"{pp['crowd_axon_nearpost'].mean():.2f} near-post; "
              f"higher near pre in {n_pp}/{len(pp)} ({100 * n_pp / len(pp):.0f}%); "
              f"sign P = {binomtest(n_pp, len(pp), 0.5).pvalue:.3g}")
        print("      Equality here means DCV clustering tracks CABLE DENSITY, not release "
              "sites, and the near-vs-far figure above is uninterpretable on its own.")
    else:
        print(f"  WITHIN-AXON CROWDING PRE vs POST: only {len(pp)} neurons usable -- NOT a null.")
    n_crowd = int((d["crowd_near_pre"] > d["crowd_far_pre"]).sum())
    print(f"  crowding within {CLUSTER_NM:.0f} nm: {d['crowd_near_pre'].mean():.2f} near pre "
          f"vs {d['crowd_far_pre'].mean():.2f} far; higher near pre in {n_crowd}/{len(d)} "
          f"neurons ({100 * n_crowd / len(d):.0f}%, chance = 50%)")
    print(f"\nwrote {os.path.relpath(OUT, REPO)}")
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=150)
    raise SystemExit(main(ap.parse_args().n))
