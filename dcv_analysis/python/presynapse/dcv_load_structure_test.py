#!/usr/bin/env python3
"""What structures a presynapse's DCV load beyond WHERE it sits: compartment, or partner?

For figure 6. Load is load_250 from compute_presynapse_dcv_load.py (FAFB).

Statistic: per neuron and grouping ("arm"), omega-squared (variance explained, bias-corrected for
the number of groups k) and its excess over a position-matched null. Each neuron's synapses are
split into spatial blocks by k-means on xyz (~40 synapses per block, 2-30 blocks) and the labels are
permuted WITHIN blocks, keeping where each label sits and destroying only the label-load link.
Do not go back to an F ratio (scales with 1/(k-1), so arms of different k are not comparable) or
raw omega-squared (every grouping is confounded with position along the arbour).

Arms: compartment; partner_type pooled and within axon / within dendrite only (so partner structure
cannot borrow the axon/dendrite contrast; ASB 2026-09-17); partner_neuron. Blocks are computed once
per neuron on all its synapses so every arm faces the same null.
Cohort: neurons with >= 100 own DCV detections, groups with >= 5 synapses, axon/dendrite synapses;
efferent neurons dropped (rule 17b, python/common/presyn_flow_rule.py; n neurons/types printed to stdout).

Inputs : data/fafb/fafb_783_presyn_dcv_load.parquet   (python/presynapse/compute_presynapse_dcv_load.py)
         data/fafb/fafb_783_meta.feather              (partner cell types)
Output : data/derived/presynapse/fafb_783_load_structure_ratios.csv (one row per neuron per arm)
Run    : python3 python/presynapse/dcv_load_structure_test.py
"""
import os
import sys
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common.presyn_flow_rule import drop_efferent, rule_line  # noqa: E402

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SYN = os.path.join(REPO, "data", "fafb", "fafb_783_presyn_dcv_load.parquet")
META = os.path.join(REPO, "data", "fafb", "fafb_783_meta.feather")
OUT = os.path.join(REPO, "data", "derived", "presynapse", "fafb_783_load_structure_ratios.csv")

MIN_DCV, MIN_PER_GROUP, MIN_GROUPS = 100, 5, 2
SYN_PER_BLOCK, MIN_BLOCKS, MAX_BLOCKS = 40, 2, 30
NPERM, SEED = 50, 20260910

for p in (SYN, META):
    if not os.path.exists(p):
        raise SystemExit(f"{p} is absent -- run its producer first; nothing is substituted.")

d = pd.read_parquet(SYN, columns=["pre", "post", "pre_label", "load_250", "n_dcv", "x", "y", "z"])
d = d[(d.n_dcv >= MIN_DCV) & (d.load_250 > 0) & d.pre_label.isin(["axon", "dendrite"])].copy()
d["yv"] = np.log10(d.load_250)
d["pre"] = d.pre.astype(str)
d["post"] = d.post.astype(str)
# Rule 17b (ASB 2026-11-19): efferent neurons leave out their own presynapses (axons outside the volume)
own = pd.read_feather(META, columns=["fafb_783_id", "cell_type"]).rename(columns={"fafb_783_id": "pre"})
own["pre"] = own.pre.astype(str)
d = d.merge(own.drop_duplicates("pre"), on="pre", how="left")
d, ex = drop_efferent(d, "fafb", id_col="pre")
d = d.drop(columns="cell_type")
print(rule_line([ex]))
print(f"synapses {len(d):,} over {d.pre.nunique():,} neurons with >= {MIN_DCV} own DCVs")

meta = pd.read_feather(META)
meta["post"] = meta.fafb_783_id.astype(str)
d = d.merge(meta[["post", "cell_type"]].drop_duplicates("post")
            .rename(columns={"cell_type": "partner_type"}), on="post", how="left")
d["partner_neuron"] = d.post
print(f"  {d.partner_type.notna().mean():.1%} of synapses have a named partner cell type")


def omega2(y, code, k, n):
    """omega^2 = (SS_between - (k-1) MS_within) / (SS_total + MS_within) for an integer grouping.

    Does not grow with k on noise. Negative values are KEPT: clipping would bias the null mean up
    and manufacture a positive excess.
    """
    gm = y.mean()
    cnt = np.bincount(code, minlength=k).astype(float)
    sm = np.bincount(code, weights=y, minlength=k)
    ok = cnt > 0
    mu = np.zeros(k)
    mu[ok] = sm[ok] / cnt[ok]
    ssb = float(((mu - gm) ** 2 * cnt).sum())
    sst = float(((y - gm) ** 2).sum())
    kk = int(ok.sum())
    if kk < 2 or n - kk <= 0 or sst <= 0:
        return np.nan
    msw = (sst - ssb) / (n - kk)
    return (ssb - (kk - 1) * msw) / (sst + msw)


def position_conditioned(y, code, k, block, rng):
    """(observed omega^2, excess over within-block permutations, z of that excess)."""
    n = len(y)
    obs = omega2(y, code, k, n)
    if not np.isfinite(obs):
        return np.nan, np.nan, np.nan
    # positions grouped by block, in original order; `order` re-draws from the same block
    base = np.argsort(block, kind="stable")
    nul = np.empty(NPERM)
    for i in range(NPERM):
        order = np.lexsort((rng.random(n), block))
        perm = np.empty(n, dtype=code.dtype)
        perm[base] = code[order]
        nul[i] = omega2(y, perm, k, n)
    m, s = float(np.nanmean(nul)), float(np.nanstd(nul, ddof=1))
    return obs, obs - m, (obs - m) / s if s > 0 else np.nan


rng = np.random.default_rng(SEED)
rows = []
for pre, g in d.groupby("pre", sort=False):
    n = len(g)
    xyz = g[["x", "y", "z"]].to_numpy(dtype=float)
    nb = int(np.clip(round(n / SYN_PER_BLOCK), MIN_BLOCKS, MAX_BLOCKS))
    if n <= nb:
        continue
    block = KMeans(n_clusters=nb, n_init=1, random_state=SEED).fit_predict(xyz)
    # arms; the within-compartment partner arms subset the SAME blocks (see the docstring)
    for arm, col, comp in (("compartment", "pre_label", None),
                           ("partner_type", "partner_type", None),
                           ("partner_type|axon", "partner_type", "axon"),
                           ("partner_type|dendrite", "partner_type", "dendrite"),
                           ("partner_neuron", "partner_neuron", None)):
        gg, bb = g, block
        if comp is not None:
            mc = (g.pre_label == comp).to_numpy()
            gg, bb = g[mc], block[mc]
        if col != "pre_label":
            m = gg[col].notna().to_numpy()
            gg, bb = gg[m], bb[m]
        if not len(gg):
            continue
        vc = gg[col].value_counts()
        keep = vc[vc >= MIN_PER_GROUP].index
        if len(keep) < MIN_GROUPS:
            continue
        m2 = gg[col].isin(keep).to_numpy()
        gg, bb = gg[m2], bb[m2]
        code, uq = pd.factorize(gg[col].to_numpy())
        obs, exc, z = position_conditioned(gg.yv.to_numpy(), code, len(uq), bb, rng)
        if np.isfinite(obs):
            rows.append((arm, pre, obs, exc, z, len(gg), len(uq), nb))

out = pd.DataFrame(rows, columns=["label", "pre", "omega2", "excess", "z", "n_syn",
                                  "n_groups", "n_blocks"])
out.to_csv(OUT, index=False)
for lab, g in out.groupby("label"):
    print(f"{lab:15s} n={len(g):6,}  median k {g.n_groups.median():5.0f}  "
          f"omega2 {g.omega2.median():7.4f}  excess {g.excess.median():+7.4f}  "
          f"z {g.z.median():+5.2f}  z>2 {100 * (g.z > 2).mean():.1f}%")
w = out.pivot_table(index="pre", columns="label", values="excess")
for arm in ("partner_type", "partner_neuron"):
    if arm in w and "compartment" in w:
        p = w[["compartment", arm]].dropna()
        from scipy.stats import wilcoxon
        st = wilcoxon(p[arm], p.compartment)
        print(f"paired {arm} vs compartment: n={len(p):,} median difference "
              f"{np.median(p[arm] - p.compartment):+.4f}, Wilcoxon p = {st.pvalue:.3g}")
print("wrote", os.path.relpath(OUT, REPO))
