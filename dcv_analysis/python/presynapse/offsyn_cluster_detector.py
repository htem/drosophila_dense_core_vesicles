#!/usr/bin/env python3
"""A5: how robust is the off-synapse DCV pool, and are its 'clusters' more than a placement artefact?

Two analyses in one pass over the 6,944-neuron FAFB cell-DCV cohort.

(1) OFF-SYNAPSE CUTOFF SWEEP. The manuscript's "35% more than a micron from any presynapse"
    (`cell_dcv_extrasynaptic_frac`, from R/figures/panels_dcv_extrasynaptic_clusters.R) uses
    EUCLIDEAN distance from each v2 cell DCV to the nearest own presynapse, pooled over the cohort.
    The Methods say GEODESIC, so both are computed: Euclidean on all 6,944 neurons, geodesic on the
    4,174 with a compartment-labelled SWC (presynapses snapped to nearest node). Cutoffs 0.5, 1,
    2 um; overall, axon (label 2), dendrite (label 3). Neuron-level bootstrap (2,000 draws).
    Only the export's `low_purity` flag is available locally as a quality label (appearance kinds are on O2).

(2) CLUSTER DETECTOR AND RANDOM-PLACEMENT NULL. The detector behind data/derived/fig4_hotspot_*.csv,
    as described in data/derived/review_fig4_transit.md (section 1.1). Soma excluded (cable and DCVs within 5 um geodesic of the SWC root); neurons need
    >= 20 own presynapses and >= 100 DCVs. A DCV is 'hot' when its 5 um voxel holds > 3x the
    expected count, expectation = cable VOLUME within the DCV's soma-distance stratum (8 equal-cable
    strata), stratum totals pinned to observed. Each DCV
    takes the voxel and stratum of its NEAREST cable point (cable cut into <= 0.25 um pieces).

    Nulls re-place each neuron's off-synapse pool on its own soma-excluded cable (stratum counts
    kept) and re-run the identical detector. Placement weights:
      len_all   uniform per unit length, all cable
      vol_all   r^2 x length, all cable (the detector's own expectation; should give ~0)
      len_elig  uniform per length, cable > 1 um Euclidean from every own presynapse
      vol_elig  r^2-weighted, eligible cable
      cal_elig  eligible cable weighted by the neuron's observed off-synapse density per length in
                ten radius bins, so the measured calibre dependence is kept exactly
    `elig` is the fair null for an off-synapse pool, which by definition cannot sit within 1 um of
    a presynapse. Cluster-vs-rest properties (radius, zero-traffic cable, distance to nearest own
    postsynapse, compartment) are measured identically for observed and null.

Writes data/derived/offsyn_cutoff_{per_neuron,sweep}.csv, data/derived/offsyn_cluster_null_{per_neuron,summary}.csv,
data/derived/offsyn_cluster_properties_obs_vs_null.csv, data/derived/presynapse/offsyn_llnv_example_<root>_{cable,dcv}.csv.gz.

Run (~64 GB, 10 cores):  python3 python/presynapse/offsyn_cluster_detector.py [--limit N] [--procs 10]
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))   # python/, for the shared packages
from common.fork_safe import fork_pool   # stops on macOS unless BLAS is single-threaded (Accelerate + fork deadlocks)
import argparse
import os
import sys
import time
import multiprocessing as mp

import numpy as np
import pandas as pd
import pyarrow.compute as pc
import pyarrow.dataset as ds
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree
from scipy.stats import wilcoxon
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# the NP-only FAFB table: env A5_DET (O2 script npdcv/run_all.sh passes np_dcv_table("fafb"), the triage NP-DCV call), else the
# checkout's table, which is NP-only only inside a run worktree that links it (O2 script fig3_np_rebuild.sh)
DET = os.environ.get("A5_DET") or os.path.join(REPO, "data/fafb/fafb_783_cell_dcv_v2_detections.parquet")
SYN = os.path.join(REPO, "data/fafb/fafb_783_synapses.parquet")
REF = os.path.join(REPO, "data/derived/presynapse/cell_dcv_extrasynaptic_per_neuron.csv")
SWC = os.path.join(REPO, "data/fafb/swc_cache")
META = os.path.join(REPO, "data/fafb/fafb_783_meta.feather")
RV = os.path.join(REPO, "data/derived")
CUTS = (500.0, 1000.0, 2000.0)
EXTRA_NM = 1000.0
PERI_UM = 5.0
# Soma exclusion for the CLUSTER DETECTOR. The geodesic PERI_UM alone
# misses large somata: a DCV inside the soma maps to its nearest skeleton node, which can lie > 5 um along the
# neurite, so a neurosecretory or clock soma's dense DCVs would count as arbour cargo and be called clustered
# (l_NSC_CRZ 0.42-0.64 -> 0.08-0.16 once removed; EPG unchanged). DCVs and cable within SOMA_EUC_UM
# Euclidean of the SWC root (the soma centre, 0.1-4 um from soma_x/y/z) are therefore excluded as well. The
# off-synapse sweep columns (peri5, *_np) keep the geodesic rule only.
SOMA_EUC_UM = 10.0
VOX_NM = 5000.0
HOT_X = 3.0
N_STRATA = 8
PIECE_UM = 0.25
NULLS = ("len_all", "vol_all", "len_elig", "vol_elig", "cal_elig")
N_REP = 3
MIN_PRE, MIN_DCV = 20, 100
COMP = {2: "axon", 3: "dendrite", 4: "trunk", 7: "trunk"}
LLNV_TYPE = "l-LNv"
_G = {}


def read_swc(path):
    w = np.loadtxt(path, comments="#", ndmin=2)
    from common.swc_prune import prune_table                # DCV_TWIG_PRUNE_UM: short terminal twigs off at the read
    w = prune_table(w)
    node, lab, xyz, rad, par = (w[:, 0].astype(np.int64), w[:, 1].astype(int), w[:, 2:5],
                                w[:, 5].astype(float), w[:, 6].astype(np.int64))
    idx = {n: i for i, n in enumerate(node)}
    pi = np.array([idx.get(p, -1) for p in par])
    roots = np.where(pi < 0)[0]
    if len(roots) != 1:
        raise ValueError(f"{len(roots)} roots")
    return lab, xyz, rad, pi, roots[0]


def tree_graph(xyz, pi):
    ch = np.where(pi >= 0)[0]
    L = np.linalg.norm(xyz[ch] - xyz[pi[ch]], axis=1) / 1000.0
    n = len(xyz)
    return csr_matrix((np.r_[L, L], (np.r_[ch, pi[ch]], np.r_[pi[ch], ch])), shape=(n, n)), ch, L


def subtree_counts(pi, root, counts):
    """counts[i] = presynapses snapped to node i; returns presynapses in each node's subtree."""
    n = len(pi)
    # topological order root -> leaves by BFS over children
    kids = [[] for _ in range(n)]
    for i, p in enumerate(pi):
        if p >= 0:
            kids[p].append(i)
    order, stack = [], [root]
    while stack:
        v = stack.pop()
        order.append(v)
        stack.extend(kids[v])
    acc = counts.astype(np.int64).copy()
    for v in reversed(order):
        if pi[v] >= 0:
            acc[pi[v]] += acc[v]
    return acc


def densify(xyz, rad, pi, ch, geo, traffic, lab):
    """Split each child->parent edge into pieces of <= PIECE_UM; return piece table."""
    a, b = xyz[ch], xyz[pi[ch]]
    L = np.linalg.norm(a - b, axis=1) / 1000.0
    k = np.maximum(1, np.ceil(L / PIECE_UM).astype(int))
    e = np.repeat(np.arange(len(ch)), k)
    j = np.arange(len(e)) - np.repeat(np.cumsum(k) - k, k)
    t = (j + 0.5) / k[e]
    P = a[e] + (b[e] - a[e]) * t[:, None]
    r = rad[ch][e] + (rad[pi[ch]][e] - rad[ch][e]) * t
    r = np.maximum(r, 10.0)
    ln = L[e] / k[e]
    g = geo[ch][e] + (geo[pi[ch]][e] - geo[ch][e]) * t
    return dict(xyz=P, r=r, len=ln, geo=g, traffic=traffic[ch][e], lab=lab[ch][e])


def strata_of(geo, ln, keep):
    """N_STRATA equal-cable strata on geodesic distance from soma, over kept pieces."""
    o = np.argsort(geo[keep])
    cum = np.cumsum(ln[keep][o])
    edges = np.interp(np.linspace(0, cum[-1], N_STRATA + 1)[1:-1], cum, geo[keep][o])
    return np.searchsorted(edges, geo, side="right")


def detector(piece_idx, vox, strat, vol):
    """Hot flag per point. piece_idx: point -> cable piece. Expectation per (voxel) =
    sum_s N_s * V(v,s)/V(s); hot when O_v > HOT_X * E_v."""
    nv = vox.max() + 1
    Vs = np.bincount(strat, weights=vol, minlength=N_STRATA)
    Ns = np.bincount(strat[piece_idx], minlength=N_STRATA).astype(float)
    w = np.where(Vs[strat] > 0, vol * Ns[strat] / np.where(Vs[strat] > 0, Vs[strat], 1), 0.0)
    E = np.bincount(vox, weights=w, minlength=nv)
    O = np.bincount(vox[piece_idx], minlength=nv)
    hotv = O > HOT_X * E
    return hotv[vox[piece_idx]], int(hotv[O > 0].sum())


PROP_NAMES = ("radius_nm", "zero_traffic", "d_post_nm", "axon", "dendrite", "geo_um",
              "traffic_frac", "d_pre_nm", "trunk")


def PROPS(pc_):
    """(name, per-cable-piece value, med|frac): the nine rows of data/derived/fig4_hotspot_characterisation.csv,
    from the observed arm."""
    return (("radius_nm", pc_["r"], "med"), ("zero_traffic", pc_["traffic"] == 0, "frac"),
            ("d_post_nm", pc_["d_post"], "med"), ("axon", pc_["lab"] == 2, "frac"),
            ("dendrite", pc_["lab"] == 3, "frac"), ("geo_um", pc_["geo"], "med"),
            ("traffic_frac", pc_["traffic_frac"], "med"), ("d_pre_nm", pc_["d_pre"], "med"),
            ("trunk", np.isin(pc_["lab"], (4, 7)), "frac"))


def props(hot, pidx, pc_):
    """Median/fraction contrasts cluster vs rest of pool."""
    if hot.sum() < 5 or (~hot).sum() < 5:
        return None
    out = {}
    for name, v, kind in PROPS(pc_):
        x = v[pidx]
        f = np.median if kind == "med" else np.mean
        out[f"{name}_hot"] = float(f(x[hot]))
        out[f"{name}_rest"] = float(f(x[~hot]))
    return out


def _one(rid):
    D = _G["dcv"].get(rid)
    S = _G["pre"].get(rid)
    Pq = _G["post"].get(rid)
    row = {"root_783": rid, "n_dcv": 0 if D is None else len(D)}
    if D is None or S is None or len(S) == 0:
        row["status"] = "no dcv or presynapses"
        return row, None, None
    lp = _G["lowp"][rid]
    d2p = cKDTree(S).query(D, k=1)[0]
    row["n_pre"] = len(S)
    row["n_lowpurity"] = int(lp.sum())
    for c in CUTS:
        row[f"euc_all_off_{int(c)}"] = int((d2p > c).sum())
        row[f"euc_all_off_{int(c)}_pure"] = int(((d2p > c) & ~lp).sum())
    row["n_pure"] = int((~lp).sum())
    swc = os.path.join(SWC, rid + ".swc")
    if not os.path.exists(swc):
        row["status"] = "ok_noswc"
        return row, None, None
    try:
        lab, xyz, rad, pi, root = read_swc(swc)
    except Exception as e:
        row["status"] = f"swc: {e}"
        return row, None, None
    G, ch, L = tree_graph(xyz, pi)
    geo = dijkstra(G, directed=False, indices=root)
    ntree = cKDTree(xyz)
    nd, ni = ntree.query(D, k=1)
    _, si = ntree.query(S, k=1)
    dpre_node = dijkstra(G, directed=False, indices=np.unique(si), min_only=True)
    g2p = dpre_node[ni] * 1000.0
    comp = lab[ni]
    peri = geo[ni] <= PERI_UM
    row.update(status="ok", med_dcv_node_nm=float(np.median(nd)), n_nodes=len(xyz),
               cable_um=float(L.sum()))
    for cname, m in (("all", np.ones(len(D), bool)), ("axon", comp == 2), ("dendrite", comp == 3),
                     ("trunk", np.isin(comp, (4, 7))), ("peri5", peri),
                     ("axon_np", (comp == 2) & ~peri), ("dendrite_np", (comp == 3) & ~peri)):
        row[f"n_{cname}"] = int(m.sum())
        row[f"n_{cname}_pure"] = int((m & ~lp).sum())
        for c in CUTS:
            row[f"euc_{cname}_off_{int(c)}"] = int((m & (d2p > c)).sum())
            row[f"geo_{cname}_off_{int(c)}"] = int((m & (g2p > c)).sum())
            row[f"euc_{cname}_off_{int(c)}_pure"] = int((m & (d2p > c) & ~lp).sum())
    # ------------------------------------------------------------------ cluster detector
    if len(S) < MIN_PRE or len(D) < MIN_DCV:
        return row, None, None
    cnt = np.bincount(si, minlength=len(xyz))
    traffic = subtree_counts(pi, root, cnt)
    pcs = densify(xyz, rad, pi, ch, geo, traffic, lab)
    soma_xyz = xyz[root]
    keep = (pcs["geo"] > PERI_UM) & (np.linalg.norm(pcs["xyz"] - soma_xyz, axis=1) / 1000.0 > SOMA_EUC_UM)
    peri_c = peri | (np.linalg.norm(D - soma_xyz, axis=1) / 1000.0 <= SOMA_EUC_UM)
    if keep.sum() < 50:
        return row, None, None
    pc_ = {k: v[keep] for k, v in pcs.items()}
    pc_["vol"] = np.pi * pc_["r"] ** 2 * pc_["len"]
    pc_["d_pre"] = cKDTree(S).query(pc_["xyz"], k=1)[0]
    pc_["traffic_frac"] = pc_["traffic"] / len(S)   # share of the neuron's own presynapses distal to the piece
    pc_["d_post"] = (cKDTree(Pq).query(pc_["xyz"], k=1)[0] if Pq is not None and len(Pq)
                     else np.full(len(pc_["r"]), np.nan))
    strat = strata_of(pc_["geo"], pc_["len"], np.ones(len(pc_["geo"]), bool))
    vox_xyz = np.floor(pc_["xyz"] / VOX_NM).astype(np.int64)
    _, vox = np.unique(vox_xyz, axis=0, return_inverse=True)
    vox = vox.ravel()
    ptree = cKDTree(pc_["xyz"])
    arb = ~peri_c                                   # arbour DCVs (soma-excluded, geodesic and Euclidean)
    pool = arb & (d2p > EXTRA_NM)
    pidx = ptree.query(D[pool], k=1)[1]
    hot, nhv = detector(pidx, vox, strat, pc_["vol"])
    # --edge (soma-edge sensitivity): the detector runs unchanged, then the clustered share is counted
    # only over pool DCVs (observed) and placed vesicles (nulls) beyond EDGE_UM Euclidean of the soma centre.
    # Adds *_edge columns; every other column is unchanged.
    edge_um = _G.get("edge_um", 0.0)
    if edge_um > 0:
        far_pool = np.linalg.norm(D[pool] - soma_xyz, axis=1) / 1000.0 > edge_um
        far_pc = np.linalg.norm(pc_["xyz"] - soma_xyz, axis=1) / 1000.0 > edge_um
        row.update(n_pool_edge=int(far_pool.sum()), n_hot_edge=int(hot[far_pool].sum()),
                   hot_share_edge=float(hot[far_pool].mean()) if far_pool.any() else np.nan)
    row.update(n_arbour=int(arb.sum()), n_pool=int(pool.sum()), n_hot=int(hot.sum()),
               hot_share=float(hot.mean()) if len(hot) else np.nan,
               hot_index=float(hot.sum() / max(arb.sum(), 1)), n_hot_vox=nhv,
               n_pool_pure=int((pool & ~lp).sum()))
    # purity-filtered pool through the same detector
    pidx_p = ptree.query(D[pool & ~lp], k=1)[1]
    if len(pidx_p) >= 10:
        hp, _ = detector(pidx_p, vox, strat, pc_["vol"])
        row["hot_share_pure"] = float(hp.mean())
    prow = []
    p = props(hot, pidx, pc_)
    if p:
        prow.append(dict(root_783=rid, arm="observed", rep=0, **p))
    # nulls
    elig = pc_["d_pre"] > EXTRA_NM
    rng = np.random.default_rng(int(rid) % (2 ** 32))
    Ns = np.bincount(strat[pidx], minlength=N_STRATA)
    rb = np.quantile(pc_["r"][elig], np.linspace(0, 1, 11)[1:-1]) if elig.sum() > 20 else None
    calw = None
    if rb is not None:
        bin_p = np.searchsorted(rb, pc_["r"])
        lenb = np.bincount(bin_p[elig], weights=pc_["len"][elig], minlength=10)
        obsb = np.bincount(bin_p[pidx], minlength=10)
        dens = np.where(lenb > 0, obsb / np.where(lenb > 0, lenb, 1), 0)
        calw = pc_["len"] * dens[bin_p]
    W = {"len_all": (pc_["len"], None), "vol_all": (pc_["vol"], None),
         "len_elig": (pc_["len"], elig), "vol_elig": (pc_["vol"], elig), "cal_elig": (calw, elig)}
    nfall = 0
    for arm in NULLS:
        w0, msk = W[arm]
        if w0 is None:
            continue
        shares, nvs, ok, shares_e = [], [], True, []
        for rep in range(N_REP):
            sel = []
            for s in range(N_STRATA):
                if Ns[s] == 0:
                    continue
                cand = (strat == s) if msk is None else ((strat == s) & msk)
                ww = w0 * cand
                if ww.sum() <= 0:                 # no eligible cable in this stratum: fall back
                    ww = w0 * (strat == s) if w0 is not calw else pc_["len"] * (strat == s)
                    nfall += 1
                    if ww.sum() <= 0:
                        ww = pc_["len"] * (strat == s)
                sel.append(rng.choice(len(ww), size=Ns[s], replace=True, p=ww / ww.sum()))
            sel = np.concatenate(sel)
            h, nv_ = detector(sel, vox, strat, pc_["vol"])
            shares.append(h.mean())
            if edge_um > 0:
                fs = far_pc[sel]
                shares_e.append(h[fs].mean() if fs.any() else np.nan)
            nvs.append(nv_)
            pp = props(h, sel, pc_)
            if pp:
                prow.append(dict(root_783=rid, arm=arm, rep=rep, **pp))
        row[f"hot_share_{arm}"] = float(np.mean(shares))
        row[f"n_hot_vox_{arm}"] = float(np.mean(nvs))
        if edge_um > 0:
            row[f"hot_share_{arm}_edge"] = float(np.nanmean(shares_e)) if np.isfinite(shares_e).any() else np.nan
    row["n_stratum_fallbacks"] = nfall
    ex = None
    if rid in _G.get("example_ids", ()):
        ex = dict(cable=pd.DataFrame(dict(x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2], r=rad,
                                          lab=lab, parent=pi, geo=geo)),
                  dcv=pd.DataFrame(dict(x=D[:, 0], y=D[:, 1], z=D[:, 2], d2p=d2p, peri=peri_c,
                                        comp=comp, pool=pool,
                                        hot=np.isin(np.arange(len(D)), np.where(pool)[0][hot]))))
    return row, prow, ex


def boot_ci(num, den, B=2000, seed=1):
    rng = np.random.default_rng(seed)
    num, den = np.asarray(num, float), np.asarray(den, float)
    ok = den > 0
    num, den = num[ok], den[ok]
    n = len(num)
    idx = rng.integers(0, n, size=(B, n))
    pooled = num[idx].sum(1) / den[idx].sum(1)
    fr = num / den
    med = np.median(fr[idx], axis=1)
    return dict(n_neurons=n, pooled=num.sum() / den.sum(), pooled_lo=np.quantile(pooled, .025),
                pooled_hi=np.quantile(pooled, .975), median=np.median(fr),
                median_lo=np.quantile(med, .025), median_hi=np.quantile(med, .975))


def summarise_sweep(o):
    rows = []
    ok_e = o[o.n_dcv > 0]
    sw = o[o.status == "ok"]
    for c in CUTS:
        ci = int(c)
        rows.append(dict(metric="euclidean", compartment="all", cohort="all 6,944 (no SWC needed)",
                         cutoff_um=c / 1000, purity="all", **boot_ci(ok_e[f"euc_all_off_{ci}"], ok_e.n_dcv)))
        rows.append(dict(metric="euclidean", compartment="all", cohort="all 6,944 (no SWC needed)",
                         cutoff_um=c / 1000, purity="low_purity excluded",
                         **boot_ci(ok_e[f"euc_all_off_{ci}_pure"], ok_e.n_pure)))
        for comp in ("all", "axon", "dendrite", "trunk", "peri5", "axon_np", "dendrite_np"):
            sub = sw[sw[f"n_{comp}"] >= (10 if comp != "all" else 1)]
            for met in ("euclidean", "geodesic"):
                k = "euc" if met == "euclidean" else "geo"
                rows.append(dict(metric=met, compartment=comp, cohort="SWC-cached",
                                 cutoff_um=c / 1000, purity="all",
                                 **boot_ci(sub[f"{k}_{comp}_off_{ci}"], sub[f"n_{comp}"])))
            rows.append(dict(metric="euclidean", compartment=comp, cohort="SWC-cached",
                             cutoff_um=c / 1000, purity="low_purity excluded",
                             **boot_ci(sub[f"euc_{comp}_off_{ci}_pure"], sub[f"n_{comp}_pure"])))
    return pd.DataFrame(rows)


def summarise_null(o, P):
    c = o[o.hot_share.notna()]
    rows = [dict(arm="observed", n_neurons=len(c), median_share=c.hot_share.median(),
                 q25=c.hot_share.quantile(.25), q75=c.hot_share.quantile(.75),
                 median_hot_vox=c.n_hot_vox.median(), frac_neurons_obs_gt_null=np.nan, wilcoxon_p=np.nan,
                 median_excess=np.nan)]
    if "hot_share_pure" in c:
        rows.append(dict(arm="observed, low_purity excluded", n_neurons=int(c.hot_share_pure.notna().sum()),
                         median_share=c.hot_share_pure.median()))
    for arm in NULLS:
        k = f"hot_share_{arm}"
        x = c[c[k].notna()]
        diff = x.hot_share - x[k]
        rows.append(dict(arm=arm, n_neurons=len(x), median_share=x[k].median(), q25=x[k].quantile(.25),
                         q75=x[k].quantile(.75), median_hot_vox=x[f"n_hot_vox_{arm}"].median(),
                         frac_neurons_obs_gt_null=float((diff > 0).mean()),
                         wilcoxon_p=float(wilcoxon(diff).pvalue) if len(x) > 10 else np.nan,
                         median_excess=float(diff.median())))
    S = pd.DataFrame(rows)
    # properties: per neuron and arm, average reps; paired diff hot - rest
    q = []
    Pm = P.groupby(["root_783", "arm"]).mean(numeric_only=True).reset_index()
    for arm, g in Pm.groupby("arm"):
        for name in PROP_NAMES:
            d = (g[f"{name}_hot"] - g[f"{name}_rest"]).dropna()
            q.append(dict(arm=arm, quantity=name, n_neurons=len(d), hot_median=g[f"{name}_hot"].median(),
                          rest_median=g[f"{name}_rest"].median(), paired_diff_median=d.median(),
                          frac_positive=float((d > 0).mean()),
                          wilcoxon_p=float(wilcoxon(d).pvalue) if len(d) > 10 else np.nan))
    return S, pd.DataFrame(q)


def load(ids):
    t0 = time.time()
    cache = os.environ.get("A5_CACHE", f"a5_cache_{len(ids)}.parquet")
    if os.path.exists(cache):
        t = pd.read_parquet(cache)
    else:
        tb = ds.dataset(DET).to_table(columns=["root_783", "x", "y", "z", "low_purity"],
                                      filter=pc.field("root_783").isin(ids))
        t = tb.to_pandas()
        t["root_783"] = t.root_783.astype("category")
        t.to_parquet(cache)
    print(f"detections {len(t):,} ({time.time()-t0:.0f}s)", flush=True)
    s = ds.dataset(pinned_input(SYN)).to_table(columns=["pre", "post", "x", "y", "z"],
                                 filter=pc.field("pre").isin(ids) | pc.field("post").isin(ids)).to_pandas()
    print(f"synapse rows {len(s):,} ({time.time()-t0:.0f}s)", flush=True)
    xyz = ["x", "y", "z"]
    _G["dcv"], _G["lowp"] = {}, {}
    for k, g in t.groupby("root_783", sort=False, observed=True):
        _G["dcv"][str(k)] = g[xyz].to_numpy(np.float64)
        _G["lowp"][str(k)] = g.low_purity.to_numpy(bool)
    idset = set(ids)
    sp = s[s.pre.isin(idset)]
    _G["pre"] = {k: g[xyz].to_numpy(np.float64) for k, g in sp.groupby("pre", sort=False)}
    so = s[s.post.isin(idset)]
    _G["post"] = {k: g[xyz].to_numpy(np.float64) for k, g in so.groupby("post", sort=False)}
    del t, s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--procs", type=int, default=9)
    ap.add_argument("--suffix", default="")
    ap.add_argument("--edge", type=float, default=0.0,
                    help="also count clustered shares beyond this many um (Euclidean) of the soma centre, observed and "
                         "null arms alike (*_edge columns); sensitivity: --edge 25 --suffix _somafix_edge25")
    a = ap.parse_args()
    _G["edge_um"] = a.edge
    t0 = time.time()
    ref = pd.read_csv(REF, dtype={"root_783": str})
    ids = ref.root_783.tolist()[: a.limit or None]
    meta = pd.read_feather(META, columns=["fafb_783_id", "cell_type"])
    meta["fafb_783_id"] = meta.fafb_783_id.astype(str)
    llnv = meta[meta.cell_type == LLNV_TYPE].fafb_783_id.tolist()
    _G["example_ids"] = set(i for i in llnv if i in set(ids))
    load(ids)
    with fork_pool(a.procs) as P:   # macOS defaults to spawn, which loses _G
        res = P.map(_one, ids, chunksize=8)
    rows = pd.DataFrame([r[0] for r in res])
    props_ = pd.DataFrame([p for r in res if r[1] for p in r[1]])
    print(f"scored ({time.time()-t0:.0f}s): {rows.status.value_counts().to_dict()}", flush=True)
    # GUARD: the Euclidean 1 um pooled share must be the manuscript's
    chk = rows.merge(ref[["root_783", "n_dcv", "frac_extra"]], on="root_783", suffixes=("", "_ref"))
    pooled = chk.euc_all_off_1000.sum() / chk.n_dcv.sum()
    pooled_ref = (chk.frac_extra * chk.n_dcv_ref).sum() / chk.n_dcv_ref.sum()
    print(f"pooled euclidean 1um share {pooled:.4f} vs reference {pooled_ref:.4f}; "
          f"detections {chk.n_dcv.sum():,} vs {chk.n_dcv_ref.sum():,}", flush=True)
    if abs(pooled - pooled_ref) > 2e-3:
        if os.environ.get("A5_DET"):   # another detection table (the NP-DCV call): the reference pool does not apply
            print(f"WARNING: the pooled share differs from the reference table's ({pooled:.4f} vs {pooled_ref:.4f}); "
                  f"expected, because A5_DET names another detection table", flush=True)
        else:
            sys.exit("FATAL: not the manuscript's pool")
    rows = rows.merge(meta.rename(columns={"fafb_783_id": "root_783"}), on="root_783", how="left")
    sfx = a.suffix
    rows.to_csv(os.path.join(RV, f"presynapse/offsyn_cutoff_per_neuron{sfx}.csv"), index=False)
    summarise_sweep(rows).to_csv(os.path.join(RV, f"presynapse/offsyn_cutoff_sweep{sfx}.csv"), index=False)
    cl = rows[rows.hot_share.notna()] if "hot_share" in rows else rows.iloc[:0]
    cl.to_csv(os.path.join(RV, f"presynapse/offsyn_cluster_null_per_neuron{sfx}.csv"), index=False)
    if len(cl):
        S, Q = summarise_null(rows, props_)
        S.to_csv(os.path.join(RV, f"presynapse/offsyn_cluster_null_summary{sfx}.csv"), index=False)
        Q.to_csv(os.path.join(RV, f"presynapse/offsyn_cluster_properties_obs_vs_null{sfx}.csv"), index=False)
        props_.to_csv(os.path.join(RV, f"presynapse/offsyn_cluster_properties_per_neuron{sfx}.csv.gz"), index=False)
    exs = {r[0]["root_783"]: r[2] for r in res if r[2] is not None} if not a.edge else {}   # a sensitivity run writes no examples
    for rid, ex in exs.items():
        for k, v in ex.items():
            v.to_csv(os.path.join(REPO, "data/derived/presynapse", f"offsyn_llnv_example_{rid}_{k}.csv.gz"), index=False)
    print(f"done ({time.time()-t0:.0f}s); l-LNv examples written: {list(exs)}")


if __name__ == "__main__":
    main()
