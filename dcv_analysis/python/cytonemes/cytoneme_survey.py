#!/usr/bin/env python3
"""Soma cytoneme survey across cell types (S12). One code path for FAFB and BANC.

Definition: a soma cytoneme is a soma-attached NON-primary process that reaches 2-3 um past the soma
surface and carries NP-DCVs (>= 2; sensitivity 1 and 5). Skeletor soma spikes are artefacts, so no skeleton side
branch counts as a process: the skeleton is used ONLY to find the primary neurite, which is excluded.

Per neuron (stage `call`):
  soma        centre C (FAFB: the SWC root, which sits in the soma, median root radius 1.13 x R; BANC: the nucleus),
              radius R = (3V / 4 pi)^(1/3) of the soma model's soma volume; surface radius SURF_K x R, SURF_K calibrated
              per dataset (stage call: half-maximum of the pooled volumetric NP-DCV density past its peak; FAFB pilot
              1.2). d = |x - C| - SURF_K R is "distance past the soma surface" (approximate: somata are not spheres;
              the thin rule and the matched null below are the guards against soma bulges).
  primary     the SWC path from the root that follows, at every node, the child with the most downstream cable, out to
  neurite     d = 10 um, densified every 0.1 um. Short root branches (skeletor soma spikes) carry little cable, so they
              are never on this path, and they are not used for anything else.
  off-axis    NP-DCVs with 2 <= d <= 6 um farther than PN_EXCL_UM (1.5) from the primary-neurite path.
  candidate   off-axis NP-DCVs linked by single linkage at LINK_UM (1.0) that have NP-DCVs in the 2-3 um shell (the
  process     reach the definition asks for; a group wholly beyond 3 um is not soma-attached and is dropped). Per
              candidate: n NP-DCVs (d 2-6 um), base, reach, width (2 x median distance of its SHELL DCVs from the radial
              line through their centroid; 0 for one DCV; the S12g mesh rule's width, read on DCVs).
  cytoneme    candidate with width < THIN_UM (1.0; S12g's thin rule) and n >= K (K = 2 main; 1 and 5 sensitivity);
              sensitivity `reach3`: K = 2 and an NP-DCV at d >= 3 um.
  Linking starts at the 2 um shell, not at d = 1 um: the soma's own DCV rim leaks past any sphere (somata are not
  round), so cytoneme DCVs would merge with it into broad groups.
  soma load   NP-DCVs with d < 0 per soma um^3 (the same detections), the matching variable of the null.
The call is a DCV-geometry SCREEN with no surface support: it cannot see a process that carries no DCVs and it cannot
tell a cytoneme from a non-spherical soma bulge or an adjacent neuron's segmentation error. The mesh check
(stage `mesh`, top types only) is what confirms a process; unchecked calls are candidates.

Stage `types`: per cell type, prevalence (share of neurons with >= 1 cytoneme; Wilson 95% CI), processes per neuron,
NP-DCVs per process; expected prevalence from a matched null (each neuron's KNN_NULL nearest neurons of OTHER types in
(log soma NP-DCV density, log soma volume), standardised); O/E and an exact one-sided Poisson-binomial P,
BH-adjusted; sensitivity: the same null drawn within region class (optic lobe vs the rest); left-right prevalence
per type. FAFB-BANC agreement is computed in the R panel producer when both
datasets' tables exist.

Inputs: --cfg picks one of CFG below. `fafb_pilot` is a local pilot: the FAFB export with the fafbcellv2 NP flags
(not the triage call), only the neurons in data/fafb/swc_cache with a soma volume (11,501 of 112,610). Its outputs
are labelled `_pilot` everywhere.
`fafb` / `banc` are the O2 configs on the triage NP-DCV call (settings/np_dcv_source.csv): the NP-only tables
np_dcv_table(ds) every figure 3 producer reads; run on O2. Under a partial (tier-1) source the extract stage keeps only
neurons whose every DCV is called (np_dcv_complete_roots), says so loudly and records it in the run json: the census
population is then tier 1, not every neuron. The types stage needs only the neurons table and runs anywhere.

    python python/cytonemes/cytoneme_survey.py --cfg fafb_pilot --stage extract,call,types --out data/derived/cytoneme_survey
    python python/cytonemes/cytoneme_survey.py --cfg fafb_pilot --stage exemplars --ids <root,root,...>   (gallery points)
Writes <out>/cytoneme_survey_{neurons,processes,types,null}_<tag>.csv(.gz); $CYT_CACHE (data/cache/cytoneme_survey,
gitignored) gets cytoneme_survey_{soma,points}_<tag> (near-soma NP-DCVs of every neuron), <out>/cytoneme_survey_run_<tag>.json (parameters, counts).
"""
import argparse
import glob
import json
import os
import time

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import cell_dcv_source as cds  # noqa: E402  rep_column(): is_rep_subpixel, is_rep only with a warning
from fetch.fetch_data import o2_root, o2_path, connectome_path   # O2 copy, else the public copy
from common.np_dcv_source import np_dcv_table, np_dcv_check_table, np_dcv_complete_roots, np_dcv_vintage   # the triage NP-DCV call

D1 = o2_root()
RF = o2_path("fig3_np_rebuild", "run_final_20261107")   # wt/: soma tables, SWC cache, meta (no NP call)
CFG = {
    "fafb_pilot": dict(
        tag="fafb_pilot", dataset="fafb",
        det="data/fafb/detection_np_flag_fafbcellv2_current.parquet",
        cols=dict(root="root_id", x="global_x_nm", y="global_y_nm", z="global_z_nm"), np_col="is_np", rep_col=None,
        np_flag="fafbcellv2 (10-21 export; PROVISIONAL substitute for fafbcellcore3)",
        soma="data/fafb/fafb_783_soma_dcv_density_scores_reannot_v2.parquet", soma_id="fafb_783_id",
        centre="swc_root", swc="data/fafb/swc_cache", swc_fmt="{}.swc",
        meta="data/fafb/fafb_783_meta.feather", meta_id="fafb_783_id"),
    "fafb": dict(
        tag="fafb", dataset="fafb",
        det=np_dcv_table("fafb"),
        cols=dict(root="root_783", x="x", y="y", z="z"), np_col=None, rep_col=None,
        np_flag=f"{np_dcv_vintage()} (triage NP-DCV call; table is NP-only)",
        soma=os.path.join(RF, "wt", "data", "fafb", "fafb_783_soma_dcv_density_scores_reannot_v2.parquet"), soma_id="fafb_783_id",
        centre="swc_root", swc=os.environ.get("F3R_FAFB_SWC", os.path.join(RF, "wt", "data", "fafb", "swc_cache")), swc_fmt="{}.swc",
        meta=os.path.join(RF, "wt", "data", "fafb", "fafb_783_meta.feather"), meta_id="fafb_783_id"),
    "banc": dict(
        tag="banc", dataset="banc",
        det=np_dcv_table("banc"),
        cols=dict(root="root_id", x="global_x_nm", y="global_y_nm", z="global_z_nm"), np_col=None, rep_col=cds.REP_SUBPIXEL,
        np_flag=f"{np_dcv_vintage()} (triage NP-DCV call; table is NP-only)",
        soma=os.path.join(RF, "wt", "data", "banc", "banc_888_soma_dcv_density_scores_v2.parquet"), soma_id="banc_888_id",
        centre="nucleus", nuclei=os.path.join(RF, "wt", "data", "banc", "banc_888_nuclei.csv.gz"),
        swc=os.environ.get("CYT_BANC_SWC", connectome_path("banc/banc_888/banc_banc_space_split_swc")),
        swc_fmt="{}_split.swc",
        meta=os.path.join(RF, "wt", "data", "banc", "banc_888_meta.feather"), meta_id="banc_888_id",
        type_cols=("fafb_cell_type", "cell_type"),    # FAFB name first; nerve-cord types keep their own name
        type_strip="^auto:"),                         # "auto:T1" (automatic FAFB alignment) pools with "T1"
}
CACHE = os.environ.get("CYT_CACHE", "data/cache/cytoneme_survey")   # gitignored intermediates
D_MAX_UM = 8.0          # extract window: d <= 8 um
SHELL_LO, SHELL_HI, D_HI_UM = 2.0, 3.0, 6.0
PN_EXCL_UM = float(os.environ.get("CYT_PN_EXCL", "1.5"))
PN_OUT_UM = 10.0
LINK_UM = 1.0
THIN_UM = 1.0
K_MAIN, K_SENS = 2, (1, 5)
KNN_NULL = 50
MIN_TYPE_N = 1        # no type-size floor for inclusion
E_FLOOR = 0.5 / 50    # matched-null expectation floor per neuron (half of one neighbour in KNN_NULL): a neighbour set with no positive
                      # neuron estimates the rate as 0, which makes any positive type P = 0 (an artefact, audit row 1)
OL_CLASSES = ("optic_lobe_intrinsic", "visual_projection", "visual_centrifugal")


# ------------------------------------------------------------------------------------------------ soma + skeleton
def read_swc(path):
    w = pd.read_csv(path, comment="#", sep=r"\s+", header=None, engine="c").to_numpy(float)
    import os as _o, sys as _s
    _s.path.insert(0, _o.path.join(_o.path.dirname(_o.path.dirname(_o.path.dirname(_o.path.abspath(__file__)))), "python"))
    from common.swc_prune import prune_table                # DCV_TWIG_PRUNE_UM: short terminal twigs off at the read
    w = prune_table(w)
    node, par = w[:, 0].astype(np.int64), w[:, 6].astype(np.int64)
    idx = {n: i for i, n in enumerate(node)}
    pi = np.array([idx.get(p, -1) for p in par])
    return w[:, 1].astype(int), w[:, 2:5], w[:, 5], pi


def reroot(pi, new):
    """Parent index array re-rooted at node `new` (reverse the path new -> old root)."""
    pi = pi.copy(); path = [new]
    while pi[path[-1]] >= 0:
        path.append(pi[path[-1]])
    for a, b in zip(path[1:], path[:-1]):
        pi[a] = b
    pi[new] = -1
    return pi


def primary_path(xyz, pi, ctr, R):
    """Densified (0.1 um) primary-neurite path: from the node nearest the soma centre (the SWC is re-rooted there; FAFB
    roots already sit in the soma, BANC split SWCs need not), follow the child with the most downstream cable."""
    n = len(pi)
    roots = np.where(pi < 0)[0]
    if len(roots) != 1 or n < 3:
        return None
    near = int(np.argmin(np.linalg.norm(xyz - ctr, axis=1)))
    if np.linalg.norm(xyz[near] - ctr) / 1000.0 > R + 2.0:
        return None                                   # no skeleton node in or at the soma: the neuron is dropped (counted)
    if near != roots[0]:
        pi = reroot(pi, near)
        roots = np.array([near])
    kids = [[] for _ in range(n)]
    for i, p in enumerate(pi):
        if p >= 0:
            kids[p].append(i)
    order, st = [], [roots[0]]
    while st:
        v = st.pop(); order.append(v); st.extend(kids[v])
    seg = np.zeros(n)
    nz = pi >= 0
    seg[nz] = np.linalg.norm(xyz[nz] - xyz[pi[nz]], axis=1)
    cab = seg.copy()
    for v in order[::-1]:
        if pi[v] >= 0:
            cab[pi[v]] += cab[v]
    path, v = [roots[0]], roots[0]
    while kids[v]:
        v = max(kids[v], key=lambda k: cab[k])
        path.append(v)
        if np.linalg.norm(xyz[v] - ctr) / 1000 - R > PN_OUT_UM:
            break
    P = xyz[path]
    pts = [P[:1]]
    for a, b in zip(P[:-1], P[1:]):
        L = np.linalg.norm(b - a)
        m = max(int(np.ceil(L / 100.0)), 1)
        pts.append(a + (b - a) * (np.arange(1, m + 1)[:, None] / m))
    return np.vstack(pts)


def soma_table(cfg, ids_with_swc=None):
    so = pd.read_parquet(cfg["soma"], columns=[cfg["soma_id"], "soma_vol_um3", "dcv_density_score"])
    so = so.rename(columns={cfg["soma_id"]: "id"})
    so["id"] = so["id"].astype(str)
    so = so[so.soma_vol_um3 > 0].drop_duplicates("id")
    so["R_um"] = (3 * so.soma_vol_um3 / (4 * np.pi)) ** (1 / 3)
    if cfg["centre"] == "swc_root":
        have = {os.path.basename(f)[: -len(cfg["swc_fmt"].format(""))] for f in glob.glob(os.path.join(cfg["swc"], "*"))}
        so = so[so.id.isin(have)].copy()
        cx = []
        for rid in so.id:
            with open(os.path.join(cfg["swc"], cfg["swc_fmt"].format(rid))) as fh:
                for line in fh:
                    if line[0] == "#":
                        continue
                    p = line.split()
                    if p[6] == "-1":
                        cx.append((float(p[2]), float(p[3]), float(p[4]))); break
                else:
                    cx.append((np.nan,) * 3)
        so[["cx", "cy", "cz"]] = np.array(cx)
    else:
        nu = pd.read_csv(cfg["nuclei"], dtype={"pt_root_id": str})
        nu = nu[nu.n_nuclei_on_root == 1].rename(columns={"pt_root_id": "id", "x_nm": "cx", "y_nm": "cy", "z_nm": "cz"})
        so = so.merge(nu[["id", "cx", "cy", "cz"]], on="id", how="inner")
    return so.dropna(subset=["cx"]).sort_values("id").reset_index(drop=True)


# ------------------------------------------------------------------------------------------------ stage extract
def extract(cfg, out):
    t0 = time.time(); cache = CACHE; os.makedirs(cache, exist_ok=True)
    so = soma_table(cfg)
    n_partial_dropped = 0
    if cfg["tag"] in ("fafb", "banc"):
        np_dcv_check_table(cfg["dataset"], cfg["det"])
        done = np_dcv_complete_roots(cfg["dataset"])
        if done is not None:
            n0 = len(so); so = so[so.id.isin(done)].reset_index(drop=True); n_partial_dropped = n0 - len(so)
            print(f"WARNING: PARTIAL NP source ({np_dcv_vintage()}): {n_partial_dropped:,} of {n0:,} somata dropped (only a "
                  f"sample of their DCVs is called); the census covers {len(so):,} tier-1 neurons", flush=True)
    rid = so.id.astype(np.uint64).to_numpy()
    o = np.argsort(rid); rid = rid[o]; so = so.iloc[o].reset_index(drop=True)
    ctr = so[["cx", "cy", "cz"]].to_numpy(float); R = so.R_um.to_numpy(float)
    n_soma = np.zeros(len(so), np.int64); n_all_np = np.zeros(len(so), np.int64)
    pf = pq.ParquetFile(cfg["det"]); keep = []; n_rows = n_np = 0
    if cfg["rep_col"]:   # one row per DCV: is_rep_subpixel; is_rep (warned) for a table cut from the plain export
        cfg = dict(cfg, rep_col=cds.rep_column(pf.schema_arrow.names, cfg["det"]))
    c = cfg["cols"]; cols = [c["root"], c["x"], c["y"], c["z"]] + [k for k in (cfg["np_col"], cfg["rep_col"]) if k]
    for i in range(pf.num_row_groups):
        t = pf.read_row_group(i, columns=cols)
        if cfg["rep_col"]:
            t = t.filter(t.column(cfg["rep_col"]))
        if cfg["np_col"]:
            t = t.filter(t.column(cfg["np_col"]))
        n_np += t.num_rows
        r = pc.cast(t.column(c["root"]), pa.uint64()).to_numpy(zero_copy_only=False)
        k = np.searchsorted(rid, r); k[k >= len(rid)] = 0; ok = rid[k] == r
        if not ok.any():
            continue
        k = k[ok]
        p = np.column_stack([t.column(c[a]).to_numpy(zero_copy_only=False)[ok] for a in "xyz"]).astype(float)
        dv = p - ctr[k]; d = np.linalg.norm(dv, axis=1) / 1000.0 - R[k]
        np.add.at(n_all_np, k, 1); np.add.at(n_soma, k[d < 0], 1)
        s = (d >= -1.0) & (d <= D_MAX_UM)
        keep.append(pd.DataFrame({"k": k[s].astype(np.int32), "dx": dv[s, 0].astype(np.float32), "dy": dv[s, 1].astype(np.float32),
                                  "dz": dv[s, 2].astype(np.float32), "d": d[s].astype(np.float32)}))
        n_rows += t.num_rows
        if i % 40 == 0:
            print(f"  row group {i + 1}/{pf.num_row_groups}: {n_np:,} NP-DCVs read ({time.time() - t0:.0f} s)", flush=True)
    pts = pd.concat(keep, ignore_index=True)
    so["n_np_cell"] = n_all_np; so["n_np_soma"] = n_soma
    so["soma_np_density"] = n_soma / so.soma_vol_um3
    so.to_csv(os.path.join(cache, f"cytoneme_survey_soma_{cfg['tag']}.csv.gz"), index=False)
    pts.to_parquet(os.path.join(cache, f"cytoneme_survey_points_{cfg['tag']}.parquet"), index=False)
    print(f"extract: {len(so):,} somata, {n_np:,} NP-DCVs read, {len(pts):,} within d <= {D_MAX_UM} um ({time.time() - t0:.0f} s)")
    return dict(n_somata=int(len(so)), n_np_read=int(n_np), n_points=int(len(pts)), n_somata_dropped_partial=int(n_partial_dropped))


# ------------------------------------------------------------------------------------------------ stage call
def call_neuron(P, d, ctr, R, path, labels=False):
    """P: NP-DCV offsets from the soma centre (nm); d: distance past the surface (um); path: PN points (nm, absolute).

    Off-axis NP-DCVs at SHELL_LO <= d <= D_HI_UM are linked at LINK_UM; a linked group is a process if it has NP-DCVs in
    the shell (SHELL_LO-SHELL_HI, the 2-3 um past the surface that a cytoneme must reach; the S12g mesh rule cut its
    shell the same way); groups lying wholly beyond the shell are not soma-attached and are dropped. Width is read on
    the group's shell DCVs (2 x median distance from the radial line through their centroid; 0 for one DCV)."""
    win = (d >= SHELL_LO) & (d <= D_HI_UM)
    res = dict(n_shell=int(((d >= SHELL_LO) & (d <= SHELL_HI)).sum()), n_offaxis=0)
    procs = []
    if win.sum() == 0:
        return (res, procs, np.full(len(P), -1)) if labels else (res, procs)   # labels: the exemplars stage unpacks 3
    Q = P[win]; dq = d[win]
    dist_pn = cKDTree(path - ctr).query(Q, k=1)[0] / 1000.0
    off = dist_pn > PN_EXCL_UM
    res["n_offaxis"] = int((off & (dq <= SHELL_HI)).sum())
    if off.sum() == 0:
        return (res, procs, np.full(len(P), -1)) if labels else (res, procs)
    Q, dq = Q[off], dq[off]
    if len(Q) == 1:
        lab = np.zeros(1, int)
    else:
        pr = cKDTree(Q / 1000.0).query_pairs(LINK_UM, output_type="ndarray")
        g = coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(len(Q), len(Q)))
        lab = connected_components(g, directed=False)[1]
    pid = np.full(len(P), -1)                              # per input point: process index (-1 none)
    widx = np.where(win)[0][off]
    for j in np.unique(lab):
        m = lab == j; dd = dq[m]; sh = dd <= SHELL_HI
        if not sh.any():
            continue
        pid[widx[m]] = len(procs)
        q = Q[m][sh] / 1000.0
        cen = q.mean(0); u = cen / np.linalg.norm(cen); rel = q - cen
        perp = rel - np.outer(rel @ u, u)
        w = 2 * np.median(np.linalg.norm(perp, axis=1)) if len(q) > 1 else 0.0
        procs.append(dict(n_dcv=int(m.sum()), n_dcv_shell=int(sh.sum()), base_um=float(dd.min()), reach_um=float(dd.max()),
                          width_um=float(w), cx_um=float(cen[0]), cy_um=float(cen[1]), cz_um=float(cen[2])))
    return (res, procs, pid) if labels else (res, procs)


def is_cyt(p, K, reach=None):
    """Cytoneme: thin (shell width < THIN_UM) and >= K NP-DCVs; `reach` additionally requires one at d >= reach."""
    ok = (p.n_dcv >= K) & (p.width_um < THIN_UM)
    return ok & (p.reach_um >= reach) if reach is not None else ok


def call(cfg, out):
    t0 = time.time(); cache = CACHE
    so = pd.read_csv(os.path.join(cache, f"cytoneme_survey_soma_{cfg['tag']}.csv.gz"), dtype={"id": str})
    pts = pd.read_parquet(os.path.join(cache, f"cytoneme_survey_points_{cfg['tag']}.parquet"))
    # soma surface: the sphere of the soma volume sits inside the DCV-dense rim (the volumetric NP-DCV density peaks at
    # r / R ~ 0.9 and falls through r / R ~ 1.2), so the surface used is SURF_K x R, SURF_K = the first r / R past the
    # peak where the pooled volumetric NP-DCV density falls below half its maximum (computed here, per dataset)
    Rk = so.R_um.to_numpy()[pts.k.to_numpy()]
    rr = (pts.d.to_numpy() + Rk) / Rk
    edges = np.arange(0.0, 3.0001, 0.05); cnt = np.histogram(rr, bins=edges)[0]
    dens = cnt / (edges[1:] ** 3 - edges[:-1] ** 3); ipk = int(np.argmax(dens))
    surf_k = float(edges[ipk + 1 + int(np.argmax(dens[ipk + 1:] < dens[ipk] / 2))])
    print(f"soma surface: SURF_K = {surf_k:.2f} x R (half-maximum of the volumetric NP-DCV density; peak at r/R {edges[ipk]:.2f})")
    pts["d"] = (rr - surf_k) * Rk                       # distance past the calibrated surface, um
    grp = pts.groupby("k").indices
    PX = pts[["dx", "dy", "dz"]].to_numpy(float); PD = pts.d.to_numpy(float)
    rows, procs = [], []
    for k, r in so.iterrows():
        ctr = np.array([r.cx, r.cy, r.cz]); R = r.R_um
        f = os.path.join(cfg["swc"], cfg["swc_fmt"].format(r.id))
        path = None
        if os.path.exists(f):
            try:
                _, xyz, _, pi = read_swc(f)
                path = primary_path(xyz, pi, ctr, R)
            except Exception as e:  # noqa: BLE001 -- counted and reported, never silent
                print(f"WARNING: SWC {f} unreadable ({e}); neuron dropped from the call", flush=True)
        if path is None:
            rows.append(dict(id=r.id, pn_ok=False)); continue
        ii = grp.get(k, np.array([], int))
        P = PX[ii] if len(ii) else np.zeros((0, 3))
        d = PD[ii] if len(ii) else np.zeros(0)
        res, pp = call_neuron(P, d, ctr, R, path)
        res.update(id=r.id, pn_ok=True, pn_exit_um=float(np.linalg.norm(path[min(len(path) - 1, 1)] - ctr) / 1000))
        rows.append(res)
        for j, p in enumerate(pp):
            p.update(id=r.id, proc=j); procs.append(p)
        if k % 2000 == 0:
            print(f"  call {k:,}/{len(so):,} ({time.time() - t0:.0f} s)", flush=True)
    N = so.merge(pd.DataFrame(rows), on="id", how="left")
    Pp = pd.DataFrame(procs)
    for K in (K_MAIN,) + K_SENS:
        Pp[f"cyt_k{K}"] = is_cyt(Pp, K)
    Pp["cyt_k2_reach3"] = is_cyt(Pp, K_MAIN, reach=3.0)
    agg = Pp.groupby("id").agg(**{f"n_cyt_k{K}": (f"cyt_k{K}", "sum") for K in (K_MAIN,) + K_SENS},
                               n_cyt_k2_reach3=("cyt_k2_reach3", "sum"),
                               n_dcv_cyt_k2=("n_dcv", lambda s: int(s[Pp.loc[s.index, "cyt_k2"]].sum())),
                               n_cand=("proc", "size")).reset_index()
    N = N.merge(agg, on="id", how="left")
    for col in agg.columns[1:]:
        N[col] = N[col].fillna(0).astype(int)
    tc = list(cfg.get("type_cols", ("cell_type",)))
    meta = pd.read_feather(cfg["meta"], columns=[cfg["meta_id"], "side", "super_class", "flow"] + tc)
    meta = meta.rename(columns={cfg["meta_id"]: "id"}); meta["id"] = meta["id"].astype(str)
    ct = meta[tc[0]].replace("", np.nan)
    for c2 in tc[1:]:
        ct = ct.fillna(meta[c2].replace("", np.nan))
    meta = meta.drop(columns=tc).assign(cell_type=ct)
    N = N.merge(meta.drop_duplicates("id"), on="id", how="left")
    N.to_csv(os.path.join(out, f"cytoneme_survey_neurons_{cfg['tag']}.csv.gz"), index=False)
    Pp.to_csv(os.path.join(out, f"cytoneme_survey_processes_{cfg['tag']}.csv.gz"), index=False)
    print(f"call: {int(N.pn_ok.sum()):,} of {len(N):,} neurons with a primary path; {len(Pp):,} candidates, "
          f"{int(Pp.cyt_k2.sum()):,} cytonemes (K=2) ({time.time() - t0:.0f} s)")
    return dict(n_neurons=int(len(N)), n_pn_ok=int(N.pn_ok.sum()), n_candidates=int(len(Pp)), n_cyt_k2=int(Pp.cyt_k2.sum()),
                surf_k=surf_k)


# ------------------------------------------------------------------------------------------------ stage types
def wilson(x, n, z=1.96):
    p = x / n; den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return c - h, c + h


def bh(p):
    p = np.asarray(p, float); o = np.argsort(p); m = len(p)
    q = np.minimum.accumulate((p[o] * m / np.arange(1, m + 1))[::-1])[::-1]
    out = np.empty(m); out[o] = np.minimum(q, 1); return out


def wbh(p, w):
    """Weighted BH (Genovese, Roeder & Wasserman 2006): weights w > 0 renormalised to mean 1, BH on p / w. Weight = n
    neurons, so a singleton type spends little of the family's error budget and does not dilute the power of large types."""
    w = np.asarray(w, float); w = w / w.mean()
    return bh(np.minimum(np.asarray(p, float) / w, 1.0))


def strat_bh(p, n, cuts=(1, 2, 4)):
    """BH within n strata (1, 2-3, >= 4): the sensitivity version of the weighted family."""
    p = np.asarray(p, float); n = np.asarray(n); out = np.full(len(p), np.nan)
    lab = np.digitize(n, cuts[1:])
    for k in np.unique(lab):
        i = lab == k; out[i] = bh(p[i])
    return out


def wspearman(x, y, w):
    """Weighted Spearman: weighted Pearson correlation of the ranks."""
    from scipy.stats import rankdata
    x = rankdata(x); y = rankdata(y); w = np.asarray(w, float) / np.sum(w)
    mx, my = np.sum(w * x), np.sum(w * y)
    return float(np.sum(w * (x - mx) * (y - my)) / np.sqrt(np.sum(w * (x - mx) ** 2) * np.sum(w * (y - my) ** 2)))


def pbinom_sf(x, p):
    """Exact one-sided P(X >= x), X ~ Poisson-binomial(p) (sum of independent Bernoulli(p_i))."""
    f = np.zeros(len(p) + 1); f[0] = 1.0
    for pi in p:
        f[1:] = f[1:] * (1 - pi) + f[:-1] * pi; f[0] *= (1 - pi)
    return float(min(1.0, f[x:].sum()))


def types(cfg, out):
    N = pd.read_csv(os.path.join(out, f"cytoneme_survey_neurons_{cfg['tag']}.csv.gz"), dtype={"id": str})
    N = N[N.pn_ok.fillna(False).astype(bool) & N.cell_type.notna() & (N.flow.fillna("") != "afferent")].copy()
    if cfg.get("type_strip"):
        N["cell_type"] = N.cell_type.str.replace(cfg["type_strip"], "", regex=True)
    for K in (K_MAIN,) + K_SENS:
        N[f"pos_k{K}"] = N[f"n_cyt_k{K}"] > 0
    N["pos_k2_reach3"] = N.n_cyt_k2_reach3 > 0
    # matched null: KNN_NULL nearest neurons of other types in (log soma NP density, log soma volume)
    X = np.column_stack([np.log10(N.soma_np_density + 0.01), np.log10(N.soma_vol_um3)])
    X = (X - X.mean(0)) / X.std(0)
    tr = cKDTree(X); ct = N.cell_type.to_numpy()
    _, nb = tr.query(X, k=KNN_NULL + 60)
    exp = {}
    for col in ["pos_k1", "pos_k2", "pos_k5", "pos_k2_reach3"]:
        y = N[col].to_numpy(float); e = np.empty(len(N))
        for i in range(len(N)):
            js = nb[i][ct[nb[i]] != ct[i]][:KNN_NULL]
            e[i] = y[js].mean()
        e = np.maximum(e, E_FLOOR)
        exp[col] = e
        N[f"exp_{col}"] = e
    # sensitivity: the same null drawn only from neurons of the same region class (optic lobe = optic_lobe_intrinsic,
    # visual_projection, visual_centrifugal; everything else), so a region-wide difference cannot make a type stand out
    reg = np.where(N.super_class.isin(OL_CLASSES), "optic_lobe", "other")
    y = N.pos_k2.to_numpy(float); e = np.empty(len(N))
    for gname in np.unique(reg):
        idx = np.where(reg == gname)[0]; _, nbr = cKDTree(X[idx]).query(X[idx], k=min(KNN_NULL + 60, len(idx)))
        for ii, i in enumerate(idx):
            js = idx[nbr[ii]]; e[i] = y[js[ct[js] != ct[i]][:KNN_NULL]].mean()
    N["exp_pos_k2_reg"] = np.maximum(e, E_FLOOR)
    rows = []
    for t, g in N.groupby("cell_type"):
        n = len(g)
        row = dict(cell_type=t, n=n, super_class=g.super_class.mode().iat[0] if g.super_class.notna().any() else None,
                   soma_vol_um3=g.soma_vol_um3.median(), soma_np_density=g.soma_np_density.median(),
                   n_np_soma=g.n_np_soma.median(), procs_per_neuron=g.n_cyt_k2.mean(),
                   dcv_per_proc=(g.n_dcv_cyt_k2.sum() / g.n_cyt_k2.sum()) if g.n_cyt_k2.sum() else np.nan)
        for col in ["pos_k1", "pos_k2", "pos_k5", "pos_k2_reach3"]:
            x = int(g[col].sum()); mu = g[f"exp_{col}"].sum(); var = (g[f"exp_{col}"] * (1 - g[f"exp_{col}"])).sum()
            row[f"{col}_n"] = x; row[f"{col}_prev"] = x / n; row[f"{col}_exp"] = mu / n
            row[f"{col}_oe"] = (x / mu) if mu > 0 else np.nan
            row[f"{col}_p"] = pbinom_sf(x, g[f"exp_{col}"].to_numpy())
        row["pos_k2_exp_reg"] = g.exp_pos_k2_reg.mean(); row["pos_k2_p_reg"] = pbinom_sf(row["pos_k2_n"], g.exp_pos_k2_reg.to_numpy())
        lo, hi = wilson(row["pos_k2_n"], n); row["pos_k2_lo"], row["pos_k2_hi"] = lo, hi
        for s in ("L", "R"):
            gs = g[g.side.astype(str).str.upper().str[0] == s]
            row[f"n_{s}"] = len(gs); row[f"prev_{s}"] = gs.pos_k2.mean() if len(gs) else np.nan
            row[f"resid_{s}"] = (gs.pos_k2.mean() - gs.exp_pos_k2.mean()) if len(gs) else np.nan
        rows.append(row)
    T = pd.DataFrame(rows)
    T = T[T.n >= MIN_TYPE_N].copy()
    # every type is tested (no size floor). Main family: BH within n strata (1, 2-3, >= 4 neurons), so singletons neither
    # dilute the power of large types nor borrow it (audit row 1, option 2; FDR is controlled within each stratum and so
    # overall). Sensitivity: BH weighted by n over all types (pos_k2_q_w), unweighted BH over all types (_unw), the old
    # n >= 4 family (_ge4).
    for col in ["pos_k1", "pos_k2", "pos_k5", "pos_k2_reach3"]:
        T[f"{col}_q"] = strat_bh(T[f"{col}_p"].to_numpy(), T.n.to_numpy())
    T["pos_k2_q_reg"] = strat_bh(T.pos_k2_p_reg.to_numpy(), T.n.to_numpy())
    T["pos_k2_q_unw"] = bh(T.pos_k2_p.to_numpy())
    T["pos_k2_q_w"] = wbh(T.pos_k2_p.to_numpy(), T.n.to_numpy())
    T["pos_k2_q_ge4"] = np.nan
    g4 = T.n >= 4; T.loc[g4, "pos_k2_q_ge4"] = bh(T.loc[g4, "pos_k2_p"].to_numpy())
    T = T.sort_values(["pos_k2_prev", "pos_k2_lo"], ascending=False)
    T.to_csv(os.path.join(out, f"cytoneme_survey_types_{cfg['tag']}.csv"), index=False)
    N[["id", "cell_type", "side", "pos_k2", "exp_pos_k2"]].to_csv(os.path.join(out, f"cytoneme_survey_null_{cfg['tag']}.csv.gz"), index=False)
    from scipy.stats import spearmanr
    lr2 = T[(T.n_L >= 2) & (T.n_R >= 2)]                  # sensitivity (>= 2 neurons a side)
    rho_lr2 = spearmanr(lr2.prev_L, lr2.prev_R)
    lr = T[(T.n_L >= 1) & (T.n_R >= 1)]                   # definitional: >= 1 neuron a side; weighted by min(nL, nR)
    rho_lr = spearmanr(lr.prev_L, lr.prev_R)
    rho_lr_w = wspearman(lr.prev_L, lr.prev_R, np.minimum(lr.n_L, lr.n_R))
    rho_lr_res = spearmanr(lr.resid_L, lr.resid_R)        # beyond what soma load and size predict
    top = T[T.pos_k2_q < 0.05]
    dec = pd.qcut(N.soma_np_density.rank(method="first"), 10, labels=False)
    summ = dict(
        n_types=int(len(T)), n_neurons_typed=int(len(N)), prev_k2_all=float(N.pos_k2.mean()),
        prev_k1_all=float(N.pos_k1.mean()), prev_k5_all=float(N.pos_k5.mean()), prev_k2_reach3_all=float(N.pos_k2_reach3.mean()),
        prev_k2_by_soma_density_decile=[float(v) for v in N.groupby(dec).pos_k2.mean()],
        soma_density_decile_medians=[float(v) for v in N.groupby(dec).soma_np_density.median()],
        n_types_q05=int(len(top)), types_q05=top.cell_type.tolist(),
        lr_n_types=int(len(lr)), lr_rho=float(rho_lr.correlation), lr_p=float(rho_lr.pvalue),
        lr_rho_resid=float(rho_lr_res.correlation), lr_p_resid=float(rho_lr_res.pvalue), lr_rho_weighted=rho_lr_w,
        lr2_n_types=int(len(lr2)), lr2_rho=float(rho_lr2.correlation),
        n_types_by_n={"1": int((T.n == 1).sum()), "2-3": int(T.n.between(2, 3).sum()), ">=4": int((T.n >= 4).sum())},
        n_types_q05_unw=int((T.pos_k2_q_unw < 0.05).sum()), n_types_q05_w=int((T.pos_k2_q_w < 0.05).sum()),
        n_types_q05_by_n={k: int(((T.pos_k2_q < 0.05) & m).sum()) for k, m in (("1", T.n == 1), ("2-3", T.n.between(2, 3)), (">=4", T.n >= 4))},
        n_types_q05_ge4=int((T.pos_k2_q_ge4 < 0.05).sum()), e_floor=E_FLOOR,
        lr_top_both_sides=int(((top.prev_L > 0) & (top.prev_R > 0)).sum()), lr_top_two_sided=int(((top.n_L > 0) & (top.n_R > 0)).sum()),
        sens_rho_k1_k2=float(spearmanr(T.pos_k1_prev, T.pos_k2_prev).correlation),
        sens_rho_k5_k2=float(spearmanr(T.pos_k5_prev, T.pos_k2_prev).correlation),
        sens_rho_reach3_k2=float(spearmanr(T.pos_k2_reach3_prev, T.pos_k2_prev).correlation),
        sens_q05_k1=int((T.pos_k1_q < 0.05).sum()), sens_q05_k5=int((T.pos_k5_q < 0.05).sum()),
        sens_q05_reach3=int((T.pos_k2_reach3_q < 0.05).sum()),
        top_also_q05_k1=int((top.pos_k1_q < 0.05).sum()), top_also_q05_k5=int((top.pos_k5_q < 0.05).sum()),
        top_also_q05_reach3=int((top.pos_k2_reach3_q < 0.05).sum()), top_also_q05_reg=int((top.pos_k2_q_reg < 0.05).sum()),
        prev_k2_optic_lobe=float(N.pos_k2[reg == "optic_lobe"].mean()), prev_k2_other=float(N.pos_k2[reg == "other"].mean()))
    print(f"types: {len(T):,} types with n >= {MIN_TYPE_N}; neuron prevalence (K=2) {N.pos_k2.mean():.3f}; "
          f"{len(top)} above the matched null (q < 0.05); L-R rho {rho_lr.correlation:.2f} over {len(lr)} types")
    return summ


def exemplars(cfg, out, ids):
    """NP-DCVs within d <= 6 um of the exemplar somata, offsets from the centre (um), d, and the process each sits in
    (-1 none; cyt = in a K = 2 cytoneme), for the gallery panel."""
    cache = CACHE
    so = pd.read_csv(os.path.join(cache, f"cytoneme_survey_soma_{cfg['tag']}.csv.gz"), dtype={"id": str})
    pts = pd.read_parquet(os.path.join(cache, f"cytoneme_survey_points_{cfg['tag']}.parquet"))
    surf_k = json.load(open(os.path.join(out, f"cytoneme_survey_run_{cfg['tag']}.json")))["call"]["surf_k"]
    rows = []
    for rid in ids:
        k = int(np.where(so.id == rid)[0][0]); r = so.iloc[k]
        ctr = np.array([r.cx, r.cy, r.cz]); R = r.R_um
        _, xyz, _, pi = read_swc(os.path.join(cfg["swc"], cfg["swc_fmt"].format(rid)))
        path = primary_path(xyz, pi, ctr, R)
        q = pts[pts.k == k]
        d = ((q.d.to_numpy() + R) / R - surf_k) * R
        P = q[["dx", "dy", "dz"]].to_numpy(float)
        _, pp, pid = call_neuron(P, d, ctr, R, path, labels=True)
        cyt = np.array([is_cyt(pd.DataFrame([p]), K_MAIN).iat[0] for p in pp] + [False])
        sel = d <= D_HI_UM
        rows.append(pd.DataFrame({"id": rid, "x_um": P[sel, 0] / 1000, "y_um": P[sel, 1] / 1000, "z_um": P[sel, 2] / 1000,
                                  "d_um": d[sel], "proc": pid[sel], "cyt": cyt[pid[sel]], "R_surf_um": surf_k * R}))
        pn = (path - ctr) / 1000
        rows.append(pd.DataFrame({"id": rid, "x_um": pn[:, 0], "y_um": pn[:, 1], "z_um": pn[:, 2], "d_um": np.nan,
                                  "proc": -2, "cyt": False, "R_surf_um": surf_k * R}))     # proc -2: primary-neurite path
    E = pd.concat(rows, ignore_index=True)
    E.to_csv(os.path.join(out, f"cytoneme_survey_exemplar_points_{cfg['tag']}.csv.gz"), index=False)
    return dict(exemplars=list(ids), n_points=int(len(E)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cfg", required=True, choices=sorted(CFG))
    ap.add_argument("--stage", default="extract,call,types")
    ap.add_argument("--out", default="data/derived/cytoneme_survey")
    ap.add_argument("--ids", default="", help="stage exemplars: comma-separated root ids")
    a = ap.parse_args()
    cfg = CFG[a.cfg]; os.makedirs(a.out, exist_ok=True)
    runf = os.path.join(a.out, f"cytoneme_survey_run_{cfg['tag']}.json")
    run = json.load(open(runf)) if os.path.exists(runf) else {}
    run.update(cfg=a.cfg, det=cfg["det"], np_flag=cfg["np_flag"], centre=cfg["centre"],
               params=dict(SHELL_LO=SHELL_LO, SHELL_HI=SHELL_HI, D_HI_UM=D_HI_UM, PN_EXCL_UM=PN_EXCL_UM, PN_OUT_UM=PN_OUT_UM, LINK_UM=LINK_UM,
                           THIN_UM=THIN_UM, K_MAIN=K_MAIN, K_SENS=K_SENS,
                           KNN_NULL=KNN_NULL, MIN_TYPE_N=MIN_TYPE_N, E_FLOOR=E_FLOOR, FAMILY="all types; BH within n strata 1, 2-3, >= 4"))
    for s in a.stage.split(","):
        if s == "exemplars":
            run[s] = exemplars(cfg, a.out, [x for x in a.ids.split(",") if x])
        else:
            run[s] = {"extract": extract, "call": call, "types": types}[s](cfg, a.out)
        run[s]["date"] = time.strftime("%Y-%m-%d %H:%M")
        json.dump(run, open(runf, "w"), indent=1)


if __name__ == "__main__":
    main()
