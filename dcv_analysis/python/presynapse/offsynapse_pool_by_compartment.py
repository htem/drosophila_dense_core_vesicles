#!/usr/bin/env python3
"""Composition of the FAFB off-synapse DCV pool by compartment, per neuron.

Whether DCVs within 5 um of the soma are dropped changes the answer, so here
the perisomatic zone is its own column, so every convention reads off one table.
Definitions follow R/figures/panels_dcv_extrasynaptic_clusters.R and its output
data/derived/presynapse/cell_dcv_extrasynaptic_per_neuron.csv (the manuscript's pool):
  * cohort      = the neurons of that file, read from it (not re-derived).
  * off-synapse = DCV > 1 um (Euclidean) from the neuron's nearest own presynapse.
  * compartment = label of the nearest SWC node: 2 axon, 3 dendrite, 4 linker, 7 primary neurite.
  * peri        = nearest node within PERI_UM (5 and 10 um) geodesic of the SWC root (the soma).
Per-neuron n_dcv and frac_extra are checked against that file; a cohort-level mismatch stops the run.

INPUTS (O2):
  v2 detections  $DCV_SSL_DATA1/appearance_fafbcell_full/appearance_space_fafbcell_full_detections.parquet
                 (199,990,360 rows, one per 3D detection; `nucleus_id` holds root_783 --
                 appearance_space_fafbcell_full.json records id_col = root_id)
  SWC            $DCV_CONNECTOMES/fafb/fafb_fafb_space_swc/<id>.swc
  presynapses    data/fafb/fafb_783_synapses.parquet
All three share the FlyWire nm frame (checked on 3 neurons: DCV->node median ~300 nm).

Writes data/derived/presynapse/fafb_783_offsyn_pool_by_compartment.csv (one row per neuron) and
..._summary.csv (every convention x unit), and prints the summary.

Run: ~/.conda/envs/dcvssl/bin/python python/presynapse/offsynapse_pool_by_compartment.py
     (6,944 neurons in ~15 min on one CPU with 25 GB; --summary-only re-summarises the table)
"""
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import argparse
import os
import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd
import pyarrow.compute as pc
import pyarrow.dataset as ds
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree
from fetch.fetch_data import o2_root, connectome_path   # O2 copy, else the public copy
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA1 = o2_root()
DET = os.path.join(DATA1, "appearance_fafbcell_full", "appearance_space_fafbcell_full_detections.parquet")
SWC = connectome_path("fafb/fafb_fafb_space_swc")
SYN = os.path.join(REPO, "data", "fafb", "fafb_783_synapses.parquet")
REF = os.path.join(REPO, "data", "derived", "presynapse", "cell_dcv_extrasynaptic_per_neuron.csv")
OUT = os.path.join(REPO, "data", "derived", "presynapse", "fafb_783_offsyn_pool_by_compartment.csv")
EXTRA_NM = 1000.0
PERI_UM = (5, 10)
COMP = {2: "axon", 3: "dendrite", 4: "linker", 7: "pn"}

_G = {}


def _read_swc(path):
    """SWC file -> (node labels, node xyz in nm, geodesic distance from the root in um)."""
    w = np.loadtxt(path, comments="#", ndmin=2)
    from common.swc_prune import prune_table                # DCV_TWIG_PRUNE_UM: short terminal twigs off at the read
    w = prune_table(w)
    node, lab, xyz, par = w[:, 0].astype(np.int64), w[:, 1].astype(int), w[:, 2:5], w[:, 6].astype(np.int64)
    idx = {n: i for i, n in enumerate(node)}
    roots = np.where(par < 0)[0]
    if len(roots) != 1:
        raise ValueError(f"{len(roots)} roots")
    child = np.array([i for i, p in enumerate(par) if p >= 0])
    parent = np.array([idx[p] for p in par if p >= 0])
    L = np.linalg.norm(xyz[child] - xyz[parent], axis=1) / 1000.0
    n = len(node)
    G = csr_matrix((np.r_[L, L], (np.r_[child, parent], np.r_[parent, child])), shape=(n, n))
    geo = dijkstra(G, directed=False, indices=roots[0])
    return lab, xyz, geo


def _one(rid):
    """Score one neuron: counts of DCVs (all and off-synapse) per compartment and perisomatic cut."""
    D = _G["dcv"][rid]
    S = _G["syn"].get(rid)
    row = {"root_783": rid, "n_dcv": len(D)}
    if S is None or len(S) == 0:
        row["status"] = "no presynapses"
        return row
    try:
        lab, xyz, geo = _read_swc(os.path.join(SWC, rid + ".swc"))
    except Exception as e:  # counted, never silent
        row["status"] = f"swc: {e}"
        return row
    d2p = cKDTree(S).query(D, k=1)[0]
    off = d2p > EXTRA_NM
    nd, ni = cKDTree(xyz).query(D, k=1)
    comp = lab[ni]
    g = geo[ni]
    row.update(status="ok", n_pre=len(S), n_off=int(off.sum()), frac_extra=float(off.mean()),
               med_dcv_node_nm=float(np.median(nd)), frac_at_root=float(np.mean(g == 0)))
    for code, name in COMP.items():
        m = comp == code
        row[f"n_{name}"] = int(m.sum())
        row[f"n_off_{name}"] = int((m & off).sum())
        for p in PERI_UM:
            row[f"n_off_{name}_peri{p}"] = int((m & off & (g <= p)).sum())
    row["n_unlabelled"] = int((~np.isin(comp, list(COMP))).sum())
    return row


def summarise(out, path):
    """The pool's composition under each convention, pooled AND per neuron, in one long table.

    Per-neuron MEDIANS of shares do not sum to 100 (they are separate medians); per-neuron MEANS
    do, so both are given. `lead_frac` is the fraction of neurons in which that class is the
    single largest share of the neuron's own pool -- the per-neuron reading of "most of the pool
    is X". Shares are over neurons whose pool (under that convention) is non-empty.
    """
    o = out[(out.status == "ok") & out.within_tolerance].copy()
    comps = list(COMP.values())
    rows = []

    def emit(conv, cohort, parts, note):
        M = pd.DataFrame(parts).fillna(0)
        tot = M.sum(axis=1)
        keep = tot > 0
        sh = M[keep].div(tot[keep], axis=0)
        lead = sh.idxmax(axis=1)
        for c in M.columns:
            rows.append(dict(convention=conv, cohort=cohort, cls=c, n_neurons=int(keep.sum()),
                             pooled=M[c].sum() / M.sum().sum(), per_neuron_median=sh[c].median(),
                             per_neuron_mean=sh[c].mean(), lead_frac=(lead == c).mean(), note=note))

    for cohort, sel in (("all", o.index == o.index), ("n_pre>=20 & n_dcv>=100",
                                                       (o.n_pre >= 20) & (o.n_dcv >= 100))):
        x = o[sel]
        emit("A all off-synapse DCVs, 4 SWC classes", cohort,
             {c: x[f"n_off_{c}"] for c in comps}, "the arbor lane's convention (perisomatic kept)")
        for p in PERI_UM:
            parts = {f"perisomatic<={p}um": sum(x[f"n_off_{c}_peri{p}"] for c in comps)}
            parts.update({c: x[f"n_off_{c}"] - x[f"n_off_{c}_peri{p}"] for c in comps})
            emit(f"B perisomatic<={p}um as its own class", cohort, parts, "nothing dropped")
            tr = {"axon": x[f"n_off_axon"] - x[f"n_off_axon_peri{p}"],
                  "dendrite": x[f"n_off_dendrite"] - x[f"n_off_dendrite_peri{p}"],
                  "trunk (linker+pn)": sum(x[f"n_off_{c}"] - x[f"n_off_{c}_peri{p}"] for c in ("linker", "pn"))}
            emit(f"C perisomatic<={p}um DROPPED, trunk = linker+pn", cohort, tr,
                 "the transit lane's convention")
        for c in comps:   # off-synapse FRACTION within each compartment, not a share of the pool
            has = x[f"n_{c}"] >= 10
            f = x.loc[has, f"n_off_{c}"] / x.loc[has, f"n_{c}"]
            rows.append(dict(convention="D off-synapse fraction WITHIN compartment (>=10 DCVs)", cohort=cohort,
                             cls=c, n_neurons=int(has.sum()), pooled=x[f"n_off_{c}"].sum() / x[f"n_{c}"].sum(),
                             per_neuron_median=f.median(), per_neuron_mean=f.mean(), lead_frac=np.nan,
                             note="fraction of the compartment's DCVs > 1 um from an own presynapse"))
    S = pd.DataFrame(rows)
    S.to_csv(path, index=False)
    with pd.option_context("display.width", 200, "display.max_rows", 200):
        print(S[S.cohort == "all"].drop(columns=["cohort", "note"]).round(3).to_string(index=False))
    print(f"wrote {path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0, help="first N cohort neurons (smoke test)")
    ap.add_argument("--procs", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 1)))
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--summary-only", action="store_true", help="re-summarise an existing --out")
    a = ap.parse_args()
    t0 = time.time()
    summ = a.out.replace(".csv", "_summary.csv")
    if a.summary_only:
        return summarise(pd.read_csv(a.out, dtype={"root_783": str}), summ)
    ref = pd.read_csv(REF, dtype={"root_783": str})
    ids = ref.root_783.tolist()[: a.limit or None]
    print(f"cohort {len(ids)} of {len(ref)} ({REF})", flush=True)

    t = ds.dataset(DET).to_table(columns=["nucleus_id", "global_x_nm", "global_y_nm", "global_z_nm"],
                                 filter=pc.field("nucleus_id").isin([int(i) for i in ids])).to_pandas()
    t["nucleus_id"] = t.nucleus_id.astype(str)
    print(f"detections {len(t):,} ({time.time()-t0:.0f}s)", flush=True)
    s = ds.dataset(pinned_input(SYN)).to_table(columns=["pre", "x", "y", "z"], filter=pc.field("pre").isin(ids)).to_pandas()
    print(f"presynapse rows {len(s):,} ({time.time()-t0:.0f}s)", flush=True)
    _G["dcv"] = {k: g[["global_x_nm", "global_y_nm", "global_z_nm"]].to_numpy(np.float64)
                 for k, g in t.groupby("nucleus_id", sort=False)}
    _G["syn"] = {k: g[["x", "y", "z"]].to_numpy(np.float64) for k, g in s.groupby("pre", sort=False)}
    del t, s
    todo = [i for i in ids if i in _G["dcv"]]
    if len(todo) < len(ids):
        print(f"WARNING: {len(ids)-len(todo)} cohort neurons have NO v2 detections; skipped", flush=True)

    with Pool(a.procs) as P:
        rows = P.map(_one, todo, chunksize=20)
    out = pd.DataFrame(rows)
    print(f"scored ({time.time()-t0:.0f}s): {out.status.value_counts().to_dict()}", flush=True)

    # Check the cohort, detections and presynapses are the manuscript's. Exact agreement is not
    # possible (the appearance-space ingestion dropped ~0.005% of detections, a few small neurons
    # lose 5-12%), so neurons deviating > MAX_DEV are excluded from the summary and the run fails
    # only on a cohort-level mismatch (wrong cohort, frame or presynapse table).
    MAX_DEV = 0.01
    out = out.merge(ref[["root_783", "n_dcv", "frac_extra"]].rename(
        columns={"n_dcv": "n_dcv_ref", "frac_extra": "frac_extra_ref"}), on="root_783", how="left")
    out["dev_n_dcv"] = (out.n_dcv_ref - out.n_dcv) / out.n_dcv_ref
    out["within_tolerance"] = out.dev_n_dcv.abs() <= MAX_DEV
    ok = out.status == "ok"
    pooled = (out.frac_extra * out.n_dcv)[ok].sum() / out.n_dcv[ok].sum()
    pooled_ref = (out.frac_extra_ref * out.n_dcv_ref)[ok].sum() / out.n_dcv_ref[ok].sum()
    print(f"agreement with {os.path.basename(REF)} over {ok.sum()} neurons: "
          f"{(out.n_dcv_ref - out.n_dcv).sum():,} detections missing in all; "
          f"{(~out.within_tolerance).sum()} neurons deviate > {MAX_DEV:.0%} and are excluded from the summary; "
          f"pooled frac_extra {pooled:.4f} vs {pooled_ref:.4f}; per-neuron median "
          f"{out.frac_extra[ok].median():.4f} vs {out.frac_extra_ref[ok].median():.4f}", flush=True)
    if abs(pooled - pooled_ref) > 1e-3 or (~out.within_tolerance).mean() > 0.02:
        sys.exit("FATAL: not the manuscript's pool -- cohort, detections or presynapses differ")
    out.to_csv(a.out, index=False)
    print(f"wrote {a.out} ({len(out)} rows, {time.time()-t0:.0f}s)")
    summarise(out, summ)


if __name__ == "__main__":
    main()
