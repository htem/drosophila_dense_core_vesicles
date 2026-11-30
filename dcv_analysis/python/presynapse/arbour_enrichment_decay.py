#!/usr/bin/env python3
"""Recovered producer for data/derived/presynapse/arbour_enrichment_decay.csv, figure 3(c) `cell_dcv_enrichment_decay_fafb`.

PROVENANCE. The committed table (702fe3bf0, 2026-09-16) was written by a review session whose script was never
committed. The method below is from its write-ups: `git show c660c300^:review/review_fig4_arbour.md` ("What I ran",
1.2) and `git show c660c300^:review/fig4_exec_arbour.md` (A3).

  Per neuron: own presynapses snap to the nearest SWC node; every node gets the exact geodesic distance to the nearest
  own presynapse (tree DP, down-pass then up-pass); every detection snaps to its nearest node, and takes that node's
  compartment (SWC label) and distance band. Cable is the node->parent edge, labelled and banded by the distal node.
  obs_pooled = share of the compartment's detections in the band, pooled over the cohort. cab_pooled = MEAN over neurons of
  each neuron's cable share in the band (recovered by test 2026-11-03; the write-ups say "pooled", see stage_merge).
  enr_pooled = obs_pooled / cab_pooled. cab_bycable, enr_bycable = the same with cable truly pooled, not in the committed
  table. enr_median_perneuron, pct_neurons_enriched = per-neuron enrichment.

SCOPE. The committed table is ALL detections, on the 2026-09 table (`connectomes/fafb/cell_dcv_v2/`, not the 10-27 pin),
in the lane-1 cohort (2,298 neurons with an axon), so it is neither NP-only nor on the pin. This script reads whichever
detection table it is given; `--flags` restricts it to is_np detections.

NOT RECORDED in the write-ups, so these are CHOICES OF WHOEVER WROTE THIS PRODUCER (dcv-o2, 2026-11-02), not recovered
facts: the 3 um snap limit for a detection (taken from python/presynapse/transit_excess_by_compartment.py, lane 3 of the same
review), and the gate for entering a compartment's per-neuron statistics (any detection and any cable there; `merge`
prints the n, against the committed denominators recovered from pct_neurons_enriched: axon, linker, primary neurite
2,298; dendrite 2,333. This producer gives 2,332 / 2,358 on the vintage test).
OWN PRESYNAPSES are `pre in ids`, unfiltered on prepost: every one of the 55,595,125 rows of fafb_783_synapses.parquet has
prepost == 0 (counted 2026-11-03), so the R panels' `prepost == 0L` filter and its absence are the same set.

Stages (all via sbatch; compute nodes only):
  cohort_lane1 --out C.csv                   the review's cohort rule, on today's meta and per-neuron counts
  extract  --cohort C.csv --work W [--det D] [--flags F]   one pass over detections and synapses -> W/*.npy
  neurons  --cohort C.csv --work W --chunk i --nchunks K   per-neuron counts -> W/neur_i.npz
  merge    --cohort C.csv --work W --out T.csv [--min-pre 20] [--min-det 20]
  compare  --out T.csv                       every cell against the committed table
"""
import argparse
import csv
import glob
import os

import numpy as np

# DCV_REPO: read inputs from another checkout (e.g. a run worktree) without writing into it (f3r_np, 2026-11-09).
REPO = os.environ.get("DCV_REPO") or os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
COMMITTED = os.path.join(REPO, "data/derived/presynapse/arbour_enrichment_decay.csv")
SYN = os.path.join(REPO, "data/fafb/fafb_783_synapses.parquet")
DET = os.path.join(REPO, "data/fafb/fafb_783_cell_dcv_v2_detections.parquet")
META = os.path.join(REPO, "data/fafb/fafb_783_meta.feather")
SWC = os.path.join(REPO, "data/fafb/swc_cache")
UM, FAR_UM = 1000.0, 3.0
EDGES_UM = [0, 1, 2, 5, 10, 20, 50]       # bin 0 is exactly at a presynapse-bearing node, then (0,1], ... >50
BANDS = ["0", "0-1", "1-2", "2-5", "5-10", "10-20", "20-50", ">50"]
COMPS = {2: (0, "axon"), 3: (1, "dendrite"), 4: (2, "linker"), 7: (3, "primary_neurite")}


def cohort_ids(path):
    with open(path) as fh:
        return [r["root_783"] for r in csv.DictReader(fh)]


def stage_cohort_lane1(a):
    """soma density > 0, status clean, intrinsic or descending, >= 800 objects, then the top soma-density decile."""
    import pandas as pd
    import pyarrow.compute as pc
    import pyarrow.feather as paf
    import pyarrow.parquet as pq
    m = paf.read_table(META).to_pandas()
    m["root_783"] = m["fafb_783_id"].astype(str)
    pf = pq.ParquetFile(a.det)
    n = pd.Series(dtype="int64")
    for g in range(pf.num_row_groups):      # by row group: 200M strings overflow one array
        vc = pc.value_counts(pc.cast(pf.read_row_group(g, columns=["root_783"]).column(0), "string").combine_chunks())
        n = n.add(pd.Series(vc.field("counts").to_numpy(), index=vc.field("values").to_numpy(zero_copy_only=False)), fill_value=0)
    m["n_obj"] = m.root_783.map(n).fillna(0)
    # The review ranked on the soma density of its day; that vintage is gone, so this is today's. A cohort check only.
    sp = os.path.join(REPO, "data/fafb/fafb_783_soma_dcv_density_scores_reannot_v2.parquet")
    st = pq.read_table(sp)
    idc = "fafb_783_id" if "fafb_783_id" in st.column_names else "root_id"
    dc = next(c for c in ("dcv_density_score", "dcv_density", "dcv_density_by_dcv_voxels", "soma_dcv_density") if c in st.column_names)
    dens = pd.Series(st.column(dc).to_numpy(zero_copy_only=False),
                     index=pc.cast(st.column(idc), "string").to_numpy(zero_copy_only=False))
    m["soma_dcv_density"] = m.root_783.map(dens[~dens.index.duplicated()])
    print(f"soma density: {sp}, column {dc}", flush=True)
    status_col = "status" if "status" in m else None
    keep = (m.soma_dcv_density > 0) & m.super_class.isin(["central_brain_intrinsic", "descending"]) & (m.n_obj >= 800)
    # EFFERENT RULE (ASB 2026-11-19; python/common/presyn_flow_rule.py): distance to own presynapse needs complete presynapses.
    # A no-op on this cohort (no FAFB central_brain_intrinsic / descending neuron is flow efferent; checked by
    # python/checks/check_presyn_efferent.py), stated so a future cohort change cannot let efferents in.
    keep &= m.flow.astype(str) != "efferent"
    if status_col:
        keep &= ~m[status_col].astype(str).str.contains("outlier_seg|outlier_bio|duplicate")
    else:
        print("WARNING: meta has no status column, the status exclusion is NOT applied", flush=True)
    c = m[keep]
    c = c[c.soma_dcv_density >= c.soma_dcv_density.quantile(0.9)]
    c[["root_783"]].to_csv(a.out, index=False)
    print(f"lane-1 cohort rule on {a.det}: {keep.sum():,} before the decile, {len(c):,} after "
          f"(the review had 2,676, 2,657 with an SWC)", flush=True)


def np_group_ids(path):
    """Sorted group_ids with is_np true, from a per-detection flag file. Names what it read."""
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    pf = pq.ParquetFile(path)
    for c in ("group_id", "is_np"):
        if c not in pf.schema_arrow.names:
            raise SystemExit(f"FATAL: {path} has no {c!r} column: {pf.schema_arrow.names}")
    t = pq.read_table(path, columns=["group_id", "is_np"])
    n_all = t.num_rows
    g = t.filter(pc.fill_null(t.column("is_np"), False)).column("group_id")
    g = np.unique(pc.cast(g, "uint64").combine_chunks().to_numpy(zero_copy_only=False))
    print(f"flags {path}: {n_all:,} rows, {len(g):,} distinct NP group_ids", flush=True)
    return g


def _extract(path, idcol, ids, tag, work, keep_groups=None):
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    vs = pa.array(ids, type=pa.string())
    pf = pq.ParquetFile(path)
    cols = [idcol, "x", "y", "z"] + (["group_id"] if keep_groups is not None else [])
    print(f"{tag}: {path}, {pf.metadata.num_rows:,} rows; columns {pf.schema_arrow.names[:30]}", flush=True)
    rc, xyz = [], []
    n_seen = n_kept = 0
    for g in range(pf.metadata.num_row_groups):
        t = pf.read_row_group(g, columns=cols)
        code = pc.index_in(pc.cast(t.column(idcol), pa.string()), value_set=vs)
        keep = pc.is_valid(code)
        if not pc.any(keep).as_py():
            continue
        t = t.filter(keep)
        c = pc.filter(code, keep).to_numpy(zero_copy_only=False).astype(np.int32)
        p = np.stack([pc.cast(t.column(k), pa.float64()).to_numpy(zero_copy_only=False) for k in "xyz"], axis=1)
        n_seen += len(c)
        if keep_groups is not None:
            gid = pc.cast(t.column("group_id"), pa.uint64()).to_numpy(zero_copy_only=False)
            j = np.searchsorted(keep_groups, gid)
            j[j == len(keep_groups)] = 0
            m = keep_groups[j] == gid
            c, p = c[m], p[m]
        n_kept += len(c)
        rc.append(c)
        xyz.append(p.astype(np.int32))
    rc, xyz = np.concatenate(rc), np.concatenate(xyz)
    if keep_groups is not None:
        print(f"  NP filter: {n_seen:,} cohort detections -> {n_kept:,} NP ({n_kept / max(n_seen, 1):.1%})", flush=True)
    if tag == "pre":     # one row per release SITE: dedup on coordinate, connector_id is not a site id
        key = np.concatenate([rc[:, None].astype(np.int64), xyz.astype(np.int64)], axis=1)
        _, k = np.unique(key, axis=0, return_index=True)
        print(f"  pre rows {len(rc):,} -> distinct sites {len(k):,}", flush=True)
        rc, xyz = rc[k], xyz[k]
    o = np.argsort(rc, kind="stable")
    rc, xyz = rc[o], xyz[o]
    np.save(os.path.join(work, f"{tag}_xyz.npy"), xyz)
    np.save(os.path.join(work, f"{tag}_off.npy"), np.searchsorted(rc, np.arange(len(ids) + 1)))
    print(f"  {tag}: {len(xyz):,} rows", flush=True)


def stage_extract(a):
    ids = cohort_ids(a.cohort)
    os.makedirs(a.work, exist_ok=True)
    print(f"cohort {len(ids):,}", flush=True)
    _extract(SYN, "pre", ids, "pre", a.work)
    _extract(a.det, "root_783", ids, "dcv", a.work, np_group_ids(a.flags) if a.flags else None)


def read_swc(path):
    x = np.loadtxt(path, comments="#", ndmin=2)
    if x.shape[0] < 2:
        return None
    nid = x[:, 0].astype(np.int64)
    rank = {v: i for i, v in enumerate(nid)}
    par = np.array([rank.get(int(v), -1) for v in x[:, 6].astype(np.int64)], dtype=np.int64)
    return x[:, 1].astype(np.int32), x[:, 2:5].astype(np.float64), par


def parent_first(par):
    """Node order with every parent before its children."""
    kids = [[] for _ in par]
    for i, p in enumerate(par):
        if p >= 0:
            kids[p].append(i)
    order, stack = [], [int(r) for r in np.flatnonzero(par < 0)]
    while stack:
        i = stack.pop()
        order.append(i)
        stack.extend(kids[i])
    return order


def neuron_counts(lab, xyz, par, pre_xyz, dcv_xyz):
    """(n_comp x n_band) detection counts and cable (nm), plus the number of unplaced detections."""
    from scipy.spatial import cKDTree
    nc, nb = len(COMPS), len(BANDS)
    elen = np.zeros(len(par))
    e = par >= 0
    elen[e] = np.linalg.norm(xyz[e] - xyz[par[e]], axis=1)
    tree = cKDTree(xyz)
    d = np.full(len(par), np.inf)
    d[tree.query(pre_xyz, k=1)[1]] = 0.0
    order = parent_first(par)
    for i in reversed(order):       # children before parents
        if par[i] >= 0:
            d[par[i]] = min(d[par[i]], d[i] + elen[i])
    for i in order:                 # parents before children
        if par[i] >= 0:
            d[i] = min(d[i], d[par[i]] + elen[i])
    band = np.digitize(d / UM, EDGES_UM, right=True)     # 0 -> 0, (0,1] -> 1, ..., >50 -> 7; inf -> 7
    band[~np.isfinite(d)] = -1      # a component holding no own presynapse has no distance
    comp = np.full(len(par), -1)
    for k, (j, _) in COMPS.items():
        comp[lab == k] = j
    ok = (comp >= 0) & (band >= 0)
    cab = np.zeros((nc, nb))
    np.add.at(cab, (comp[ok], band[ok]), elen[ok])
    obs = np.zeros((nc, nb), dtype=np.int64)
    n_far = 0
    if len(dcv_xyz):
        dd, dn = tree.query(dcv_xyz, k=1)
        near = dd <= FAR_UM * UM
        n_far = int((~near).sum())
        dn = dn[near]
        dn = dn[ok[dn]]
        np.add.at(obs, (comp[dn], band[dn]), 1)
    return obs, cab, n_far


def stage_neurons(a):
    ids = cohort_ids(a.cohort)
    pre_x, pre_o = np.load(f"{a.work}/pre_xyz.npy", mmap_mode="r"), np.load(f"{a.work}/pre_off.npy")
    dcv_x, dcv_o = np.load(f"{a.work}/dcv_xyz.npy", mmap_mode="r"), np.load(f"{a.work}/dcv_off.npy")
    sel = range(a.chunk, len(ids), a.nchunks)
    O, C, meta = [], [], []
    for i in sel:
        path = os.path.join(SWC, f"{ids[i]}.swc")
        n_pre, n_dcv = int(pre_o[i + 1] - pre_o[i]), int(dcv_o[i + 1] - dcv_o[i])
        s = read_swc(path) if os.path.exists(path) else None
        if s is None or n_pre == 0:
            meta.append((i, n_pre, n_dcv, 0, int(s is not None)))
            O.append(np.zeros((len(COMPS), len(BANDS)), dtype=np.int64))
            C.append(np.zeros((len(COMPS), len(BANDS))))
            continue
        ob, cb, far = neuron_counts(s[0], s[1], s[2], np.asarray(pre_x[pre_o[i]:pre_o[i + 1]], float),
                                    np.asarray(dcv_x[dcv_o[i]:dcv_o[i + 1]], float))
        O.append(ob)
        C.append(cb)
        meta.append((i, n_pre, n_dcv, far, 1))
    np.savez_compressed(f"{a.work}/neur_{a.chunk:04d}.npz", obs=np.array(O), cab=np.array(C), meta=np.array(meta))
    print(f"chunk {a.chunk}: {len(meta)} neurons", flush=True)


def stage_merge(a):
    fs = sorted(glob.glob(f"{a.work}/neur_*.npz"))
    Z = [np.load(f) for f in fs]
    obs, cab, meta = (np.concatenate([z[k] for z in Z]) for k in ("obs", "cab", "meta"))
    n_ids = len(cohort_ids(a.cohort))
    assert len(meta) == n_ids and len(np.unique(meta[:, 0])) == n_ids, (len(meta), n_ids, len(fs))
    has_swc = meta[:, 4] == 1
    gate = has_swc & (meta[:, 1] >= a.min_pre) & (meta[:, 2] >= a.min_det)
    print(f"cohort {n_ids:,}; with SWC {has_swc.sum():,}; pass >= {a.min_pre} presynapses and >= {a.min_det} detections: "
          f"{gate.sum():,}", flush=True)
    d_all, d_far = meta[gate, 2].sum(), meta[gate, 3].sum()
    print(f"detections in gated neurons {d_all:,}; placed on a labelled node {obs[gate].sum():,}; beyond {FAR_UM} um of "
          f"any node {d_far:,} ({d_far / max(d_all, 1):.1%})", flush=True)
    obs, cab = obs[gate].astype(float), cab[gate]
    rows = []
    for k, (j, name) in COMPS.items():
        o_, c_ = obs[:, j, :], cab[:, j, :]
        no, nc_ = o_.sum(1, keepdims=True), c_.sum(1, keepdims=True)
        inc = (no[:, 0] > 0) & (nc_[:, 0] > 0)      # the gate for this compartment's per-neuron statistics
        with np.errstate(divide="ignore", invalid="ignore"):
            enr = (o_[inc] / no[inc]) / (c_[inc] / nc_[inc])
        print(f"  {name}: {inc.sum():,} neurons with detections and cable there", flush=True)
        for b, lab in enumerate(BANDS):
            # THE COMMITTED cab_pooled IS NOT POOLED. It is the MEAN OVER NEURONS of each neuron's cable share in the band,
            # while obs_pooled really is pooled over detections, so a neuron with many detections weighs more on the top of
            # enr_pooled than on its bottom. The mean reproduces committed cable to ~0.003, the true pooled share misses by
            # up to 0.051. Kept, because it is what figure 3(c) shows; the like-for-like pair is written beside it
            # (cab_bycable, enr_bycable).
            op, cp = o_[:, b].sum() / o_.sum(), np.mean(c_[inc, b] / nc_[inc, 0])
            cb = c_[:, b].sum() / c_.sum()
            e = enr[:, b]
            rows.append(dict(comp=name, bin=b, obs_pooled=op, cab_pooled=cp,
                             enr_median_perneuron=np.nanmedian(np.where(np.isfinite(e), e, np.nan)),
                             pct_neurons_enriched=100 * np.mean(np.nan_to_num(e, posinf=0) > 1),
                             band=lab, enr_pooled=op / cp if cp else np.nan,
                             cab_bycable=cb, enr_bycable=op / cb if cb else np.nan,
                             n_neurons=int(inc.sum())))
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {a.out}", flush=True)


def stage_compare(a):
    rd = lambda p: {(r["comp"], r["band"]): r for r in csv.DictReader(open(p))}   # noqa: E731
    new, old = rd(a.out), rd(a.ref)
    assert set(new) == set(old), "row sets differ"
    print(f"{'comp':16s}{'band':7s}" + "".join(f"{c[:14]:>20s}" for c in ("obs_pooled", "cab_pooled", "enr_median", "pct_enr")))
    for key in old:
        v = [(float(new[key][c]), float(old[key][c])) for c in
             ("obs_pooled", "cab_pooled", "enr_median_perneuron", "pct_neurons_enriched")]
        print(f"{key[0]:16s}{key[1]:7s}" + "".join(f"{n:10.4g}/{o:<9.4g}" for n, o in v))
    for c in ("obs_pooled", "cab_pooled"):
        dif = [abs(float(new[k][c]) - float(old[k][c])) for k in old if k[0] in ("axon", "dendrite")]
        print(f"axon+dendrite {c}: max |new - committed| {max(dif):.4f}, median {np.median(dif):.4f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["cohort_lane1", "extract", "neurons", "merge", "compare"])
    ap.add_argument("--cohort")
    ap.add_argument("--work")
    ap.add_argument("--det", default=DET)
    ap.add_argument("--flags", help="per-detection flag parquet (group_id, is_np); restricts to is_np")
    ap.add_argument("--chunk", type=int, default=int(os.environ.get("SLURM_ARRAY_TASK_ID", 0)))
    ap.add_argument("--nchunks", type=int, default=1)
    ap.add_argument("--min-pre", type=int, default=20)
    ap.add_argument("--min-det", type=int, default=20)
    ap.add_argument("--out")
    ap.add_argument("--ref", default=COMMITTED, help="compare: the table to compare --out against")
    A = ap.parse_args()
    {"cohort_lane1": stage_cohort_lane1, "extract": stage_extract, "neurons": stage_neurons,
     "merge": stage_merge, "compare": stage_compare}[A.stage](A)
