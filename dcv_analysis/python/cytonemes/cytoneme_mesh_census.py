#!/usr/bin/env python3
"""Mesh-based soma-process census: a descriptive, mesh-based process count per neuron.
O2 only (meshes: FAFB FlyWire v783 precomputed; BANC graphene with the CAVE token).

Per neuron of the cohort list (R/analysis/cytoneme_census_cohort.R: every neuron of the DCV-rich types the survey scored, a
DCV-poor reference sample of the same size, and the named types of 3d / 3e): fetch the mesh, crop it to R_surf + 8 um of
the survey's soma centre (R_surf = SURF_K x R, the survey's calibrated surface), segment soma processes with the mesh rule
(python/cytonemes/cytoneme_mesh_processes.py segment(): voxel opening, tubes with a neck, not lobes), put the survey's NP-DCVs
(d <= 6 um past the surface; final-chain NP table) on the nearest neuron mesh vertex (<= 1 um), and count.
  neuron row   n_proc (soma processes), n_proc_np (carrying >= 1 NP-DCV), n_np_on_proc, total / median process length,
               n_np_window (NP-DCVs d 0-6 um), status (ok / mesh_failed / no_swc / empty)
  process row  length (stand-off from the soma tissue), reach past R_surf, equivalent radius, neck width, n NP-DCVs

    python cytoneme_mesh_census.py --ds fafb --cohort cohort_fafb.csv --part 0 --nparts 6 --workers 12 --cache <survey cache>
           --run cytoneme_survey_run_fafb.json --out <dir>
"""
import argparse
import json
import os
import sys
import time
import traceback
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import cytoneme_mesh_processes as M  # noqa: E402
import cytoneme_survey as S  # noqa: E402

G = {}


def init(ds, cache, surf_k):
    from cloudvolume import CloudVolume
    if ds == "banc":
        from common.cave import cave_client
        cl = cave_client()
        G["cv"] = CloudVolume(cl.info.segmentation_source(), use_https=True, progress=False, secrets=cl.auth.token)
    else:
        G["cv"] = CloudVolume("precomputed://gs://flywire_v141_m783", use_https=True, progress=False)
    G["ds"] = ds; G["surf_k"] = surf_k; G["cfg"] = S.CFG[ds]


def one(task):
    rid, cx, cy, cz, R_um, P, dR = task
    ds = G["ds"]; R = G["surf_k"] * R_um; ctr = np.array([cx, cy, cz])
    row = dict(id=rid, R_surf_um=R, status="ok")
    t0 = time.time()
    try:
        cfg = G["cfg"]; f = os.path.join(cfg["swc"], cfg["swc_fmt"].format(rid))
        if not os.path.exists(f):
            row["status"] = "no_swc"; return row, []
        _, xyz, _, pi = S.read_swc(f)
        path = S.primary_path(xyz, pi, ctr, R_um)
        if path is None:
            row["status"] = "no_path"; return row, []
        pn = (path - ctr) / 1000.0
        for attempt in range(3):
            try:
                m = G["cv"].mesh.get(int(rid)); m = m[int(rid)] if isinstance(m, dict) else m; break
            except Exception:  # noqa: BLE001
                if attempt == 2: raise
                time.sleep(5)
        v = (np.asarray(m.vertices, float) - ctr) / 1000.0; fc = np.asarray(m.faces, np.int64).reshape(-1, 3)
        keep = np.all(np.linalg.norm(v[fc], axis=2) <= R + 8.0, axis=1)
        if not keep.any():
            row["status"] = "empty"; return row, []
        used = np.unique(fc[keep]); remap = -np.ones(len(v), np.int64); remap[used] = np.arange(len(used))
        v = v[used]; fc = remap[fc[keep]]
        vlab, procs, info = M.segment(v, fc, R, pn=pn)
        d = ((dR + R_um) / R_um - G["surf_k"]) * R_um                     # past the calibrated surface
        Q = P / 1000.0; w = (d >= 0) & (d <= 6.0); Q = Q[w]
        nid = np.flatnonzero(vlab > -9)
        lab = np.full(len(Q), -9)
        if len(nid) and len(Q):
            dd, j = cKDTree(v[nid]).query(Q); lab = np.where(dd <= M.TOL_UM, vlab[nid[j]], -9)
        prow = []
        for i, p in enumerate(procs):
            prow.append(dict(id=rid, proc=i, length_um=round(p["length_um"], 3), reach_um=round(p["reach_um"], 3),
                             r_eq_um=round(p["r_eq_um"], 3), neck_um=round(p["neck_um"], 3), elong=round(p["elong"], 2),
                             n_np=int((lab == i).sum())))
        npp = np.array([r_["n_np"] for r_ in prow]) if prow else np.zeros(0)
        L_ = np.array([r_["length_um"] for r_ in prow]) if prow else np.zeros(0)
        row.update(n_proc=len(procs), n_proc_np=int((npp > 0).sum()), n_np_on_proc=int(npp.sum()),
                   len_total_um=float(L_.sum()), len_median_um=float(np.median(L_)) if len(L_) else np.nan,
                   n_np_window=int(w.sum()), n_candidates=len(info["pieces"]), sec=round(time.time() - t0, 1))
        return row, prow
    except Exception as e:  # noqa: BLE001 -- recorded as a status row, never silent
        row["status"] = "failed"; row["error"] = f"{type(e).__name__}: {str(e)[:200]}"
        return row, []


NCOL = ["id", "R_surf_um", "status", "n_proc", "n_proc_np", "n_np_on_proc", "len_total_um", "len_median_um", "n_np_window",
        "n_candidates", "sec", "error"]
PCOL = ["id", "proc", "length_um", "reach_um", "r_eq_um", "neck_um", "elong", "n_np"]


def read_table(f, cols):
    """A census table; a missing file or one without a header (no rows were written) is an empty table with `cols`."""
    try:
        return pd.read_csv(f, dtype={"id": str})
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return pd.DataFrame(columns=cols)


def save_tables(rows, prows, fn, fp):
    """Both temporaries first, then processes before neurons: the neurons file never lists a neuron whose processes are not on disk."""
    tn, tp = (f.replace(".csv.gz", ".tmp.csv.gz") for f in (fn, fp))
    for d, t, cols in ((prows, tp, PCOL), (rows, tn, NCOL)):
        d = pd.DataFrame(d); d.reindex(columns=cols + [c for c in d.columns if c not in cols]).to_csv(t, index=False)
    os.replace(tp, fp); os.replace(tn, fn)


def restart(fn, fp, ids):
    """Rows of an earlier run of this part to keep: its neurons (in `ids`, not failed) and their processes. A neuron
    with n_proc > 0 and no process row is redone."""
    old = read_table(fn, NCOL); old = old[(old.status != "failed") & old.id.isin(ids)]
    op = read_table(fp, PCOL); op = op[op.id.isin(old.id)]
    lost = (old.n_proc > 0) & ~old.id.isin(op.id)
    if lost.any():
        print(f"WARNING restart: {int(lost.sum())} neurons with n_proc > 0 have NO process rows in {fp}; redone", flush=True)
        old = old[~lost]
    return old.to_dict("records"), op.to_dict("records")


def main():
    ap = argparse.ArgumentParser()
    for k in ("ds", "cohort", "cache", "run", "out"): ap.add_argument(f"--{k}", required=True)
    ap.add_argument("--part", type=int, default=0); ap.add_argument("--nparts", type=int, default=1); ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    surf_k = json.load(open(a.run))["call"]["surf_k"]
    co = pd.read_csv(a.cohort, dtype={"id": str})
    co = co.iloc[a.part::a.nparts].reset_index(drop=True)
    so = pd.read_csv(os.path.join(a.cache, f"cytoneme_survey_soma_{a.ds}.csv.gz"), dtype={"id": str})
    so["k"] = np.arange(len(so)); so = so.set_index("id")
    co = co[co.id.isin(so.index)]
    ks = so.loc[co.id, "k"].to_numpy()
    import pyarrow.parquet as pq, pyarrow.compute as pc, pyarrow as pa
    t = pq.read_table(os.path.join(a.cache, f"cytoneme_survey_points_{a.ds}.parquet"), columns=["k", "dx", "dy", "dz", "d"])
    t = t.filter(pc.is_in(t.column("k"), value_set=pa.array(ks.astype(np.int32))))
    pts = t.to_pandas(); grp = pts.groupby("k").indices
    PX = pts[["dx", "dy", "dz"]].to_numpy(float); PD = pts.d.to_numpy(float)
    tasks = []
    for rid in co.id:
        r = so.loc[rid]; ii = grp.get(int(r.k), np.array([], int))
        tasks.append((rid, r.cx, r.cy, r.cz, r.R_um, PX[ii], PD[ii]))
    tasks.sort(key=lambda x: -x[4])                       # big somata first (they take longest)
    print(f"{a.ds} part {a.part}/{a.nparts}: {len(tasks)} neurons", flush=True)
    rows, prows = [], []; t0 = time.time()
    fn, fp = (os.path.join(a.out, f"census_{k}_{a.ds}_{a.part}.csv.gz") for k in ("neurons", "processes"))
    rows, prows = restart(fn, fp, set(co.id)); done = {r["id"] for r in rows}; tasks = [t for t in tasks if t[0] not in done]
    if done: print(f"restart: {len(done)} neurons kept, {len(tasks)} to do", flush=True)
    def save(): save_tables(rows, prows, fn, fp)
    with Pool(a.workers, initializer=init, initargs=(a.ds, a.cache, surf_k), maxtasksperchild=50) as pool:
        for i, (row, pr) in enumerate(pool.imap_unordered(one, tasks, chunksize=1)):
            rows.append(row); prows.extend(pr)
            if i % 200 == 0:
                print(f"  {i}/{len(tasks)} ({time.time() - t0:.0f} s)", flush=True)
                save()
    save()
    print("done", len(rows), pd.Series([r["status"] for r in rows], dtype=str).value_counts().to_dict(), f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
