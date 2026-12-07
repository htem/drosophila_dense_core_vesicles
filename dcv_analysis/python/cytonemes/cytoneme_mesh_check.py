#!/usr/bin/env python3
"""Mesh check of the soma processes called by python/cytonemes/cytoneme_survey.py (S11 survey). O2 only.

The survey calls a process from NP-DCV geometry alone. Here each called process (K = 2) of the checked neurons is put
against the neuron's own mesh (FAFB: FlyWire v783 precomputed meshes, as O2 script f3r_main_fetch_meshes.py; BANC: the
graphene segmentation through CloudVolume with the O2 CAVE secret), with the S11d / S12g mesh rule:
  soma-connected mesh   the largest face-connected component of the mesh within R_surf + 3 um of the soma centre
  shell components      faces of the soma-connected mesh with every vertex 2-3 um past the calibrated surface (R_surf =
                        SURF_K x R, the survey's surface), split into face-connected components; width of a component =
                        2 x the median distance of its vertices from the radial line through its centroid
  primary component     the shell component nearest the primary-neurite path point 2.5 um past the surface
Verdict per process, from its NP-DCVs in the 2-3 um shell (each to the nearest soma-connected shell vertex):
  confirmed        >= half of them within 1.0 um of one non-primary shell component with width < 1 um (a thin
                   soma-attached process exists in the mesh where the DCVs are)
  broad            they map to a non-primary component >= 1 um wide (soma bulge / pear-shaped soma / thick neurite)
  primary          they map to the primary-neurite component
  not_attached     no soma-connected shell vertex within 1.0 um, but some mesh vertex of the neuron within 1.0 um (mesh
                   there is not connected to the soma within 3 um: own arbor passing, or a merged neighbour)
  off_mesh         no mesh vertex of the neuron within 1.0 um (detection outside the segment: assignment error)
A merged neighbour SOMA cannot pass: the survey keeps roots with one nucleus (BANC) and the DCV width rule rejects blobs.

    python cytoneme_mesh_check.py --dataset fafb --points <exemplar_points.csv.gz> --soma <cytoneme_survey_soma_fafb.csv.gz>
                                  --run <cytoneme_survey_run_fafb.json> --out <dir>
Writes <out>/cytoneme_mesh_check_<ds>.csv (one row per called process) and <out>/mesh_<id>_{v,f}.csv.gz (mesh within
R_surf + 8 um, um relative to the soma centre; faces 1-based; for the gallery).
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

SRC = {"fafb": "precomputed://gs://flywire_v141_m783",
       "banc": "graphene://https://data.proofreading.zetta.ai/segmentation/table/wclee_fly_cns_001"}
TOL_UM, CROP_UM, ATT_UM, WELD_UM = 1.0, 8.0, 3.0, 0.05   # DCVs sit INSIDE the mesh: up to a process radius from its surface


def fetch(cv, rid):
    m = cv.mesh.get(int(rid))
    m = m[int(rid)] if isinstance(m, dict) else m
    return np.asarray(m.vertices, float), np.asarray(m.faces, np.int64).reshape(-1, 3)


def face_components(f, keep, nv, v=None):
    """Face-connected components of the faces `keep` (bool per face); returns per-vertex label (-1 outside). With `v`
    (um), vertices of kept faces closer than WELD_UM are joined too: precomputed meshes are stitched from chunk fragments
    that need not share vertices, so face connectivity alone splits a neurite at chunk seams."""
    ff = f[keep]
    e = np.vstack([ff[:, [0, 1]], ff[:, [1, 2]], ff[:, [0, 2]]])
    if v is not None and len(ff):
        u = np.unique(ff.ravel())
        pr = cKDTree(v[u]).query_pairs(WELD_UM, output_type="ndarray")
        if len(pr):
            e = np.vstack([e, u[pr]])
    g = coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(nv, nv))
    n, lab = connected_components(g, directed=False)
    used = np.zeros(nv, bool); used[ff.ravel()] = True
    lab[~used] = -1
    return lab


def check_neuron(v_um, f, pts, R_surf):
    r = np.linalg.norm(v_um, axis=1); d = r - R_surf
    # soma-connected mesh
    near = np.all(d[f] <= ATT_UM, axis=1)
    lab = face_components(f, near, len(v_um), v_um)
    ok = lab >= 0
    big = np.bincount(lab[ok]).argmax() if ok.any() else -1
    soma_v = lab == big
    shell_f = np.all((d[f] >= 2.0) & (d[f] <= 3.0) & soma_v[f], axis=1)
    sl = face_components(f, shell_f, len(v_um), v_um) if shell_f.any() else np.full(len(v_um), -1)
    comps = {}
    for k in np.unique(sl[sl >= 0]):
        vv = v_um[sl == k]
        if len(vv) < 10:
            continue
        cen = vv.mean(0); u = cen / np.linalg.norm(cen); rel = vv - cen
        comps[k] = 2 * np.median(np.linalg.norm(rel - np.outer(rel @ u, u), axis=1))
    pn = pts[pts.proc == -2][["x_um", "y_um", "z_um"]].to_numpy()
    pr = np.linalg.norm(pn, axis=1) - R_surf
    pn_pt = pn[np.argmin(np.abs(pr - 2.5))] if len(pn) else None
    shell_idx = np.where(np.isin(sl, list(comps)))[0]
    prim = None
    if pn_pt is not None and len(shell_idx):
        prim = sl[shell_idx[np.argmin(np.linalg.norm(v_um[shell_idx] - pn_pt, axis=1))]]
    all_tree = cKDTree(v_um)
    sh_tree = cKDTree(v_um[shell_idx]) if len(shell_idx) else None
    rows = []
    for p in sorted(pts.loc[pts.cyt, "proc"].unique()):
        q = pts[(pts.proc == p) & (pts.d_um >= 2.0) & (pts.d_um <= 3.0)][["x_um", "y_um", "z_um"]].to_numpy()
        if len(q) == 0:
            rows.append(dict(proc=int(p), verdict="no_shell_dcv")); continue
        d_all = all_tree.query(q)[0]
        if sh_tree is not None:
            ds, js = sh_tree.query(q); cl = sl[shell_idx[js]]
        else:
            ds, cl = np.full(len(q), np.inf), np.full(len(q), -1)
        hit = ds <= TOL_UM
        if hit.mean() >= 0.5:
            k = pd.Series(cl[hit]).mode().iat[0]; w = comps[k]
            verdict = "primary" if k == prim else ("confirmed" if w < 1.0 else "broad")
        elif (d_all <= TOL_UM).mean() >= 0.5:
            k, w, verdict = -1, np.nan, "not_attached"
        else:
            k, w, verdict = -1, np.nan, "off_mesh"
        rows.append(dict(proc=int(p), n_shell_dcv=int(len(q)), share_on_shell=float(hit.mean()),
                         share_on_mesh=float((d_all <= TOL_UM).mean()), mesh_width_um=float(w), verdict=verdict,
                         n_shell_components=len(comps)))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True, choices=sorted(SRC))
    ap.add_argument("--points", required=True); ap.add_argument("--soma", required=True)
    ap.add_argument("--run", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--mesh-dir", default="", help="re-check from saved crops instead of fetching meshes")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    if a.mesh_dir:           # re-check from the crops a previous run wrote (mesh_<id>_{v,f}.csv.gz, um, soma-centred)
        cv = None
    else:
        from cloudvolume import CloudVolume
        if a.dataset == "banc":   # graphene needs the CAVE token
            import sys
            sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
            from common.cave import cave_client
            cl = cave_client()
            cv = CloudVolume(cl.info.segmentation_source(), use_https=True, progress=False, secrets=cl.auth.token)
        else:
            cv = CloudVolume(SRC[a.dataset], use_https=True, progress=False)
    surf_k = json.load(open(a.run))["call"]["surf_k"]
    so = pd.read_csv(a.soma, dtype={"id": str}).set_index("id")
    P = pd.read_csv(a.points, dtype={"id": str})
    P["cyt"] = P["cyt"].astype(str).isin(["True", "true", "1"])
    out = []
    for rid, pts in P.groupby("id"):
        r = so.loc[rid]; ctr = np.array([r.cx, r.cy, r.cz]); R_surf = surf_k * r.R_um
        if cv is None:
            v_um = pd.read_csv(os.path.join(a.mesh_dir, f"mesh_{rid}_v.csv.gz")).to_numpy(float)
            f = pd.read_csv(os.path.join(a.mesh_dir, f"mesh_{rid}_f.csv.gz")).to_numpy(np.int64) - 1
            for row in check_neuron(v_um, f, pts, R_surf):
                row.update(id=rid); out.append(row)
            continue
        try:
            v, f = fetch(cv, rid)
        except Exception as e:  # noqa: BLE001 -- written as a verdict row, never silent
            print(f"WARNING: mesh {rid}: {e}", flush=True)
            out.append(dict(id=rid, proc=-1, verdict="mesh_failed")); continue
        v_um = (v - ctr) / 1000.0
        keep = np.all(np.linalg.norm(v_um[f], axis=2) <= R_surf + CROP_UM, axis=1)
        used = np.unique(f[keep]); remap = -np.ones(len(v_um), np.int64); remap[used] = np.arange(len(used))
        pd.DataFrame(np.round(v_um[used], 4), columns=["x", "y", "z"]).to_csv(
            os.path.join(a.out, f"mesh_{rid}_v.csv.gz"), index=False)
        pd.DataFrame(remap[f[keep]] + 1, columns=["a", "b", "c"]).to_csv(              # 1-based for R
            os.path.join(a.out, f"mesh_{rid}_f.csv.gz"), index=False)
        for row in check_neuron(v_um, f, pts, R_surf):
            row.update(id=rid); out.append(row)
        print(f"{rid}: {[(x['proc'], x['verdict']) for x in out if x['id'] == rid]}", flush=True)
    pd.DataFrame(out).to_csv(os.path.join(a.out, f"cytoneme_mesh_check_{a.dataset}.csv"), index=False)


if __name__ == "__main__":
    main()
