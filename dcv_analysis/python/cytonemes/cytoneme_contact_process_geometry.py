#!/usr/bin/env python3
"""cytoneme_contact_process_geometry.py -- length and equivalent radius of the cell body processes of the contact analysis,
measured as the census measures them, so the paper's process rule (settings/cytoneme_definition.csv: min_length_um,
min_radius_um) can be applied to the contact analysis (python/cytonemes/cytoneme_soma_contact_analysis.py). O2 only.

The contact chain (O2 script npdcv/cyt_contact.sh) takes its processes from the NP-DCV screen (python/cytonemes/cytoneme_survey.py,
K = 2) and the mesh check (cytoneme_mesh_check.py); neither measures the length or the equivalent radius of the census
(cytoneme_mesh_census.py -> cytoneme_mesh_processes.segment()). Here every mesh-checked neuron's cached mesh crop
(RUN/cytoneme/contact/mesh_fafb{,_dnc}/mesh_<id>_{v,f}.csv.gz, um, soma-centred) is segmented with the same segment()
call as the census, and each called process is put on the mesh process that holds most of its NP-DCVs (each NP-DCV to the
nearest vertex of the soma-connected mesh, <= TOL_UM, as the census does).

    python cytoneme_contact_process_geometry.py --contact <RUN/cytoneme/contact> --out <file.csv> [--workers 8]
One row per called process (pid = <id>_p<proc>): n_dcv (its NP-DCVs), n_on_mesh (within TOL_UM of the mesh), mesh_proc
(-1 none: its NP-DCVs lie on no mesh process), n_on_proc and share_on_proc (of n_dcv), and that mesh process's length_um,
reach_um, r_eq_um, neck_um, elong (empty when mesh_proc is -1); status ok / no_mesh / failed (never dropped quietly).
No cut is applied here: the analysis reads the cuts from settings/cytoneme_definition.csv when it runs.
"""
import argparse
import os
import sys
import traceback
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cytoneme_mesh_processes as M  # noqa: E402

COLS = ["pid", "id", "proc", "status", "n_dcv", "n_on_mesh", "mesh_proc", "n_on_proc", "share_on_proc", "length_um", "reach_um",
        "r_eq_um", "neck_um", "elong", "n_mesh_procs", "error"]


def one(task):
    rid, mesh_dir, R, pn, pts, procs_called = task
    base = [dict(pid=f"{rid}_p{j}", id=rid, proc=int(j), status="ok", n_dcv=int((pts[:, 3] == j).sum())) for j in procs_called]
    try:
        if not os.path.exists(f"{mesh_dir}/mesh_{rid}_v.csv.gz"):
            for b in base: b["status"] = "no_mesh"
            return base
        v, f = M.read_mesh(mesh_dir, rid)
        vlab, procs, _ = M.segment(v, f, R, pn=pn)
        nid = np.flatnonzero(vlab > -9); tree = cKDTree(v[nid]) if len(nid) else None
        for b in base:
            q = pts[pts[:, 3] == b["proc"], :3]; b["n_mesh_procs"] = len(procs)
            if tree is None or not len(q):
                b.update(n_on_mesh=0, mesh_proc=-1, n_on_proc=0, share_on_proc=0.0); continue
            dd, j = tree.query(q); lab = np.where(dd <= M.TOL_UM, vlab[nid[j]], -9)
            b["n_on_mesh"] = int((lab > -9).sum()); on = lab[lab >= 0]
            if not len(on):
                b.update(mesh_proc=-1, n_on_proc=0, share_on_proc=0.0); continue
            k = int(np.bincount(on).argmax()); p = procs[k]
            b.update(mesh_proc=k, n_on_proc=int((on == k).sum()), share_on_proc=round(float((on == k).sum()) / len(q), 3),
                     length_um=round(p["length_um"], 3), reach_um=round(p["reach_um"], 3), r_eq_um=round(p["r_eq_um"], 3),
                     neck_um=round(p["neck_um"], 3), elong=round(p["elong"], 2))
        return base
    except Exception as e:  # noqa: BLE001 -- recorded as a status row, never silent
        traceback.print_exc()
        for b in base: b["status"] = "failed"; b["error"] = f"{type(e).__name__}: {str(e)[:200]}"
        return base


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--contact", required=True); ap.add_argument("--out", required=True); ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args(); sv = os.path.join(a.contact, "sv")
    tasks = []
    for pts_f, mc_f, mesh_dir in (("cytoneme_survey_exemplar_points_fafb.csv.gz", "cytoneme_mesh_check_fafb.csv", "mesh_fafb"),
                                  ("dnc_exemplar_points_fafb.csv.gz", "dnc_mesh_check_fafb.csv", "mesh_fafb_dnc")):
        E = pd.read_csv(os.path.join(sv, pts_f), dtype={"id": str}).drop_duplicates(["id", "x_um", "y_um", "z_um", "proc"])
        MC = pd.read_csv(os.path.join(sv, mc_f), dtype={"id": str})
        for rid, mc in MC.groupby("id"):
            e = E[E.id == rid]
            if not len(e):
                raise SystemExit(f"FATAL: mesh-checked neuron {rid} has no exemplar points in {pts_f}")
            pn = e[e.proc == -2][["x_um", "y_um", "z_um"]].to_numpy(float)
            pts = e[e.proc >= 0][["x_um", "y_um", "z_um", "proc"]].to_numpy(float)
            tasks.append((rid, os.path.join(a.contact, mesh_dir), float(e.R_surf_um.iloc[0]), pn if len(pn) else None, pts,
                          sorted(int(j) for j in mc.proc.unique())))
    print(f"{len(tasks)} neurons, {sum(len(t[5]) for t in tasks)} called processes", flush=True)
    rows = []
    with Pool(a.workers, maxtasksperchild=20) as pool:
        for i, r in enumerate(pool.imap_unordered(one, tasks, chunksize=1)):
            rows.extend(r)
            if i % 20 == 0: print(f"  {i}/{len(tasks)}", flush=True)
    d = pd.DataFrame(rows).reindex(columns=COLS).sort_values(["id", "proc"])
    if d.pid.duplicated().any():
        raise SystemExit("FATAL: a process id appears twice (a neuron is in both mesh-check tables)")
    tmp = a.out + ".tmp"; d.to_csv(tmp, index=False); os.replace(tmp, a.out)
    print("done", len(d), d.status.value_counts().to_dict(), "on a mesh process:", int((d.mesh_proc >= 0).sum()), flush=True)


if __name__ == "__main__":
    main()
