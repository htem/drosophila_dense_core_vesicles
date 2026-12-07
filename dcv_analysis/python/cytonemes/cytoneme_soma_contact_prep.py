#!/usr/bin/env python3
"""cytoneme_soma_contact_prep.py -- build the cluster inputs of python/cytonemes/cytoneme_soma_contact.py (runs locally).

probes_fafb.json   one 'proc' probe per process the FAFB mesh check judged (cytoneme_mesh_check_fafb.csv + dnc_mesh_check_fafb.csv:
                   seeds = that process's NP-DCVs) and one 'pn' probe per checked neuron (its primary-neurite path, proc -2 rows);
                   all from the survey's exemplar points (soma-centred um) + the neurons table centre (nm).
matched_fafb.csv   per neuron with >= 1 confirmed process, up to 2 neurons with no candidate process (n_cand == 0, pn_ok), of
                   another type, soma volume within x1.25, nearest soma centres first; not themselves checked neurons.
    python python/cytonemes/cytoneme_soma_contact_prep.py <out_dir>
Run by O2 script npdcv/cyt_contact.sh (stage cytcontact of O2 script npdcv/run_all.sh) with CYT_SV set to the run's exemplar points and mesh check.
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

SV = os.environ.get("CYT_SV", "data/derived/cytoneme_survey")   # CYT_SV: the O2 run folder (O2 script npdcv/cyt_contact.sh)


def main(out):
    os.makedirs(out, exist_ok=True)
    N = pd.read_csv(f"{SV}/cytoneme_survey_neurons_fafb.csv.gz", dtype={"id": str})
    Ni = N.set_index("id")
    E = pd.concat([pd.read_csv(f"{SV}/cytoneme_survey_exemplar_points_fafb.csv.gz", dtype={"id": str}),
                   pd.read_csv(f"{SV}/dnc_exemplar_points_fafb.csv.gz", dtype={"id": str})], ignore_index=True)
    MC = pd.concat([pd.read_csv(f"{SV}/cytoneme_mesh_check_fafb.csv", dtype={"id": str}),
                    pd.read_csv(f"{SV}/dnc_mesh_check_fafb.csv", dtype={"id": str})], ignore_index=True)
    probes = []
    for rid, g in E.groupby("id"):
        r = Ni.loc[rid]; ctr = np.array([r.cx, r.cy, r.cz]); Rs = float(g.R_surf_um.iloc[0])
        pts = g[g.proc != -2]
        path = g[g.proc == -2][["x_um", "y_um", "z_um"]].to_numpy() * 1000 + ctr
        dcv = pts[pts.d_um >= 0.5][["x_um", "y_um", "z_um"]].to_numpy() * 1000 + ctr
        for j in MC[MC.id == rid].proc.unique():
            sd = pts[pts.proc == j][["x_um", "y_um", "z_um"]].to_numpy() * 1000 + ctr
            probes.append(dict(pid=f"{rid}_p{j}", root=int(rid), kind="proc", ctr=ctr.tolist(), Rs=Rs, seeds=sd.tolist(), path=path.tolist(),
                               dcv=dcv.tolist()))
        probes.append(dict(pid=f"{rid}_pn", root=int(rid), kind="pn", ctr=ctr.tolist(), Rs=Rs, seeds=None, path=path.tolist(), dcv=dcv.tolist()))
    json.dump(probes, open(os.path.join(out, "probes_fafb.json"), "w"))
    src = MC[MC.verdict == "confirmed"].id.unique()
    pool = N[(N.n_cand == 0) & (N.pn_ok) & N.cell_type.notna()].reset_index(drop=True)
    tr = cKDTree(pool[["cx", "cy", "cz"]].to_numpy()); used = set(E.id); rows = []
    for rid in src:
        r = Ni.loc[rid]; dist, ix = tr.query([r.cx, r.cy, r.cz], k=400); got = 0
        for d_, i in zip(dist, ix):
            q = pool.iloc[i]
            if q.cell_type == r.cell_type or q.id in used or abs(np.log(q.soma_vol_um3 / r.soma_vol_um3)) > np.log(1.25):
                continue
            rows.append(dict(id=q.id, src=rid, src_type=r.cell_type, type=q.cell_type, dist_um=d_ / 1000, vol_ratio=q.soma_vol_um3 / r.soma_vol_um3))
            used.add(q.id); got += 1
            if got == 2:
                break
    pd.DataFrame(rows).to_csv(os.path.join(out, "matched_fafb.csv"), index=False)
    print(f"{len(probes)} probes, {len(rows)} matched neurons for {len(src)} sources")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "o2in")
