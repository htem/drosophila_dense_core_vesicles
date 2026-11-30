#!/usr/bin/env python3
"""Per-DCV cluster calls for named neurons, with one calibre-matched random placement beside them.

Uses the detector of python/presynapse/offsyn_cluster_detector.py (imported, not restated) on:
  * the l-LNv neuron with the highest clustered share in data/derived/presynapse/offsyn_cluster_null_per_neuron.csv
    (the Figure S11 example panel, Meet Zandawala's request), and
  * the four SIFa neurons DNc01/DNc02 (two of them are not in the 6,944-neuron cohort, so they are
    run here directly from their v2 detections; same rule, same thresholds).

For each neuron writes
  data/fafb/offsyn_cluster_example_<root>_dcv.csv.gz     every DCV: xyz, off-synapse, soma-excluded, hot
  data/fafb/offsyn_cluster_example_<root>_pre.csv.gz     the neuron's own presynapses: xyz
  data/fafb/offsyn_cluster_example_<root>_cable.csv.gz   SWC nodes: xyz, radius, parent, label
  data/fafb/offsyn_cluster_example_<root>_null.csv.gz    one cal_elig placement: piece xyz and hot flag
and prints the observed and null cluster shares so the panel can quote them.

    python3 python/presynapse/offsyn_cluster_examples.py              # the l-LNv and SIFa set above
    python3 python/presynapse/offsyn_cluster_examples.py <root> ...   # named roots only, e.g. the Figure 3d, e
        exemplars (720575940622897639 m_NSC_DILP, 720575940606590338 VM1_lPN), drawn by
        R/figures/panels_cluster_exemplar_mesh.R; the summary CSV is not rewritten
"""
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.compute as pc
import pyarrow.dataset as ds
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from presynapse import offsyn_cluster_detector as A  # noqa: E402

OUT = os.path.join(A.REPO, "data/derived/presynapse")


def prepare(rid):
    """Everything the detector and its null need for one neuron: the DCVs, presynapses, skeleton, the soma-excluded
    cable pieces, the observed off-synapse pool and its cluster call. python/ipc_cluster_spacing.py (removed in dd1009f22d) reuses it."""
    D = ds.dataset(A.DET).to_table(columns=["x", "y", "z"], filter=pc.field("root_783") == rid).to_pandas()
    D = D[["x", "y", "z"]].to_numpy(float)
    s = ds.dataset(A.SYN).to_table(columns=["pre", "post", "x", "y", "z"],
                                   filter=(pc.field("pre") == rid) | (pc.field("post") == rid)).to_pandas()
    S = s[s.pre == rid][["x", "y", "z"]].to_numpy(float)
    lab, xyz, rad, pi, root = A.read_swc(os.path.join(A.SWC, rid + ".swc"))
    G, ch, L = A.tree_graph(xyz, pi)
    geo = dijkstra(G, directed=False, indices=root)
    ntree = cKDTree(xyz)
    _, ni = ntree.query(D, k=1)
    _, si = ntree.query(S, k=1)
    d2p = cKDTree(S).query(D, k=1)[0]
    peri = (geo[ni] <= A.PERI_UM) | (np.linalg.norm(D - xyz[root], axis=1) / 1000.0 <= A.SOMA_EUC_UM)
    traffic = A.subtree_counts(pi, root, np.bincount(si, minlength=len(xyz)))
    pcs = A.densify(xyz, rad, pi, ch, geo, traffic, lab)
    keep = (pcs["geo"] > A.PERI_UM) & (np.linalg.norm(pcs["xyz"] - xyz[root], axis=1) / 1000.0 > A.SOMA_EUC_UM)
    pc_ = {k: v[keep] for k, v in pcs.items()}
    pc_["vol"] = np.pi * pc_["r"] ** 2 * pc_["len"]
    pc_["d_pre"] = cKDTree(S).query(pc_["xyz"], k=1)[0]
    strat = A.strata_of(pc_["geo"], pc_["len"], np.ones(len(pc_["geo"]), bool))
    _, vox = np.unique(np.floor(pc_["xyz"] / A.VOX_NM).astype(np.int64), axis=0, return_inverse=True)
    vox = vox.ravel()
    pool = ~peri & (d2p > A.EXTRA_NM)
    pidx = cKDTree(pc_["xyz"]).query(D[pool], k=1)[1]
    hot, nhv = A.detector(pidx, vox, strat, pc_["vol"])
    # calibre-matched placement weights (cal_elig), exactly as in the null arm of offsyn_cluster_detector.py
    elig = pc_["d_pre"] > A.EXTRA_NM
    rb = np.quantile(pc_["r"][elig], np.linspace(0, 1, 11)[1:-1])
    b = np.searchsorted(rb, pc_["r"])
    lenb = np.bincount(b[elig], weights=pc_["len"][elig], minlength=10)
    dens = np.where(lenb > 0, np.bincount(b[pidx], minlength=10) / np.where(lenb > 0, lenb, 1), 0)
    w0 = pc_["len"] * dens[b]
    return dict(rid=rid, D=D, S=S, lab=lab, xyz=xyz, rad=rad, pi=pi, root=root, geo=geo, ni=ni, d2p=d2p, peri=peri,
                pc=pc_, strat=strat, vox=vox, pool=pool, pidx=pidx, hot=hot, nhv=nhv, elig=elig, w0=w0)


def cal_elig_placement(st, rng):
    """One calibre-matched random placement of the neuron's off-synapse pool (stratum counts kept) and its cluster
    call by the identical detector: (cable-piece index per placed DCV, hot flag, n hot voxels)."""
    pc_, strat, elig, w0 = st["pc"], st["strat"], st["elig"], st["w0"]
    Ns = np.bincount(strat[st["pidx"]], minlength=A.N_STRATA)
    sel = []
    for k in range(A.N_STRATA):
        if Ns[k] == 0:
            continue
        ww = w0 * ((strat == k) & elig)
        if ww.sum() <= 0:
            ww = pc_["len"] * (strat == k)
        sel.append(rng.choice(len(ww), size=Ns[k], replace=True, p=ww / ww.sum()))
    sel = np.concatenate(sel)
    hn, nhn = A.detector(sel, st["vox"], strat, pc_["vol"])
    return sel, hn, nhn


def run(rid, seed=1):
    st = prepare(rid)
    D, S, xyz, pool, hot, peri, pc_ = st["D"], st["S"], st["xyz"], st["pool"], st["hot"], st["peri"], st["pc"]
    sel, hn, nhn = cal_elig_placement(st, np.random.default_rng(seed))
    hot_all = np.zeros(len(D), bool)
    hot_all[np.where(pool)[0][hot]] = True
    # soma_um: Euclidean distance from the skeleton root (soma centre), so a sidecar can count the clusters just past
    # the soma exclusion (the S12(k) insulin-producing cell, review 2026-11-04)
    pd.DataFrame(dict(x=D[:, 0], y=D[:, 1], z=D[:, 2], d2p=st["d2p"], peri=peri, comp=st["lab"][st["ni"]], pool=pool,
                      hot=hot_all, soma_um=np.linalg.norm(D - xyz[st["root"]], axis=1) / 1000.0)).to_csv(os.path.join(OUT, f"offsyn_cluster_example_{rid}_dcv.csv.gz"), index=False)
    # the neuron's own presynapses (FlyWire nm, the detections' frame), drawn as red dots on the figure 3d, e renders
    pd.DataFrame(dict(x=S[:, 0], y=S[:, 1], z=S[:, 2])).to_csv(
        os.path.join(OUT, f"offsyn_cluster_example_{rid}_pre.csv.gz"), index=False)
    pd.DataFrame(dict(x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2], r=st["rad"], lab=st["lab"], parent=st["pi"],
                      geo=st["geo"])).to_csv(os.path.join(OUT, f"offsyn_cluster_example_{rid}_cable.csv.gz"), index=False)
    P = pc_["xyz"][sel]
    pd.DataFrame(dict(x=P[:, 0], y=P[:, 1], z=P[:, 2], hot=hn)).to_csv(
        os.path.join(OUT, f"offsyn_cluster_example_{rid}_null.csv.gz"), index=False)
    return dict(root_783=rid, n_dcv=len(D), n_arbour=int((~peri).sum()), n_pool=int(pool.sum()),
                n_hot=int(hot.sum()), hot_share=float(hot.mean()), hot_index=float(hot.sum() / (~peri).sum()),
                n_hot_vox=st["nhv"], null_cal_hot_share=float(hn.mean()), null_cal_hot_vox=nhn)


def main():
    cl = pd.read_csv(os.path.join(A.RV, "presynapse/offsyn_cluster_null_per_neuron.csv"), dtype={"root_783": str})
    ll = cl[cl.cell_type == A.LLNV_TYPE].sort_values("hot_index", ascending=False)
    meta = pd.read_feather(A.META, columns=["fafb_783_id", "cell_type", "side"])
    meta["fafb_783_id"] = meta.fafb_783_id.astype(str)
    sifa = meta[meta.cell_type.isin(["DNc01", "DNc02"])]
    todo = [ll.root_783.iloc[0]] + sifa.fafb_783_id.tolist()
    rows = [dict(run(r), cell_type=meta.set_index("fafb_783_id").cell_type.get(r)) for r in todo]
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(A.RV, "offsyn_cluster_examples_summary.csv"), index=False)
    print(out.round(4).to_string(index=False))


if __name__ == "__main__":
    if len(sys.argv) > 1:
        for r in sys.argv[1:]:
            print(run(r))
    else:
        main()
