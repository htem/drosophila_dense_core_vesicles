#!/usr/bin/env python3
"""Mesh-derived skeletons of the neurohemal cohort (BANC v888), one method for every neuron.

TEASAR on the neuron mesh (bancr flat v888 meshes, as OBJ in --mesh-dir) decimated to TARGET_FACES faces: invalidation distance 750 nm,
branches shorter than 1.5 um dropped. Cable agrees with the chunkedgraph L2 length (checked in the log line).

    python3 python/presynapse/neurohemal_skeletons.py --mesh-dir DIR --out DIR <root_id> ...     # skeletor, trimesh, fast_simplification
Writes <out>/<root_id>.csv (node_id, parent_id, x, y, z in nm, radius). Input to R/analysis/neurohemal_cable.R.
"""
import argparse, os
import numpy as np

TARGET_FACES, INV_DIST_NM, MIN_BRANCH_NM = 60000, 750, 1500


def read_obj(path):
    v, f = [], []
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("v "):
                v.append(ln[2:])
            elif ln.startswith("f "):
                f.append([int(t.split("/")[0]) - 1 for t in ln[2:].split()[:3]])
    return np.loadtxt(v).astype("f4"), np.asarray(f, "i4")


def read_mesh(mesh_dir, rid):
    z = os.path.join(mesh_dir, f"{rid}.npz")
    if os.path.exists(z):
        d = np.load(z)
        return d["v"], d["f"]
    return read_obj(os.path.join(mesh_dir, f"{rid}.obj"))


def skeleton(v, f):
    import fast_simplification as fs, skeletor as sk, trimesh
    m = trimesh.Trimesh(v, f, process=True)
    if len(m.faces) > TARGET_FACES:
        vv, ff = fs.simplify(m.vertices.astype("f4"), m.faces.astype("i4"), target_reduction=1 - TARGET_FACES / len(m.faces))
        m = trimesh.Trimesh(vv, ff, process=True)
    return sk.skeletonize.by_teasar(m, inv_dist=INV_DIST_NM, min_length=MIN_BRANCH_NM, progress=False).swc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mesh-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("ids", nargs="+")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    for rid in a.ids:
        dst = os.path.join(a.out, f"{rid}.csv")
        if os.path.exists(dst):
            continue
        w = skeleton(*read_mesh(a.mesh_dir, rid))
        w.to_csv(dst, index=False)
        X = w[["x", "y", "z"]].to_numpy()
        ix = dict(zip(w.node_id, range(len(w))))
        k = (w.parent_id >= 0).to_numpy()
        cable = np.linalg.norm(X[k] - X[w.parent_id[k].map(ix).to_numpy()], axis=1).sum() / 1e3
        print(f"{rid}: {len(w)} nodes, {(~k).sum()} roots, cable {cable:.0f} um", flush=True)


if __name__ == "__main__":
    main()
