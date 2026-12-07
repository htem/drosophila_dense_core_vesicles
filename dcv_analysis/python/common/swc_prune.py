"""Twig pruning for SWC tables, one rule for every reader (R twin: R/startup/swc_prune.R, same algorithm).
DCV_TWIG_PRUNE_UM (um; default 0 = the table is returned unchanged): one pass over the tree as read, every terminal twig
(tip to the first branch point) SHORTER than this is dropped, the branch point itself is kept. A path from a tip to the
root without a branch point is never a twig. Labels, radii, coordinates and the root are untouched, and readers map DCVs
and synapses to the nearest surviving node because the prune happens at the read."""
import os

import numpy as np


def prune_um():
    v = os.environ.get("DCV_TWIG_PRUNE_UM", "")
    um = float(v) if v.strip() else 0.0
    if not np.isfinite(um) or um < 0:
        raise ValueError(f"DCV_TWIG_PRUNE_UM = {v!r} is not a length >= 0")
    return um


def keep_mask(node, parent, xyz, um):
    """Boolean mask of the rows that survive; node ids are arbitrary, parent < 0 or absent = root; xyz in nm."""
    n = len(node)
    idx = {int(v): i for i, v in enumerate(node)}
    pi = np.array([idx.get(int(p), -1) for p in parent], dtype=np.int64)
    nc = np.bincount(pi[pi >= 0], minlength=n)
    seg = np.zeros(n)
    c = pi >= 0
    seg[c] = np.linalg.norm(xyz[c] - xyz[pi[c]], axis=1)
    keep = np.ones(n, bool)
    for tip in np.where((nc == 0) & c)[0]:
        path, u, length = [], tip, 0.0
        while pi[u] >= 0 and nc[u] < 2:
            path.append(u)
            length += seg[u]
            u = pi[u]
        if nc[u] >= 2 and length < um * 1000.0:
            keep[path] = False
    return keep


def prune_table(w):
    """SWC rows (array: node, label, x, y, z, radius, parent; or a DataFrame with those seven columns in order)."""
    um = prune_um()
    if um == 0 or len(w) < 3:
        return w
    a = w.to_numpy(float) if hasattr(w, "iloc") else np.asarray(w, float)
    k = keep_mask(a[:, 0].astype(np.int64), a[:, 6].astype(np.int64), a[:, 2:5], um)
    return w[k].reset_index(drop=True) if hasattr(w, "iloc") else w[k]
