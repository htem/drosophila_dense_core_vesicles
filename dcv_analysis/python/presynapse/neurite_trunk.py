#!/usr/bin/env python3
"""NP-DCVs along the TRUNK (primary neurite + linker, soma to where the arbour starts): helper for
R/process/neurite_trunk_measure.R (figure 3 panel d). The R producer calls this file;
run it through the R producer, not by hand, so the PROVENANCE row names one entry point.

TRUNK (skeleton only, the same rule in FAFB and BANC). The FAFB split gives neurosecretory types (m_NSC_DILP and others)
0 um of labelled trunk, so the SWC labels 4 + 7 cannot define it; they are used only to choose X and to check the rule.
  root     the SWC root. Checked against the soma centre (FAFB: centre of the neuron's soma-model cutout,
           --soma table); when the root is > ROOT_TOL_UM from it the tree is re-rooted at the node nearest the centre.
  main path  from the root, at each branch point follow the child with the most downstream cable (edge + subtree).
  end      the first branch point on the main path where the SECOND-largest child subtree (edge + subtree) holds >= X of
           the neuron's total cable. Side branches below X are not trunk. Branch points inside the soma zone (s < 0)
           do not end the trunk (the skeleton's soma is a hub of spokes there).
  soma     a5's exclusion (dcv_packets.pieces): a piece is kept when its geodesic distance from the root is > 5 um AND it
           is > 10 um (Euclidean) from the root node. s = 0 at the exclusion edge: the distal end of the last trunk
           piece that is not kept. Trunk length L = path distance from there to the end node.
  X        chosen by xscan: the X in 2-20% that minimises the median |skeleton end - label end| over neurons whose main
           path carries >= LAB_MIN_UM of labels 4/7 beyond the soma edge. Label end = path distance of the last node of
           the initial run of labels 4/7 on the main path (the root is not tested; its label is the soma's).
NP-DCVs (the triage NP-DCV call, settings/np_dcv_source.csv: the NP-only table np_dcv_table(ds); prep reads ONLY that
table and stops if its counts json does not name the active source's flags; under a partial (tier-1) source prep keeps only
neurons whose every DCV is called, with a WARNING, so a sample-only neuron cannot enter the cohort undercounted). Soma exclusion as a5 (nearest SWC node within 5 um geodesic, or within 10 um Euclidean of the
root); each remaining DCV takes its nearest 0.5 um piece (whole neuron, ALL pieces: a5 / dcv_packets take the nearest
KEPT piece, which piles DCVs just outside the soma cut onto the first trunk piece) and is kept when that piece is a
(kept) trunk piece. s_um = path position of the DCV's projection onto the piece's SWC edge; axis_dist_um = distance
from the DCV to that projection. off = > 1 um (Euclidean) from every own presynapse row. group_id = the NP table's
detection key (FAFB; joins per-DCV appearance), NaN where prep did not carry it. Per neuron: n_np (all), n_np_soma
(soma zone), n_np_arbour (all outside the soma zone), n_np_arbor_minus_trunk (outside soma and trunk), n_pre.
CABLE pieces (<= 0.5 um, trunk only; s_um = piece centre, len_um = piece length): radius_swc (nm, SWC interpolated), radius_mesh (nm, dcv_packets' mesh radius from
$DCV_SSL_DATA1/varicosity/fafb_verts; NA when no vertex file), side_branch_here (a branch node of any size lies in the
piece), n_own_presyn_1um (own presynapse rows within 1 um of the piece centre), mito (FAFB: piece centre within 0.5 um
of the bounding box of one of the neuron's own mitochondria, the FAFB mitochondria table mito_table_all.parquet; NA in BANC unless a
table is added), z_section (round(z / section thickness)).

Stages:  prep <ds> <out> <ntask> | measure <ds> <out> <task> <ntask> | merge <ds> <out> | xscan <ds> <ids_file> <outcsv>
BANC: the dataset table DS below holds the FAFB loader; the BANC track adds its entry (or a sibling file) without
changing the FAFB one.
"""
import glob
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.dataset as ds
import pyarrow.parquet as pq
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))   # python/ (the shared packages)
from presynapse import dcv_packets as DP          # noqa: E402  pieces() = a5 densify at 0.5 um + soma rule; DP.A = a5, DP.CV = varicosity
from fetch.fetch_data import o2_root, o2_path   # O2 copy, else the public copy
from common.np_dcv_source import np_dcv_table, np_dcv_flags, np_dcv_complete_roots, np_dcv_vintage   # the triage NP-DCV call

A, CV = DP.A, DP.CV
D1 = o2_root()
RF = o2_path("fig3_np_rebuild", "run_final_20261107")   # wt/: SWC cache, synapses, meta (no NP call)
DS = {
    "fafb": dict(
        det=np_dcv_table("fafb"),   # NP-only, cut from np_dcv_flags("fafb")
        det_counts=np_dcv_table("fafb") + ".counts.json",
        det_id="group_id",        # detection key: joins the NP table's per-DCV appearance (size, darkness; kind_placement)
        np_flag=os.path.basename(np_dcv_flags("fafb")), np_ds="fafb", root_col="root_783",
        swc=os.environ.get("F3R_TRUNK_SWC", os.environ.get("F3R_FAFB_SWC", os.path.join(RF, "wt", "data", "fafb", "swc_cache"))), swc_fmt="{}.swc",
        syn=os.path.join(RF, "wt", "data", "fafb", "fafb_783_synapses.parquet"),
        mito=os.path.join(os.environ.get("DCV_MITO", "/path/to/mitochondria"), "fafb_783_mito_table_all.parquet"),
        mito_vox=(16.0, 16.0, 40.0), section_nm=40.0,
        verts=os.environ.get("DCV_PACKETS_VERTS", os.path.join(D1, "varicosity", "fafb_verts")),
        meta=os.path.join(RF, "wt", "data", "fafb", "fafb_783_meta.feather"), meta_id="fafb_783_id"),
}
X_GRID = np.round(np.r_[np.arange(0.02, 0.2001, 0.01), 0.25, 0.3, 0.4, 0.5], 2)   # X is chosen in 2-20%; 25-50% reported only
if os.environ.get("F3R_X_GRID"):                       # "start,stop,step" (primary-neurite scan: 0.005,0.15,0.005)
    _a, _b, _c = (float(v) for v in os.environ["F3R_X_GRID"].split(","))
    X_GRID = np.round(np.arange(_a, _b + _c / 2, _c), 4)
# Labels whose initial run on the main path defines the label end: "4,7" = primary neurite + linker (trunk);
# "7" = primary neurite only (label 7 is the primary neurite, 4 the linker).
LAB_SET = tuple(int(v) for v in os.environ.get("F3R_LAB_SET", "4,7").split(","))
X_DEFAULT = float(os.environ.get("F3R_TRUNK_X", "nan"))
ROOT_TOL_UM = 5.0
LAB_MIN_UM = float(os.environ.get("F3R_LAB_MIN", "10"))
MIN_NP_PREP = 50           # prep keeps neurons with >= this many NP-DCVs in total (a necessary condition of the cohort)
COH_LEN = float(os.environ.get("F3R_COH_LEN", "50"))   # cohort: trunk >= 50 um and >= 50 NP-DCVs on the trunk
COH_N = int(os.environ.get("F3R_COH_N", "50"))         # (primary-neurite run: 30 / 30, with a cohort_50 column)
MITO_UM = 0.5


# ------------------------------------------------------------------------------------------------------------ tree
def reroot(pi, new):
    """Parent index array re-rooted at node `new` (reverse the path new -> old root)."""
    pi = pi.copy()
    path = [new]
    while pi[path[-1]] >= 0:
        path.append(pi[path[-1]])
    for a, b in zip(path[1:], path[:-1]):
        pi[a] = b
    pi[new] = -1
    return pi


def bfs_order(pi, root):
    n = len(pi)
    kids_ptr = np.argsort(pi, kind="stable")
    cnt = np.bincount(pi[pi >= 0], minlength=n)
    start = np.r_[0, np.cumsum(cnt)[:-1]] + int((pi < 0).sum())
    order = [root]
    k = 0
    while k < len(order):
        v = order[k]
        order.extend(kids_ptr[start[v]:start[v] + cnt[v]].tolist())
        k += 1
    return np.array(order), kids_ptr, start, cnt


def main_path(xyz, pi, root):
    """Main path from the root (most downstream cable at each branch point), with path distance (um), the side
    fraction at each path node (second-largest child branch / total cable) and the node's child count."""
    n = len(pi)
    L = np.zeros(n)
    c = pi >= 0
    L[c] = np.linalg.norm(xyz[c] - xyz[pi[c]], axis=1) / 1000.0
    order, kp, st, cnt = bfs_order(pi, root)
    down = np.zeros(n)
    for v in order[::-1]:
        p = pi[v]
        if p >= 0:
            down[p] += down[v] + L[v]
    total = down[root]
    path, side, nk = [root], [], []
    v = root
    while True:
        kids = kp[st[v]:st[v] + cnt[v]]
        nk.append(len(kids))
        if len(kids) == 0:
            side.append(0.0)
            break
        w = L[kids] + down[kids]
        o = np.argsort(-w, kind="stable")
        side.append(float(w[o[1]] / total) if len(kids) > 1 else 0.0)
        v = int(kids[o[0]])
        path.append(v)
    path = np.array(path)
    geo = np.r_[0.0, np.cumsum(L[path[1:]])]
    return dict(path=path, geo=geo, side=np.array(side), nk=np.array(nk), total=total, L=L)


def end_index(side, X):
    hit = np.where(side >= X)[0]
    return int(hit[0]) if len(hit) else len(side) - 1


def label_end(lab, path):
    """Index on the path of the last node of the initial run of labels LAB_SET (0 = none beyond the root)."""
    ok = np.isin(lab[path[1:]], LAB_SET)
    if not ok.size or not ok[0]:
        return 0
    bad = np.where(~ok)[0]
    return int(bad[0]) if len(bad) else len(path) - 1


def load_tree(ds_, rid, soma=None):
    """SWC through dcv_packets.pieces (a5 reader, 0.5 um pieces, soma rule); re-rooted at the soma when needed."""
    cfg = DS[ds_]
    DP.SWC = cfg["swc"]
    path = os.path.join(cfg["swc"], cfg["swc_fmt"].format(rid))
    lab, xyz, rad, pi, root = A.read_swc(path)
    info = dict(root_soma_um=np.nan, rerooted=False)
    if soma is not None and np.all(np.isfinite(soma)):
        d = np.linalg.norm(xyz - soma, axis=1) / 1000.0
        info["root_soma_um"] = float(d[root])
        if d[root] > ROOT_TOL_UM:
            new = int(np.argmin(d))
            pi = reroot(pi, new)
            root = new
            info["rerooted"] = True
    if info["rerooted"]:                                # pieces() reads the file; rebuild its output for the new root
        T = pieces_from(lab, xyz, rad, pi, root)
    else:
        T = DP.pieces(rid)
    T.update(info)
    return T


def pieces_from(lab, xyz, rad, pi, root):
    """dcv_packets.pieces() for an in-memory tree (used only after re-rooting)."""
    from scipy.sparse.csgraph import dijkstra
    G0, ch, L = A.tree_graph(xyz, pi)
    geo = dijkstra(G0, directed=False, indices=root)
    pcs = A.densify(xyz, rad, pi, ch, geo, np.zeros(len(xyz)), lab)
    k = np.maximum(1, np.ceil(L / DP.PIECE_UM).astype(int))
    e = np.repeat(np.arange(len(ch)), k)
    j = np.arange(len(e)) - np.repeat(np.cumsum(k) - k, k)
    pcs.update(edge=e, t0=j / k[e], t1=(j + 1) / k[e], par=CV.piece_tree(ch, xyz, pi))
    keep = (pcs["geo"] > A.PERI_UM) & (np.linalg.norm(pcs["xyz"] - xyz[root], axis=1) / 1000.0 > A.SOMA_EUC_UM)
    return dict(lab=lab, xyz=xyz, rad=rad, pi=pi, root=root, ch=ch, L=L, geo=geo, pcs=pcs, keep=keep)


def trunk_geometry(T, X):
    """Main path, trunk end for X, the trunk's pieces and s offsets. Returns a dict or None when there is no trunk."""
    M = main_path(T["xyz"], T["pi"], T["root"])
    path, geo_p = M["path"], M["geo"]
    ki = label_end(T["lab"], path)
    pcs, keep = T["pcs"], T["keep"]
    ch = T["ch"]
    pos_on_path = np.full(len(T["pi"]), -1)
    pos_on_path[path] = np.arange(len(path))
    child_of_edge = ch[pcs["edge"]]
    ip = pos_on_path[child_of_edge]                      # path index of each piece's child node (-1 off path)
    onpath = ip >= 1
    # s0 (independent of X): the soma exclusion edge on the main path = proximal end of the first kept path piece.
    # Pieces of the path that fall back inside the soma zone further out (rare) stay off the trunk but s runs on.
    kp_ = onpath & keep
    if not kp_.any():
        M["side_eff"] = M["side"]
        return dict(M=M, ke=0, ki=ki, L=0.0, s0=np.nan, trunk_pc=onpath & False, onpath=onpath)
    s0 = float((pcs["geo"][kp_] - pcs["len"][kp_] / 2).min())
    # branch points inside the soma zone do not end the trunk: there the skeleton's soma is a hub of spokes (FAFB
    # m_NSC_DILP roots: median 18.5 children over the 18 IPCs) and counting them ends half the IPC trunks at the soma (9/18 vs 18/18
    # >= 50 um on the local FAFB check)
    M["side_eff"] = np.where(geo_p >= s0, M["side"], 0.0)
    ke = end_index(M["side_eff"], X)
    geo_end = float(geo_p[ke])
    trunk_pc = onpath & (ip <= ke) & keep
    return dict(M=M, ke=ke, ki=ki, s0=s0, L=max(0.0, geo_end - s0), geo_end=geo_end, trunk_pc=trunk_pc,
                onpath=onpath, lab_end_geo=float(geo_p[ki]))


# ------------------------------------------------------------------------------------------------------------ xscan
def xscan_one(ds_, rid, soma=None):
    """Per X in X_GRID: skeleton trunk end and label end (path distance from the soma edge), for the choice of X."""
    T = load_tree(ds_, rid, soma)
    G = trunk_geometry(T, X_GRID[0])
    M = G["M"]
    s0 = G["s0"]
    lab_end = float(M["geo"][G["ki"]]) - s0
    has_split = bool(np.isin(T["lab"], (2, 3)).any())
    rows = []
    for X in X_GRID:
        ke = end_index(M["side_eff"], X)
        rows.append(dict(id=rid, X=X, skel_end_um=float(M["geo"][ke]) - s0, lab_end_um=lab_end, has_split_labels=has_split,
                         total_cable_um=M["total"], rerooted=T["rerooted"], root_soma_um=T["root_soma_um"]))
    return rows


# ------------------------------------------------------------------------------------------------------------ measure
def mesh_radius(rid, T, verts_dir):
    vpath = os.path.join(verts_dir, f"{rid}.npy")
    if not os.path.exists(vpath):
        return None
    pcs = T["pcs"]
    V = np.load(vpath).astype(float)
    r0, _ = CV.mesh_radius(V, pcs["xyz"])
    ok = np.isfinite(r0)
    if ok.sum() < 10:
        return None
    r0[~ok] = r0[ok][cKDTree(pcs["xyz"][ok]).query(pcs["xyz"][~ok])[1]]
    return CV.run_median3(r0, CV.graph_csr(pcs["par"], pcs["len"]))     # as dcv_packets.one()


def box_dist(p, lo, hi):
    d = np.maximum(np.maximum(lo - p, 0), p - hi)
    return np.sqrt((d ** 2).sum(axis=1))


def measure_one(ds_, rid, D, S, MI, soma, X, keep_rows):
    """One neuron. D: NP-DCV xyz (nm); S: own presynapse xyz; MI: own mito boxes (lo, hi nm) or None."""
    cfg = DS[ds_]
    GID = D[:, 3] if D.shape[1] > 3 else np.full(len(D), np.nan)    # detection key (group_id) where available
    D = D[:, :3]
    T = load_tree(ds_, rid, soma)
    G = trunk_geometry(T, X)
    pcs, keep, xyz, root = T["pcs"], T["keep"], T["xyz"], T["root"]
    M = G["M"]
    has_split = bool(np.isin(T["lab"], (2, 3)).any())
    row = dict(id=rid, status="ok", end_rule_X=X, trunk_len_um=G["L"], has_split_labels=has_split,
               total_cable_um=M["total"], rerooted=T["rerooted"], root_soma_um=T["root_soma_um"],
               n_np=len(D), n_pre=0 if S is None else len(S), end_side_frac=float(M["side"][G["ke"]]),
               n_branch_trunk=int(((M["nk"][1:G["ke"]]) >= 2).sum()) if G["ke"] > 1 else 0)
    if not np.isfinite(G.get("s0", np.nan)) or G["L"] <= 0:
        row.update(status="no trunk", n_np_trunk=0)
        return row, None, None
    tp = G["trunk_pc"]
    s0 = G["s0"]
    # label agreement
    lab_len = G["lab_end_geo"] - s0
    labs_tr = pcs["lab"][tp]
    row["lab_len_um"] = lab_len
    if has_split and lab_len >= LAB_MIN_UM:
        row["lab_end_diff_um"] = (G["geo_end"] - s0) - lab_len
    else:
        row["lab_end_diff_um"] = np.nan
    row["lab_overlap"] = float(np.isin(labs_tr, LAB_SET).mean()) if has_split and np.isin(T["lab"], LAB_SET).any() else np.nan
    # orientation of the trunk pieces to z (the section axis)
    e = pcs["edge"][tp]
    dv = T["xyz"][T["ch"][e]] - T["xyz"][T["pi"][T["ch"][e]]]
    nrm = np.linalg.norm(dv, axis=1)
    ang = np.degrees(np.arccos(np.clip(np.abs(dv[:, 2]) / np.maximum(nrm, 1e-9), 0, 1)))
    row["angle_to_z_deg"] = float(np.median(ang))
    # DCVs
    if len(D) == 0:
        row.update(n_np_trunk=0, n_np_trunk_off=0)
        return row, None, None
    ni = cKDTree(xyz).query(D)[1]
    peri = (T["geo"][ni] <= A.PERI_UM) | (np.linalg.norm(D - xyz[root], axis=1) / 1000.0 <= A.SOMA_EUC_UM)
    # nearest piece among ALL pieces (not only kept ones, as a5 / dcv_packets do): with "nearest kept piece", NP-DCVs just
    # outside the 10-um Euclidean soma cut whose nearest cable lies inside it were all moved onto the first kept trunk
    # piece and piled up at s = 0 (e.g. l-LNv: 76 NP-DCVs in 0.5 um, all 10.0-10.7 um from the root).
    # A DCV whose nearest piece is in the soma zone is dropped with the soma.
    near = cKDTree(pcs["xyz"]).query(D)[1]
    ok = ~peri & tp[near]
    di = np.where(ok)[0]
    pc_ = near[di]
    a = T["xyz"][T["ch"][pcs["edge"][pc_]]]
    b = T["xyz"][T["pi"][T["ch"][pcs["edge"][pc_]]]]
    ab = b - a
    t = np.einsum("ij,ij->i", D[di] - a, ab) / np.maximum(np.einsum("ij,ij->i", ab, ab), 1e-9)
    t = np.clip(t, pcs["t0"][pc_], pcs["t1"][pc_])
    proj = a + ab * t[:, None]
    Le = T["L"][pcs["edge"][pc_]]
    geo_child = T["geo"][T["ch"][pcs["edge"][pc_]]]
    s = np.clip(geo_child - t * Le - s0, 0.0, G["L"])
    axd = np.linalg.norm(D[di] - proj, axis=1) / 1000.0
    if S is not None and len(S):
        d2p = cKDTree(S).query(D[di])[0]
        off = d2p > A.EXTRA_NM
    else:
        off = np.ones(len(di), bool)
    row.update(n_np_arbour=int((~peri).sum()), n_np_soma=int(peri.sum()),
               n_np_arbor_minus_trunk=int((~peri).sum() - len(di)), n_np_trunk=int(len(di)), n_np_trunk_off=int(off.sum()),
               density_per_um=len(di) / G["L"])
    in_coh = (G["L"] >= COH_LEN) & (len(di) >= COH_N)
    row["cohort"] = bool(in_coh)
    if not (in_coh or rid in keep_rows):
        return row, None, None
    dcv = pd.DataFrame(dict(id=rid, s_um=s, axis_dist_um=axd, off=off, x=D[di, 0], y=D[di, 1], z=D[di, 2],
                            group_id=GID[di]))
    # cable pieces
    ti = np.where(tp)[0]
    rm = mesh_radius(rid, T, cfg["verts"]) if cfg.get("verts") else None
    s_pc = pcs["geo"][ti] - s0
    lo_pc, hi_pc = s_pc - pcs["len"][ti] / 2, s_pc + pcs["len"][ti] / 2
    br = M["path"][1:G["ke"] + 1][M["nk"][1:G["ke"] + 1] >= 2]
    br_s = T["geo"][br] - s0
    sb = np.zeros(len(ti), bool)
    if len(br_s):
        o = np.argsort(lo_pc)
        k = np.searchsorted(lo_pc[o], br_s, side="right") - 1
        k = k[(k >= 0)]
        sb[o[k]] = True
    if S is not None and len(S):
        npre = np.array([len(v) for v in cKDTree(S).query_ball_point(pcs["xyz"][ti], r=1000.0)])
    else:
        npre = np.zeros(len(ti), int)
    if MI is not None:
        lo, hi = MI
        if len(lo):
            cen = (lo + hi) / 2
            half = np.linalg.norm(hi - lo, axis=1).max() / 2
            tr = cKDTree(cen)
            cand = tr.query_ball_point(pcs["xyz"][ti], r=MITO_UM * 1000 + half)
            mito = np.array([bool(len(cc)) and bool((box_dist(pcs["xyz"][ti][q][None, :], lo[cc], hi[cc]) <= MITO_UM * 1000).any())
                             for q, cc in enumerate(cand)])
        else:
            mito = np.zeros(len(ti), bool)
    else:
        mito = np.full(len(ti), np.nan)
    cab = pd.DataFrame(dict(id=rid, s_um=s_pc, len_um=pcs["len"][ti], x=pcs["xyz"][ti, 0], y=pcs["xyz"][ti, 1], z=pcs["xyz"][ti, 2],
                            radius_swc=pcs["r"][ti], radius_mesh=rm[ti] if rm is not None else np.nan,
                            side_branch_here=sb, n_own_presyn_1um=npre, mito=mito,
                            z_section=np.round(pcs["xyz"][ti, 2] / cfg["section_nm"]).astype(int)))
    cab = cab.sort_values("s_um", kind="stable")
    row["has_mesh"] = rm is not None
    row["mito_frac"] = float(np.nanmean(mito.astype(float))) if MI is not None else np.nan
    return row, dcv.sort_values("s_um", kind="stable"), cab


# ------------------------------------------------------------------------------------------------------------ stages
def prep(ds_, out, ntask):
    cfg = DS[ds_]
    t0 = time.time()
    cj = json.load(open(cfg["det_counts"]))
    if cfg["np_flag"] not in cj.get("flags", ""):
        raise SystemExit(f"STOP: {cfg['det']} counts json does not name the {cfg['np_flag']} NP flags: {cj.get('flags')}")
    os.makedirs(os.path.join(out, "prep"), exist_ok=True)
    idc = [cfg["det_id"]] if cfg.get("det_id") else []
    t = ds.dataset(cfg["det"]).to_table(columns=[cfg["root_col"], "x", "y", "z"] + idc)
    print(f"NP table {t.num_rows:,} rows (counts json detections_np {cj.get('detections_np')}) {time.time()-t0:.0f}s",
          flush=True)
    if t.num_rows != cj.get("detections_np"):
        raise SystemExit("STOP: NP table row count differs from the counts json")
    root = pc.cast(t[cfg["root_col"]], pa.int64())
    cols_ = dict(root=root, x=t["x"], y=t["y"], z=t["z"])
    if idc:
        cols_["group_id"] = pc.cast(t[idc[0]], pa.int64())
    t = pa.table(cols_)
    cnt = t.group_by("root").aggregate([("root", "count")]).to_pandas()
    cnt.columns = ["root", "n_np"]
    swc_ok = cnt.root.astype(str).map(lambda r: os.path.exists(os.path.join(cfg["swc"], cfg["swc_fmt"].format(r))))
    cnt["has_swc"] = swc_ok
    done = np_dcv_complete_roots(cfg.get("np_ds", ds_))
    cnt["call_complete"] = True if done is None else cnt.root.astype(str).isin(done)
    if done is not None:
        print(f"WARNING: PARTIAL NP source ({np_dcv_vintage()}): {int((~cnt.call_complete).sum()):,} of {len(cnt):,} neurons "
              f"have only a sample of their DCVs called and cannot be trunk candidates", flush=True)
    cand = cnt[(cnt.n_np >= MIN_NP_PREP) & cnt.has_swc & cnt.call_complete].sort_values("root").reset_index(drop=True)
    cand["task"] = np.arange(len(cand)) % ntask
    cnt.to_csv(os.path.join(out, "prep", "np_counts.csv.gz"), index=False)
    cand.to_csv(os.path.join(out, "prep", "candidates.csv"), index=False)
    print(f"{len(cnt):,} neurons with NP-DCVs; {(cnt.n_np >= MIN_NP_PREP).sum():,} with >= {MIN_NP_PREP}; "
          f"{len(cand):,} with an SWC ({time.time()-t0:.0f}s)", flush=True)
    tk = pd.Series(cand.task.values, index=cand.root.values)
    mask = pc.is_in(t["root"], value_set=pa.array(cand.root.values))
    t = t.filter(mask)
    task_of = tk.reindex(t["root"].to_numpy()).to_numpy()
    for k in range(ntask):
        pq.write_table(t.filter(pa.array(task_of == k)), os.path.join(out, "prep", f"det_{k:03d}.parquet"))
    print(f"det written ({time.time()-t0:.0f}s)", flush=True)
    del t
    sids = pa.array(cand.root.astype(str).values)
    s = ds.dataset(cfg["syn"]).to_table(columns=["pre", "x", "y", "z"], filter=pc.field("pre").isin(sids))
    s = pa.table(dict(root=pc.cast(s["pre"], pa.int64()), x=s["x"], y=s["y"], z=s["z"]))
    task_of = tk.reindex(s["root"].to_numpy()).to_numpy()
    for k in range(ntask):
        pq.write_table(s.filter(pa.array(task_of == k)), os.path.join(out, "prep", f"syn_{k:03d}.parquet"))
    print(f"syn {s.num_rows:,} presynapse rows for {len(np.unique(s['root'].to_numpy())):,} candidates "
          f"({time.time()-t0:.0f}s)", flush=True)
    if cfg.get("mito"):
        cols = ["root_id", "x_min", "x_max", "y_min", "y_max", "z_min", "z_max", "x_nm", "y_nm", "z_nm"]
        mt = ds.dataset(cfg["mito"]).to_table(columns=cols, filter=pc.field("root_id").isin(pa.array(cand.root.values)))
        m = mt.to_pandas()
        vx, vy, vz = cfg["mito_vox"]
        chk = dict(x=float(np.median(np.abs((m.x_min + m.x_max) / 2 * vx - m.x_nm))),
                   y=float(np.median(np.abs((m.y_min + m.y_max) / 2 * vy - m.y_nm))),
                   z=float(np.median(np.abs((m.z_min + m.z_max) / 2 * vz - m.z_nm))))
        print(f"mito {len(m):,} rows; median |bbox centre - centroid| nm at voxel {cfg['mito_vox']}: {chk}", flush=True)
        json.dump(chk, open(os.path.join(out, "prep", "mito_voxel_check.json"), "w"))
        m = pd.DataFrame(dict(root=m.root_id.values, lo_x=m.x_min * vx, hi_x=(m.x_max + 1) * vx, lo_y=m.y_min * vy,
                              hi_y=(m.y_max + 1) * vy, lo_z=m.z_min * vz, hi_z=(m.z_max + 1) * vz))
        m["task"] = tk.reindex(m.root.values).values
        for k in range(ntask):
            m[m.task == k].drop(columns="task").to_parquet(os.path.join(out, "prep", f"mito_{k:03d}.parquet"), index=False)
    print(f"prep done ({time.time()-t0:.0f}s)", flush=True)


def by_root(path, cols):
    if not os.path.exists(path):
        return {}
    t = pd.read_parquet(path)
    if not len(t):
        return {}
    cols = [c for c in cols if c in t.columns]          # group_id only where prep wrote it
    t["root"] = t.root.astype(np.int64).astype(str)
    return {k: g[cols].to_numpy(np.float64) for k, g in t.groupby("root", sort=False)}


def measure(ds_, out, task, ntask, X, soma_csv, keep_ids=()):
    cfg = DS[ds_]
    P = os.path.join(out, "prep")
    cand = pd.read_csv(os.path.join(P, "candidates.csv"))
    ids = cand[cand.task == task].root.astype(np.int64).astype(str).tolist()
    lim = int(os.environ.get("F3R_LIMIT", "0"))
    if lim:
        ids = ids[:lim]
    only = os.environ.get("F3R_IDS", "")
    if only:
        ids = [i for i in ids if i in set(only.split(","))]
    D = by_root(os.path.join(P, f"det_{task:03d}.parquet"), ["x", "y", "z", "group_id"])
    S = by_root(os.path.join(P, f"syn_{task:03d}.parquet"), ["x", "y", "z"])
    MI = by_root(os.path.join(P, f"mito_{task:03d}.parquet"), ["lo_x", "lo_y", "lo_z", "hi_x", "hi_y", "hi_z"]) \
        if cfg.get("mito") else None
    soma = pd.read_csv(soma_csv, dtype={"id": str}).set_index("id") if soma_csv else None
    rows, dd, cc = [], [], []
    t0 = time.time()
    for k, rid in enumerate(ids):
        sm = soma.loc[rid, ["soma_x", "soma_y", "soma_z"]].to_numpy(float) if soma is not None and rid in soma.index else None
        mi = None
        if MI is not None:
            v = MI.get(rid, np.zeros((0, 6)))
            mi = (v[:, :3], v[:, 3:])
        try:
            r, d, c = measure_one(ds_, rid, D.get(rid, np.zeros((0, 3))), S.get(rid), mi, sm, X, set(keep_ids))
        except Exception as e:                     # one bad skeleton must not stop a task; written as a status, loudly
            r, d, c = dict(id=rid, status=f"error: {type(e).__name__}: {e}"), None, None
            print(f"WARNING {rid}: {type(e).__name__}: {e}", flush=True)
        rows.append(r)
        if d is not None:
            dd.append(d)
            cc.append(c)
        if (k + 1) % 200 == 0:
            print(f"task {task}: {k+1}/{len(ids)} ({time.time()-t0:.0f}s)", flush=True)
    W = os.path.join(out, "parts")
    os.makedirs(W, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(W, f"neurons_{task:03d}.csv"), index=False)
    if dd:
        pd.concat(dd).to_parquet(os.path.join(W, f"dcv_{task:03d}.parquet"), index=False)
        pd.concat(cc).to_parquet(os.path.join(W, f"cable_{task:03d}.parquet"), index=False)
    print(f"task {task} done: {len(ids)} neurons, {len(dd)} written ({time.time()-t0:.0f}s)", flush=True)


def merge(ds_, out):
    cfg = DS[ds_]
    W = os.path.join(out, "parts")
    fs = [f for f in sorted(glob.glob(os.path.join(W, "neurons_*.csv"))) if os.path.getsize(f) > 1]   # empty task = no ids
    N = pd.concat([pd.read_csv(f, dtype={"id": str}) for f in fs])
    meta = pd.read_feather(cfg["meta"], columns=[cfg["meta_id"], "cell_type", "super_class", "side", "flow"])
    meta["id"] = meta[cfg["meta_id"]].astype(str)
    N = N.merge(meta.drop(columns=cfg["meta_id"]), on="id", how="left")
    # The trunk starts at the soma, so the root must be one. Verified roots: a soma centre exists (root_soma_um, and
    # re-rooted when > ROOT_TOL_UM). Without a soma record the root is trusted except for neurons whose soma lies
    # outside the volume (flow afferent, FAFB ascending / sensory classes; the soma DCV exclusions), whose
    # root is a cut end.
    no_soma_cls = N.super_class.fillna("").str.startswith("sensory") | (N.super_class == "ascending") | (N.flow == "afferent")
    N["root_is_soma"] = np.where(N.root_soma_um.notna(), "verified", np.where(no_soma_cls, "no (soma outside volume)",
                                                                                 "unverified (no soma record)"))
    N["cohort_any_root"] = N.cohort.fillna(False).astype(bool)
    N["cohort"] = N.cohort_any_root & (N.root_is_soma != "no (soma outside volume)")
    N["cohort_50"] = N.cohort & (N.trunk_len_um >= 50) & (N.n_np_trunk >= 50)
    N["lab_diff_gt10"] = N.lab_end_diff_um.abs() > 10          # skeleton end vs label end, where labels exist
    N["lab_set"] = ",".join(map(str, LAB_SET))
    lead = ["id", "cell_type", "super_class", "side", "trunk_len_um", "n_np_trunk", "n_np_trunk_off", "end_rule_X",
            "lab_overlap", "lab_end_diff_um", "angle_to_z_deg", "has_split_labels"]
    N = N[lead + [c for c in N.columns if c not in lead]]
    N.to_csv(os.path.join(out, f"trunk_neurons_all_{ds_}.csv.gz"), index=False, float_format="%.5g")
    C = N[N.cohort.fillna(False).astype(bool)]
    C.to_csv(os.path.join(out, f"trunk_neurons_{ds_}.csv"), index=False, float_format="%.5g")
    coh = set(C.id)
    for kind in ("dcv", "cable"):
        fs = sorted(glob.glob(os.path.join(W, f"{kind}_*.parquet")))
        T = pd.concat([pd.read_parquet(f) for f in fs])
        T["id"] = T.id.astype(str)
        T["in_cohort"] = T.id.isin(coh)
        T.to_parquet(os.path.join(out, f"trunk_{kind}_{ds_}.parquet"), index=False)
        print(f"{kind}: {len(T):,} rows, {T.id.nunique():,} neurons ({T.in_cohort.sum():,} rows in cohort)")
    print("status:", N.status.str.split(":").str[0].value_counts().to_dict())
    print(f"cohort {len(C):,} of {len(N):,} measured")


def xscan(ds_, ids_file, outcsv, soma_csv):
    ids = [l.strip() for l in open(ids_file) if l.strip()]
    soma = pd.read_csv(soma_csv, dtype={"id": str}).set_index("id") if soma_csv else None
    rows = []
    for rid in ids:
        sm = soma.loc[rid, ["soma_x", "soma_y", "soma_z"]].to_numpy(float) if soma is not None and rid in soma.index else None
        try:
            rows += xscan_one(ds_, rid, sm)
        except Exception as e:
            print(f"WARNING {rid}: {type(e).__name__}: {e}", flush=True)
    pd.DataFrame(rows).to_csv(outcsv, index=False, float_format="%.5g")


if __name__ == "__main__":
    a = sys.argv[1:]
    soma_csv = os.environ.get("F3R_SOMA", "")
    if a[0] == "prep":
        prep(a[1], a[2], int(a[3]))
    elif a[0] == "measure":
        X = float(os.environ.get("F3R_TRUNK_X", "nan"))
        if not np.isfinite(X):
            raise SystemExit("STOP: set F3R_TRUNK_X (the X chosen by xscan)")
        keep = [s for s in os.environ.get("F3R_KEEP_IDS", "").split(",") if s]
        measure(a[1], a[2], int(a[3]), int(a[4]), X, soma_csv, keep)
    elif a[0] == "merge":
        merge(a[1], a[2])
    elif a[0] == "xscan":
        xscan(a[1], a[2], a[3], soma_csv)
    else:
        raise SystemExit(__doc__)
