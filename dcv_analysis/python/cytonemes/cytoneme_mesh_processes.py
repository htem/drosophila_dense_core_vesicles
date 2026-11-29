#!/usr/bin/env python3
"""Soma processes segmented from the MESH (not from NP-DCVs), for the Figure 3e / S11 cytoneme galleries (ASB 2026-11-12:
"colour the processes themselves") and the positive-control recall audit. One rule for every neuron:

  window       mesh within L = R_surf + 6 um of the soma centre (the survey's centre and calibrated surface R_surf =
               SURF_K x R, the surface the NP-DCV screen uses)
  neuron       the welded (0.05 um) face-connected piece of the crop holding most vertices inside R_surf; only it is
               segmented (own neurites that join the soma outside the window and neighbours are drawn grey, never processes)
  solid        the piece voxelised at VOX_UM (0.08 um): surface rasterised and closed by one dilation, exterior flooded from
               the outer shell of the window (cut neurite ends closed by a wall WALL_UM inside the window edge)
  soma tissue  morphological opening of the solid with a ball of radius THIN_R_UM (0.5 um): everything a 0.5-um ball fits in
  primary      solid within (local radius + PN_PAD_UM) of the survey's skeleton main path, past the surface
  soma process a connected piece the opening removed, more than SKIN_UM (0.25 um) off the soma tissue (surface roughness
               excluded), that touches the soma tissue or the primary neurite within PN_NEAR_UM (1 um) of the surface,
               stands >= TWIG_UM (0.5 um) off the soma tissue (nat::prune_twigs), has an equivalent cross-section radius
               < THIN_R_UM (median over 1-um slabs 0.5-3 um from the soma) and is not a flat lamella (local planarity
               sqrt(l2 / l3) < SHEET_PLANARITY, 2.5); a piece's later branches belong to the same process
Each soma process gets an id; vertices get the id (or -1 soma tissue / -2 primary / -3 other neuron mesh / -9 outside the
window or not on the soma-connected piece). Recall against the screen: every process the NP-DCV screen called
(cytoneme_survey_processes_<ds>, cyt_k2) and its mesh verdict is put on the mesh process its shell NP-DCVs (2-3 um, per-DCV
screen labels of the exemplar points) fall in (nearest neuron vertex within 1 um).

    python python/cytonemes/cytoneme_mesh_processes.py --out data/derived/cytoneme_survey
Writes <out>/gallery_mesh_processes.csv (one row per mesh process), gallery_mesh_recall.csv (one row per tile),
gallery_screen_on_mesh.csv, gallery_tile_planes.csv (drawing plane per tile) and
data/cache/cytoneme_survey/mesh_gallery_labels/<id>_vlab.csv.gz (per-vertex label, in the crop's vertex order).
"""
import argparse
import os

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.spatial import cKDTree

WELD_UM, CROP_PAD_UM, LEVEL_UM, THIN_R_UM, TWIG_UM, PN_NEAR_UM, TOL_UM, PN_ANCHOR_UM, PN_PAD_UM = 0.05, 6.0, 0.2, 0.5, 0.5, 1.0, 1.0, 3.0, 0.4
VOX_UM, WALL_UM, SEED_UM, SKIN_UM, SHEET_PLANARITY = 0.08, 0.25, 1.5, 0.25, 2.5
NECK_MAX_UM, ELONG_MIN = 1.2, 2.0      # set on a positive-control check
BASE_STEPS = (0.5, 1.0, 1.5, 2.0)
LOBE_TUBE_MIN_UM = 1.0                   # a tube beyond a lobe must run >= 1 um past the cut        # cuts (um off the soma tissue) at which a lobe's tube is tested on its own
CYT = "data/derived/cytoneme_survey"
CACHE = "data/cache/cytoneme_survey"
TILES = [  # (dataset, id, label, mesh dir)
    ("banc", "720575941505232578", "s-LNv_b", f"{CACHE}/audit/mesh_banc"),   # crop of the recall-audit O2 job (CAVE mesh)
    ("fafb", "720575940625733351", "DNc02", f"{CACHE}/mesh_fafb_dnc"),
    ("fafb", "720575940606967730", "KCg-m", f"{CACHE}/mesh_fafb"),
    ("fafb", "720575940632231193", "OCC02b", f"{CACHE}/mesh_fafb"),
    ("fafb", "720575940618322833", "Dm20", f"{CACHE}/mesh_fafb"),
    ("fafb", "720575940632991815", "DNc01", f"{CACHE}/mesh_fafb_dnc"),
]
# the S11 survey gallery (cell_dcv_s11_cytoneme_survey_gallery_fafb; .cyt_picks: per type the checked neuron whose
# verdict-matching process has the most shell NP-DCVs), drawn with the same rule
S11_TILES = [
    ("fafb", "720575940629970704", "TmY15", f"{CACHE}/mesh_fafb"),
    ("fafb", "720575940606967730", "KCg-m", f"{CACHE}/mesh_fafb"),
    ("fafb", "720575940632231193", "OCC02b", f"{CACHE}/mesh_fafb"),
    ("fafb", "720575940618322833", "Dm20", f"{CACHE}/mesh_fafb"),
    ("fafb", "720575940631973089", "s-LNv_b", f"{CACHE}/mesh_fafb"),
    ("fafb", "720575940627669912", "T1 (rejected)", f"{CACHE}/mesh_fafb"),
]
SURF_K = {"fafb": 1.25, "banc": 1.35}


def read_mesh(d, rid, stem="mesh"):
    v = pd.read_csv(f"{d}/{stem}_{rid}_v.csv.gz").to_numpy(float)
    f = pd.read_csv(f"{d}/{stem}_{rid}_f.csv.gz").to_numpy(np.int64) - 1
    return v, f


def graph(v, f, keep_v=None):
    """Edge list (with lengths) of the mesh plus weld edges; keep_v restricts to vertices."""
    e = np.vstack([f[:, [0, 1]], f[:, [1, 2]], f[:, [0, 2]]])
    u = np.unique(f.ravel())
    pr = cKDTree(v[u]).query_pairs(WELD_UM, output_type="ndarray")
    if len(pr):
        e = np.vstack([e, u[pr]])
    e = np.unique(np.sort(e, axis=1), axis=0)
    if keep_v is not None:
        e = e[keep_v[e[:, 0]] & keep_v[e[:, 1]]]
    w = np.linalg.norm(v[e[:, 0]] - v[e[:, 1]], axis=1) + 1e-6
    return e, w


def comps(nv, e, mask):
    ee = e[mask[e[:, 0]] & mask[e[:, 1]]]
    g = coo_matrix((np.ones(len(ee)), (ee[:, 0], ee[:, 1])), shape=(nv, nv))
    _, lab = connected_components(g, directed=False)
    lab = lab.copy(); lab[~mask] = -1
    return lab


def solid(v, f, Lc, vox):
    """Voxel solid of the mesh inside the sphere r < Lc (um, soma-centred). Surface rasterised by barycentric sampling and
    closed by one dilation; exterior = flood from seeds far (> SEED_UM) from the mesh in the outer shell of the sphere,
    blocked within WALL_UM of the sphere (the cut ends of neurites there stay closed); solid = not exterior."""
    from scipy import ndimage
    n = int(np.ceil(2 * Lc / vox)) + 2; o = -Lc - vox
    def ijk(p): return np.clip(np.floor((p - o) / vox).astype(np.int64), 0, n - 1)
    shell = np.zeros((n, n, n), bool)
    A, B, C = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
    m = int(np.ceil(np.max(np.linalg.norm(np.r_[B - A, C - A, C - B], axis=1)) / (vox / 2))) + 1
    for i in range(m + 1):
        for j in range(m + 1 - i):
            P = A + (B - A) * (i / m) + (C - A) * (j / m)
            q = ijk(P); shell[q[:, 0], q[:, 1], q[:, 2]] = True
    shell = ndimage.binary_dilation(shell)
    g = (np.arange(n) + 0.5) * vox + o
    X, Y, Z = np.meshgrid(g, g, g, indexing="ij"); R = np.sqrt(X ** 2 + Y ** 2 + Z ** 2); del X, Y, Z
    dist_mesh = ndimage.distance_transform_edt(~shell) * vox
    free = ~shell & (R < Lc - WALL_UM)
    seeds = free & (R >= Lc - 1.5) & (dist_mesh > SEED_UM)
    lab, _ = ndimage.label(free)
    ext = np.isin(lab, np.unique(lab[seeds & (lab > 0)]))
    sol = ~ext & (R < Lc - WALL_UM)
    return sol, o, n, R


def cross_radius(m, ds, vox, step=1.0, dlo=0.5, dhi=3.0):
    """Equivalent cross-section radius of a thin piece: cut it into 1-um slabs of distance from the soma tissue
    (dlo-dhi um: past the flare at its base, through the 2-3 um shell the screen and the mesh check read), take each
    connected part of a slab, cross-section area = volume / extent along its first principal axis (sd x sqrt(12)),
    r_eq = sqrt(area / pi); median over parts. A tube gives its radius; a flattened ribbon the radius of a tube of the
    same section; a sheet / flange a large value."""
    from scipy import ndimage
    d = ds[m]; ii = np.argwhere(m); out, w2 = [], []
    for lo in np.arange(dlo, max(min(d.max(), dhi), dlo + step) - 1e-9, step):
        sel = (d >= lo) & (d < lo + step)
        if sel.sum() < 8: continue
        sub = np.zeros(m.shape, bool); jj = ii[sel]; sub[jj[:, 0], jj[:, 1], jj[:, 2]] = True
        lb, nb = ndimage.label(sub, structure=np.ones((3, 3, 3)))
        for k in range(1, nb + 1):
            q = np.argwhere(lb == k) * vox
            if len(q) < 8: continue
            ev = np.sort(np.linalg.eigvalsh(np.cov(q.T)))[::-1]
            ext = max(np.sqrt(max(ev[0], 0)) * np.sqrt(12), vox)
            out.append(np.sqrt(len(q) * vox ** 3 / ext / np.pi)); w2.append(np.sqrt(max(ev[1], 0)) * np.sqrt(12))
    if not out:                                      # a short piece: its whole volume over its length
        q = ii * vox; ev = np.sort(np.linalg.eigvalsh(np.cov(q.T)))[::-1] if len(q) > 3 else [vox ** 2, 0, 0]
        out = [np.sqrt(len(q) * vox ** 3 / max(np.sqrt(max(ev[0], 0)) * np.sqrt(12), vox) / np.pi)]
        w2 = [np.sqrt(max(ev[1], 0)) * np.sqrt(12)]
    return float(np.median(out)), float(np.median(w2))


def planarity(m, vox, rad=0.6, n=300, seed=0):
    """Median over sample voxels of sqrt(l2 / l3) of the piece's voxels within `rad` um: a tube (any course, radial or
    along the soma) gives ~1 (l2 ~ l3, its two cross-section axes), a flat lamella / flange ~ (ball width / thickness)."""
    q = np.argwhere(m) * vox
    if len(q) < 20: return 1.0
    tr = cKDTree(q); rs = np.random.default_rng(seed)
    out = []
    for i in rs.choice(len(q), size=min(n, len(q)), replace=False):
        nb = tr.query_ball_point(q[i], rad)
        if len(nb) < 20: continue
        ev = np.sort(np.linalg.eigvalsh(np.cov(q[nb].T)))[::-1]
        out.append(np.sqrt(max(ev[1], 1e-12) / max(ev[2], 1e-12)))
    return float(np.median(out)) if out else 1.0


def neck_width(cm, vox):
    """Where a thin piece meets the soma tissue: connected contact patches (26-connectivity); width of a patch = its
    longest extent (sd x sqrt(12) along the first principal axis). Returns the widest patch and the number of patches. A
    process leaves the soma through a narrow neck (about its own diameter); a lobe or a ruffle sits on a broad base."""
    from scipy import ndimage
    lb, nb = ndimage.label(cm, structure=np.ones((3, 3, 3)))
    w = []
    for j in range(1, nb + 1):
        q = np.argwhere(lb == j) * vox
        w.append(np.sqrt(max(np.linalg.eigvalsh(np.cov(q.T))[-1], 0)) * np.sqrt(12) if len(q) >= 4 else vox)
    return (float(max(w)) if w else 0.0), int(nb)


def is_process(pc):
    """Tube, not lobe (ASB 2026-11-13): thin (equivalent radius < THIN_R_UM), not a lamella (planarity < SHEET_PLANARITY),
    a neck (widest soma contact <= NECK_MAX_UM) and elongated (length off the soma >= ELONG_MIN x its diameter)."""
    return (pc["r_eq_um"] < THIN_R_UM and pc["planarity"] < SHEET_PLANARITY and pc["neck_um"] <= NECK_MAX_UM
            and pc["elong"] >= ELONG_MIN)


def segment(v, f, R_surf, pn=None, vox=VOX_UM, debug=False):
    """Soma processes by morphological opening of the voxel solid (ball radius THIN_R_UM): the opened solid is soma-scale
    tissue (soma, bulges, thick neurites); what the opening removes is thin (radius < THIN_R_UM). A soma process = a
    connected thin piece that touches the opened soma tissue (not the primary neurite beyond PN_NEAR_UM of the surface)
    and stands off it by >= TWIG_UM (nat::prune_twigs). Primary neurite = solid within (local radius + PN_PAD_UM) of the
    skeleton main path, past the surface. pn: main-path points (um, soma-centred)."""
    from scipy import ndimage
    nv = len(v); r = np.linalg.norm(v, axis=1); L = R_surf + CROP_PAD_UM
    Lc = L + 1.0                                                     # solid a little beyond the drawn window
    fk = f[np.all(r[f] <= Lc + 1.0, axis=1)]
    # only the mesh piece connected to the soma (welded face graph): own neurites passing the soma that join it only
    # outside the crop, and neighbours, are not rasterised (a voxel dilation would otherwise fuse them to the soma)
    usedk = np.zeros(nv, bool); usedk[fk.ravel()] = True
    ek, _ = graph(v, fk); labk = comps(nv, ek, usedk)
    keepv = labk == np.bincount(labk[usedk & (r <= R_surf)]).argmax()
    fk = fk[keepv[fk[:, 0]]]
    sol, o, n, R = solid(v, fk, Lc, vox)
    # keep the solid piece holding the soma centre region
    lab, _ = ndimage.label(sol)
    core = lab[R < 0.5 * R_surf]; core = core[core > 0]
    if len(core): sol = lab == np.bincount(core).argmax()
    edt = ndimage.distance_transform_edt(sol) * vox
    ball = int(round(THIN_R_UM / vox))
    st = (np.add.outer(np.add.outer(np.arange(-ball, ball + 1) ** 2, np.arange(-ball, ball + 1) ** 2), np.arange(-ball, ball + 1) ** 2) <= ball ** 2)
    body = ndimage.binary_dilation(edt >= THIN_R_UM, structure=st) & sol      # opening by a ball of radius THIN_R_UM
    prim = np.zeros_like(sol)
    if pn is not None and len(pn):
        q = pn[(np.linalg.norm(pn, axis=1) >= R_surf - 0.5) & (np.linalg.norm(pn, axis=1) <= Lc + 1)]
        if len(q):
            pm = np.zeros_like(sol); qi = np.clip(np.floor((q - o) / vox).astype(int), 0, n - 1); pm[qi[:, 0], qi[:, 1], qi[:, 2]] = True
            dpn = ndimage.distance_transform_edt(~pm) * vox
            # local radius along the path: the largest EDT within 1 um of the path, per path voxel neighbourhood
            rloc = ndimage.maximum_filter(np.where(pm, ndimage.maximum_filter(edt, size=int(1.0 / vox)), 0), size=int(2.0 / vox))
            prim = sol & (R > R_surf) & (dpn <= np.minimum(rloc, 2.0) + PN_PAD_UM)
    soma_t = body & ~prim
    d_soma = ndimage.distance_transform_edt(~soma_t) * vox
    d_base = ndimage.distance_transform_edt(~(soma_t | (prim & (R - R_surf <= PN_NEAR_UM)))) * vox
    # what the opening removes within SKIN_UM of the opened tissue is surface roughness (crevices, ridges), not a process
    thin = sol & ~body & ~prim & (d_soma > SKIN_UM)
    tl, nt = ndimage.label(thin)
    contact = d_base <= SKIN_UM + 2 * vox
    procs, broad, pieces = [], [], []; plab = np.full(sol.shape, -1, np.int32)

    def measure(m, sl, base, cm):
        """Metrics of a (sub-)piece whose base sits `base` um off the soma tissue; cm = its contact voxels."""
        prot = float(d_soma[sl][m].max()) - base
        req, w2 = cross_radius(m, d_soma[sl] - base, vox); pla = planarity(m, vox)
        neck, ncon = neck_width(cm, vox); rr = R[sl][m]
        return dict(r_eq_um=req, width2_um=w2, planarity=pla, neck_um=neck, n_contacts=ncon, elong=prot / max(2 * req, vox),
                    src="soma" if base == 0 else "beyond_lobe", stem_um=base, length_um=prot, d_root_um=float(rr.min() - R_surf),
                    reach_um=float(rr.max() - R_surf), radius_um=float(np.median(edt[sl][m])), n_vox=int(m.sum()))
    if nt:
        idx = ndimage.find_objects(tl)
        for k in range(1, nt + 1):
            sl = idx[k - 1]; m = tl[sl] == k
            cm = contact[sl] & m
            if not cm.any(): continue                                       # thin neurite piece not leaving the soma
            if float(d_soma[sl][m].max()) < TWIG_UM: continue               # twig / roughness
            pc = measure(m, sl, 0.0, cm); pc.update(k=k, sl=sl, mask=m)
            pc["is_process"] = is_process(pc); pieces.append(pc)
            if pc["is_process"]:
                procs.append(pc); continue
            # a tube that leaves a lobe or a flared base: cut the piece at BASE_STEPS um off the soma tissue and test what
            # lies beyond (its own neck at the cut, its own length and section); the part below the cut stays soma-like
            found = []
            for base in BASE_STEPS:
                sub = m & (d_soma[sl] > base)
                if not sub.any(): break
                lb, nb = ndimage.label(sub, structure=np.ones((3, 3, 3)))
                for j in range(1, nb + 1):
                    mj = lb == j
                    if float(d_soma[sl][mj].max()) - base < LOBE_TUBE_MIN_UM: continue   # a lobe's crest, not a tube
                    cj = mj & (d_soma[sl] <= base + 2 * vox)
                    if not cj.any(): continue
                    if any((mj & f_["mask"]).any() for f_ in found): continue   # already taken at a lower cut
                    q = measure(mj, sl, base, cj); q.update(k=k, sl=sl, mask=mj)
                    if is_process(q):
                        found.append(q)
            if found:
                procs.extend(found)
            else:
                broad.append(pc)
    procs.sort(key=lambda p: -p["length_um"])
    for i, p in enumerate(procs):
        sub = plab[p["sl"]]; sub[p["mask"]] = i
    # vertices: label of the nearest solid voxel
    vi = np.clip(np.floor((v - o) / vox).astype(int), 0, n - 1)
    inds = ndimage.distance_transform_edt(~sol, return_distances=False, return_indices=True)
    nj = inds[:, vi[:, 0], vi[:, 1], vi[:, 2]]
    vlab = np.full(nv, -3)
    vlab[soma_t[nj[0], nj[1], nj[2]]] = -1
    vlab[prim[nj[0], nj[1], nj[2]]] = -2
    pl = plab[nj[0], nj[1], nj[2]]; vlab[pl >= 0] = pl[pl >= 0]
    vlab[(r > L) | ~keepv] = -9                 # outside the window, or not on the soma-connected mesh piece
    for i, p in enumerate(procs):
        p["vidx"] = np.flatnonzero(vlab == i)
    info = dict(L=L, vox=vox, grid=(o, n), n_broad=len(broad), broad=broad, pieces=pieces)
    if debug: info.update(sol=sol, body=body, prim=prim, edt=edt, plab=plab, thin=thin, tl=tl, R=R)
    # every candidate piece on the vertices (for checking the rule): k of the piece, -1 none
    tlab = tl[nj[0], nj[1], nj[2]]; info["vpiece"] = np.where((vlab > -9) & (tlab > 0), tlab, -1)
    return vlab, procs, info

def tile_inputs(ds, rid, d):
    """Mesh crop, R_surf, primary-neurite anchor, NP-DCVs (um, soma-centred) and the screen's processes for one tile."""
    v, f = read_mesh(d, rid)
    sv = pd.read_csv(f"{CYT}/cytoneme_survey_neurons_{ds}.csv.gz", dtype={"id": str}).set_index("id")
    R = SURF_K[ds] * sv.loc[rid, "R_um"]
    sp = pd.read_csv(f"{CYT}/cytoneme_survey_processes_{ds}.csv.gz", dtype={"id": str})
    sp = sp[sp.id == rid].copy()
    pn_pt, pts = None, None
    if ds == "fafb":
        E = pd.concat([pd.read_csv(f"{CYT}/cytoneme_survey_exemplar_points_fafb.csv.gz", dtype={"id": str}),
                       pd.read_csv(f"{CYT}/dnc_exemplar_points_fafb.csv.gz", dtype={"id": str})])
        e = E[E.id == rid].drop_duplicates(["x_um", "y_um", "z_um", "proc"])
        pn = e[e.proc == -2][["x_um", "y_um", "z_um"]].to_numpy()
        pn_pt = pn[np.argmin(np.abs(np.linalg.norm(pn, axis=1) - R - PN_ANCHOR_UM))]
        pts = e[e.proc != -2][["x_um", "y_um", "z_um", "proc"]].reset_index(drop=True)
        mc = pd.concat([pd.read_csv(f"{CYT}/cytoneme_mesh_check_fafb.csv", dtype={"id": str}),
                        pd.read_csv(f"{CYT}/dnc_mesh_check_fafb.csv", dtype={"id": str})])
        sp = sp.merge(mc[mc.id == rid][["proc", "verdict"]].drop_duplicates("proc"), on="proc", how="left")
    else:   # BANC: the recall-audit O2 job's exemplar points (screen labels, main path) and mesh check (first BANC check)
        E = pd.read_csv(f"{CYT}/audit/audit_exemplar_points_banc.csv.gz", dtype={"id": str})
        e = E[E.id == rid].drop_duplicates(["x_um", "y_um", "z_um", "proc"])
        pn = e[e.proc == -2][["x_um", "y_um", "z_um"]].to_numpy()
        pts = e[e.proc != -2][["x_um", "y_um", "z_um", "proc"]].reset_index(drop=True)
        mc = pd.read_csv(f"{CYT}/audit/audit_mesh_check_banc.csv", dtype={"id": str})
        sp = sp.merge(mc[mc.id == rid][["proc", "verdict"]].drop_duplicates("proc"), on="proc", how="left")
    return v, f, R, pn, pts, sp


def recall_tile(ds, rid, label, d):
    v, f, R, pn, pts, sp = tile_inputs(ds, rid, d)
    vlab, procs, info = segment(v, f, R, pn=pn)
    nid = np.where(vlab > -9)[0]; tree = cKDTree(v[nid])
    P = pts[["x_um", "y_um", "z_um"]].to_numpy(); dP = np.linalg.norm(P, axis=1) - R
    dd, j = tree.query(P); plab = np.where(dd <= TOL_UM, vlab[nid[j]], -9)
    pts = pts.assign(d_um=dP, mesh_lab=plab)
    out = pts[pts.d_um > 0]
    rows = []
    for i, p in enumerate(procs):
        q = out[out.mesh_lab == i]
        rows.append(dict(dataset=ds, id=rid, label=label, mesh_proc=i, src=p["src"], stem_um=round(p["stem_um"], 2),
                         length_um=round(p["length_um"], 2), reach_um=round(p["reach_um"], 2), radius_um=round(p["radius_um"], 3),
                         n_np_dcv=len(q), n_np_dcv_shell=int(((q.d_um >= 2) & (q.d_um <= 3)).sum())))
    mp = pd.DataFrame(rows, columns=["dataset", "id", "label", "mesh_proc", "src", "stem_um", "length_um", "reach_um", "radius_um",
                                     "n_np_dcv", "n_np_dcv_shell"])
    # screen processes onto mesh processes
    sm = []
    for _, s in sp.iterrows():
        if True:   # both datasets carry per-DCV screen labels (BANC since the recall-audit job)
            q = pts[(pts.proc == s.proc)]
            qs = q[(q.d_um >= 2) & (q.d_um <= 3)]; q = qs if len(qs) else q
            labs = q.mesh_lab.to_numpy()
        else:
            # BANC: no per-DCV screen labels here; the process centroid onto the nearest mesh process within 1.5 um,
            # otherwise the nearest neuron vertex
            c = np.array([s.cx_um, s.cy_um, s.cz_um]); pv = np.where(vlab >= 0)[0]
            dpv = np.linalg.norm(v[pv] - c, axis=1) if len(pv) else np.array([np.inf])
            if dpv.min() <= 1.5: labs = np.array([vlab[pv[np.argmin(dpv)]]])
            else:
                dc, jc = tree.query(c); labs = np.array([vlab[nid[jc]] if dc <= 1.5 else -9])
        lab = int(pd.Series(labs).mode().iat[0]) if len(labs) else -9
        sm.append(lab)
    sp = sp.assign(mesh_lab=sm)
    sp["on"] = sp.mesh_lab.map(lambda x: f"process {x}" if x >= 0 else {-1: "soma", -2: "primary neurite", -3: "thick / other outside mesh", -9: "off mesh"}[x])
    called = sp[sp.cyt_k2 == True]
    conf = called[called.verdict == "confirmed"]
    mp["called"] = mp.mesh_proc.isin(called.mesh_lab)
    mp["called_confirmed"] = mp.mesh_proc.isin(conf.mesh_lab)
    vis = mp[mp.reach_um >= 2.0]
    rec = dict(dataset=ds, id=rid, label=label, R_surf_um=round(R, 2), n_mesh=len(mp), n_mesh_reach2=len(vis),
               n_mesh_with_np=int((mp.n_np_dcv > 0).sum()), n_mesh_shell2=int((mp.n_np_dcv_shell >= 2).sum()),
               n_called=len(called), n_called_on_mesh_proc=int((called.mesh_lab >= 0).sum()),
               n_confirmed=len(conf),
               n_mesh_found=int(mp.called.sum()), n_mesh_found_confirmed=int(mp.called_confirmed.sum()),
               recall_reach2=round(vis.called.mean(), 2) if len(vis) else np.nan,
               recall_reach2_shell2=round(vis[vis.n_np_dcv_shell >= 2].called.mean(), 2) if (vis.n_np_dcv_shell >= 2).any() else np.nan,
               no_np=";".join(str(x) for x in mp.mesh_proc[mp.n_np_dcv == 0]),
               calls_off_process=";".join(f"{int(a)}:{b}" for a, b in zip(called.proc[called.mesh_lab < 0], called.on[called.mesh_lab < 0])))
    return vlab, mp, sp, rec, info


def plane(v, vlab, mp, pn, R):
    """Drawing plane, one rule for every tile: e1 = direction of the mesh process carrying the most NP-DCVs (vertex
    centroid), e2 = the primary-neurite direction (main-path point nearest R_surf + 3 um) orthogonalised, e3 = depth."""
    if len(mp) and (mp.n_np_dcv > 0).any():
        k = int(mp.mesh_proc[mp.n_np_dcv.idxmax()])
    elif len(mp):
        k = int(mp.mesh_proc[mp.length_um.idxmax()])
    else:
        k = None
    c1 = v[vlab == k].mean(0) if k is not None else np.array([1.0, 0, 0])
    e1 = c1 / np.linalg.norm(c1)
    w = pn[np.argmin(np.abs(np.linalg.norm(pn, axis=1) - R - 3.0))] if len(pn) else np.array([0, 1.0, 0])
    w = w - (w @ e1) * e1
    if np.linalg.norm(w) < 1e-6: w = np.array([e1[1], -e1[0], 0.0])
    e2 = w / np.linalg.norm(w); e3 = np.cross(e1, e2)
    return k, e1, e2, e3


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", default=CYT); a = ap.parse_args()
    lab_dir = f"{CACHE}/mesh_gallery_labels"; os.makedirs(lab_dir, exist_ok=True)
    MP, SP, REC, PL = [], [], [], []
    for gal, tiles in (("fig3e", TILES), ("s11", S11_TILES)):
        for ds, rid, label, d in tiles:
            vlab, mp, sp, rec, info = recall_tile(ds, rid, label, d)
            pd.DataFrame({"lab": vlab}).to_csv(f"{lab_dir}/{rid}_vlab.csv.gz", index=False)
            v, f, R, pn, pts, _ = tile_inputs(ds, rid, d)
            k, e1, e2, e3 = plane(v, vlab, mp, pn, R)
            PL.append(dict(gallery=gal, id=rid, label=label, proc=k, L_um=R + CROP_PAD_UM, R_surf_um=R,
                           **{f"e{i}_{c}": float(x[j]) for i, x in ((1, e1), (2, e2), (3, e3)) for j, c in enumerate("xyz")}))
            MP.append(mp.assign(gallery=gal)); SP.append(sp.assign(label=label, gallery=gal)); REC.append(dict(gallery=gal, **rec))
            print(gal, label, {k_: rec[k_] for k_ in ("n_mesh", "n_mesh_reach2", "n_mesh_shell2", "n_called", "n_mesh_found", "recall_reach2")}, flush=True)
    pd.concat(MP).to_csv(f"{a.out}/gallery_mesh_processes.csv", index=False)
    pd.concat(SP)[["gallery", "label", "id", "proc", "n_dcv", "n_dcv_shell", "reach_um", "width_um", "cyt_k2", "verdict", "mesh_lab", "on"]].to_csv(
        f"{a.out}/gallery_screen_on_mesh.csv", index=False)
    pd.DataFrame(REC).to_csv(f"{a.out}/gallery_mesh_recall.csv", index=False)
    pd.DataFrame(PL).to_csv(f"{a.out}/gallery_tile_planes.csv", index=False)


if __name__ == "__main__":
    main()
