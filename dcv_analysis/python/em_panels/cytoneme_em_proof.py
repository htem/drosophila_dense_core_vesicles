#!/usr/bin/env python3
"""S11 cytoneme EM proof: EM cutouts for the main cytoneme cell types, showing each process belongs to that neuron and is
not a false merge of another neuron.

One row per Figure 3D gallery hit (the SAME neuron as the gallery, `cell_dcv_v4_cytoneme_gallery_alt_stats.txt`):
s-LNv_b (BANC 720575941505232578), DNc02 720575940625733351, DNc01 720575940632991815 (the SIFa neuron of the omega panel),
KCg-m 720575940606967730, OCC02b 720575940632231193, Dm20 720575940618322833, IbSpsP 720575940625213898 (FAFB).
Process (drawn rows, DRAWN): a MESH process of the census (python/cytonemes/cytoneme_mesh_processes.py segment(); per-vertex labels
in data/cache/cytoneme_survey/mesh_gallery_labels/, numbered as data/derived/cytoneme_census/census_processes_<ds>.csv.gz) that
passes the paper's process rule (settings/cytoneme_definition.csv: min_length_um, min_radius_um) -- the processes the Figure 3D
gallery colours. Among those, the one holding the most NP-DCVs (each near-soma NP-DCV of the gallery's exemplar points on the
mesh process of its nearest neuron vertex, <= 1 um, as the census counts them). Until 2026-12-06 the process was the NP-DCV
screen's (FAFB: the mesh-confirmed survey process with the most NP-DCVs; BANC: a cluster of thin-process NP-DCVs), and three of
the four drawn rows then lay on no process that passes the rule. Rows not drawn (KCg-m, Dm20, IbSpsP) keep their tiles.

Four tiles per row, 2.0 um field, centred on:
  1 the JUNCTION: walking the shortest mesh-surface path from the vertex nearest the process's NP-DCV centroid toward the soma,
    the first vertex inside R_surf + 0.5 um, on the nearest section (within 12) whose in-plane mesh slice joins soma and process (R_surf = the survey's calibrated soma surface, about the survey's soma centre, both datasets);
  2 the same point one section deeper (z + 1: 40 nm FAFB, 45 nm BANC), so continuity is seen in consecutive sections;
  3 mid-process: the path vertex half-way (path length) from the junction to the process vertex;
  4 the NP-DCV-filled part: the process NP-DCV nearest the centroid of the process's NP-DCVs; NP-DCVs of the process within
    one section of the tile are marked.
EM: FAFB = public FlyWire-aligned FAFB v14 at 8 nm (bossdb fafbv14 mip 1; FlyWire frame, as fetch_slnv_process_em.py);
BANC = EM-4nm (native) on O2. Segmentation: FAFB FlyWire v783 flat (16 nm), BANC v888 flat (16 x 16 x 45 nm), labels kept for
the host outline and the neighbours' boundaries.
Merge check (stage `fetch`, written to em_proof_merge.csv): for the host supervoxels in tiles 1-2, their root at an early
timestamp of the FlyWire chunkedgraph (fly_v31; the automated segmentation before proofreading) -- one early root over the
junction field means the soma and the process were already one object before any proofreading merge. BANC: tried against
the BANC chunkedgraph; a failure is recorded, not hidden.

Stages
  points  (local)   -> data/derived/cytoneme_em_proof/em_proof_tiles.csv, em_proof_dcvs.csv. Every drawn row keeps the tiles on file
                    (their EM is fetched, merge-checked and scored by eye, and none of that depends on the NP-DCV call) if they
                    lie on a process that passes the rule, else STOP; only the NP-DCVs and the `process` column are remade.
  points <row,row>  the named rows get new tiles (the passing process with the most NP-DCVs); they then need `fetch`, `tiles`
                    and a new by-eye score in em_proof_scores.csv. `points keep` is the old name of plain `points`.
  fetch   (O2)      python cytoneme_em_proof.py fetch em_proof_tiles.csv out/   -> out/em_proof_crops.npz, out/em_proof_merge.csv
  tiles   (local)   python python/em_panels/cytoneme_em_proof.py tiles <dir with em_proof_crops.npz>  -> data/derived/cytoneme_em_proof/tiles/*.png,
                    em_proof_tile_marks.csv, em_proof_locator.csv
Panel: R/figures/panels_cytoneme_em_proof.R.
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "cytonemes"))
import cytoneme_mesh_processes as MP  # noqa: E402  mesh crops, per-vertex process labels (TILES, CACHE, SURF_K, TOL_UM)

OUT = "data/derived/cytoneme_em_proof"
CACHE = "data/cache/cytoneme_em_proof"          # BANC mesh export, O2 outputs (gitignored)
TILES = "data/derived/cytoneme_em_proof/tiles"   # drawn PNGs (tracked; the panel reads them)
CYT = "data/derived/cytoneme_survey"
FIELD_NM = 2000.0
ROWS = [("s-LNv_b", "banc", "720575941505232578"), ("DNc02", "fafb", "720575940625733351"),
        ("DNc01", "fafb", "720575940632991815"), ("KCg-m", "fafb", "720575940606967730"),
        ("OCC02b", "fafb", "720575940632231193"), ("Dm20", "fafb", "720575940618322833"),
        ("IbSpsP", "fafb", "720575940625213898")]
DRAWN = ["s-LNv_b", "DNc02", "DNc01", "OCC02b"]   # the rows of the panel (EMP_ROWS of R/figures/panels_cytoneme_em_proof.R)
VOX = {"fafb": (8.0, 8.0, 40.0), "banc": (4.0, 4.0, 45.0)}      # EM grid
SEGVOX = {"fafb": (16.0, 16.0, 40.0), "banc": (16.0, 16.0, 45.0)}


# --------------------------------------------------------------------------------------------------------------- points
def _path_tiles(V, F, P, Rs):
    import scipy.sparse as sp
    from scipy.sparse.csgraph import dijkstra
    n = len(V); e = np.r_[F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]
    w = np.linalg.norm(V[e[:, 0]] - V[e[:, 1]], axis=1)
    A = sp.coo_matrix((w, (e[:, 0], e[:, 1])), shape=(n, n)).tocsr(); A = A.maximum(A.T)
    r = np.linalg.norm(V, axis=1); c1 = P.mean(0); u = c1 / np.linalg.norm(c1)
    k0 = int(np.argmin(np.linalg.norm(V - c1, axis=1)))
    dist, pred = dijkstra(A, indices=k0, return_predecessors=True)
    cand = np.where((r < Rs * 0.95) & np.isfinite(dist))[0]
    if not len(cand):
        raise SystemExit("STOP: no soma vertex reachable from the process on the mesh crop")
    tgt = cand[np.argmin(np.linalg.norm(V[cand] - 0.8 * Rs * u, axis=1))]
    path = [tgt]
    while path[-1] != k0:
        path.append(pred[path[-1]])
    path = path[::-1]
    L = np.r_[0, np.cumsum(np.linalg.norm(np.diff(V[path], axis=0), axis=1))]
    j = next((q for q in range(len(path)) if r[path[q]] < Rs + 0.5), len(path) - 1)
    m = int(np.argmin(np.abs(L - L[j] / 2)))
    D = P[np.argmin(np.linalg.norm(P - c1, axis=1))]
    return dict(J=V[path[j]], M=V[path[m]], D=D, L_junction_um=float(L[j]), u=u)


def _slice_mask(V, F, z0, cx, cy, half=0.8, res=0.02):
    """Filled in-plane cross-section of the mesh at z = z0 (um, soma frame), window centred on (cx, cy)."""
    from scipy import ndimage as ndi
    tri = V[F]; sel = (tri[:, :, 2].min(1) <= z0) & (tri[:, :, 2].max(1) >= z0); n = int(2 * half / res)
    M = np.zeros((n, n), bool)
    for t in tri[sel]:
        pts = []
        for a, b in ((0, 1), (1, 2), (2, 0)):
            za, zb = t[a, 2], t[b, 2]
            if (za - z0) * (zb - z0) <= 0 and za != zb:
                pts.append(t[a] + (z0 - za) / (zb - za) * (t[b] - t[a]))
        if len(pts) >= 2:
            p, q = pts[0], pts[1]
            for u in np.linspace(0, 1, int(max(2, np.linalg.norm(p - q) / res * 2))):
                i = int((p[1] + u * (q[1] - p[1]) - (cy - half)) / res); j = int((p[0] + u * (q[0] - p[0]) - (cx - half)) / res)
                if 0 <= i < n and 0 <= j < n:
                    M[i, j] = True
    return ndi.binary_fill_holes(ndi.binary_closing(M, iterations=1))


def _junction_section(V, F, X, Rs, dz_um, nscan=12, half=0.8, res=0.02):
    """Section offset k (sections from X's own) nearest 0 whose in-plane mesh slice has ONE region reaching from inside the
    soma surface (r < Rs - 0.2) to beyond it (r > Rs + 0.5) within the tile window: the section that shows the neck in
    plane. None if no section within +-nscan does (the process then leaves the soma out of plane)."""
    from scipy import ndimage as ndi
    n = int(2 * half / res); yy, xx = np.mgrid[0:n, 0:n]
    xs = X[0] - half + (xx + 0.5) * res; ys = X[1] - half + (yy + 0.5) * res
    for k in sorted(range(-nscan, nscan + 1), key=abs):
        z0 = X[2] + k * dz_um; lab, nl = ndi.label(_slice_mask(V, F, z0, X[0], X[1], half, res))
        rr = np.sqrt(xs ** 2 + ys ** 2 + z0 ** 2)
        if any((rr[lab == l] < Rs - 0.2).any() and (rr[lab == l] > Rs + 0.5).any() for l in range(1, nl + 1)):
            return k
    return None


def _rule():
    """The paper's process rule (settings/cytoneme_definition.csv): the two cuts on the census's process table."""
    x = pd.read_csv("settings/cytoneme_definition.csv").set_index("key").value
    return float(x["min_length_um"]), float(x["min_radius_um"])


def _row_inputs(lab, ds, rid):
    """One row's neuron as the census and the Figure 3D gallery see it: the mesh crop (um, centred on the survey's cell body
    centre), the per-vertex mesh-process labels (cytoneme_mesh_processes.py, numbered as the census numbers them), the census
    rows of its processes with the rule applied, and its near-soma NP-DCVs, each on the mesh process of its nearest neuron
    vertex (<= TOL_UM, as the census counts them)."""
    from scipy.spatial import cKDTree
    md = {(d, i): m for d, i, _, m in MP.TILES}.get((ds, rid))
    fl = f"{MP.CACHE}/mesh_gallery_labels/{rid}_vlab.csv.gz"
    if md is None or not os.path.exists(fl):
        raise SystemExit(f"STOP: {lab} ({rid}) has no mesh-process labels ({fl}) -- it must be a tile of cytoneme_mesh_processes.TILES")
    V, F = MP.read_mesh(md, rid); vl = pd.read_csv(fl).lab.to_numpy()
    if len(vl) != len(V):
        raise SystemExit(f"STOP: {fl} has {len(vl)} labels for {len(V)} mesh vertices -- rerun python/cytonemes/cytoneme_mesh_processes.py")
    SV = pd.read_csv(f"{CYT}/cytoneme_survey_neurons_{ds}.csv.gz", dtype={"id": str}).set_index("id")
    ctr = SV.loc[rid, ["cx", "cy", "cz"]].to_numpy(float); Rs = MP.SURF_K[ds] * float(SV.loc[rid, "R_um"])
    cp = pd.read_csv(f"data/derived/cytoneme_census/census_processes_{ds}.csv.gz", dtype={"id": str})
    cp = cp[cp.id == rid].drop_duplicates("proc").set_index("proc")
    if not len(cp):
        raise SystemExit(f"STOP: {lab} ({rid}) is not in the census process table")
    if not set(vl[vl >= 0].tolist()) <= set(cp.index):     # a small process can hold no mesh vertex, so a subset is expected
        raise SystemExit(f"STOP: {lab}: the vertex labels hold processes {sorted(set(vl[vl >= 0].tolist()))}, the census {sorted(cp.index)}")
    L, R = _rule(); cp["passes"] = (cp.length_um >= L) & (cp.r_eq_um >= R)
    if ds == "fafb":
        E = pd.concat([pd.read_csv(f"{CYT}/cytoneme_survey_exemplar_points_fafb.csv.gz", dtype={"id": str}),
                       pd.read_csv(f"{CYT}/dnc_exemplar_points_fafb.csv.gz", dtype={"id": str})])
    else:
        E = pd.read_csv(f"{CYT}/audit/audit_exemplar_points_banc.csv.gz", dtype={"id": str})
    e = E[(E.id == rid) & (E.proc != -2)].drop_duplicates(["x_um", "y_um", "z_um"])
    Q = e[["x_um", "y_um", "z_um"]].to_numpy(float); nid = np.flatnonzero(vl > -9)
    dd, j = cKDTree(V[nid]).query(Q); ql = np.where(dd <= MP.TOL_UM, vl[nid[j]], -9)
    return dict(V=V, F=F, vl=vl, nid=nid, ctr=ctr, Rs=Rs, cp=cp, Q=Q, ql=ql)


def points(repick=()):
    """Tile centres and NP-DCVs of every drawn row. A row named in `repick` (or with no tiles on file) gets new tiles on the
    mesh process that passes the rule and holds the most NP-DCVs; any other drawn row keeps its tiles, which must lie on a
    process that passes (STOP otherwise). Rows of ROWS that are not drawn keep their tiles and NP-DCVs as on file."""
    from scipy.spatial import cKDTree
    ft, fd = f"{OUT}/em_proof_tiles.csv", f"{OUT}/em_proof_dcvs.csv"
    T0 = pd.read_csv(ft, dtype={"root": str}) if os.path.exists(ft) else None
    D0 = pd.read_csv(fd, dtype={"root": str}) if os.path.exists(fd) else None
    bad = set(repick) - set(DRAWN)
    if bad:
        raise SystemExit(f"STOP: points: {sorted(bad)} not among the drawn rows {DRAWN}")
    L, R = _rule(); tiles, dcvs = [], []
    for lab, ds, rid in ROWS:
        if lab not in DRAWN:
            if T0 is None or not (T0.row == lab).any():
                raise SystemExit(f"STOP: {lab} is not a drawn row and has no tiles on file")
            if D0 is None:
                raise SystemExit(f"STOP: {lab} is not a drawn row and {fd} is ABSENT, so its NP-DCVs cannot be kept")
            tiles.extend(T0[T0.row == lab].to_dict("records")); dcvs.extend(D0[D0.row == lab].to_dict("records"))
            print(f"  {lab}: not drawn; tiles and NP-DCVs kept as on file, not tested against the process rule", flush=True)
            continue
        x = _row_inputs(lab, ds, rid); cp, ctr, Rs = x["cp"], x["ctr"], x["Rs"]
        n_on = pd.Series(x["ql"][x["ql"] >= 0]).value_counts()
        ok = [k for k in cp.index[cp.passes] if n_on.get(k, 0) > 0]
        if not ok:
            raise SystemExit(f"STOP: {lab} has no mesh process with NP-DCVs that passes the rule (>= {L} um long, >= {R} um radius)")
        keep = lab not in repick and T0 is not None and (T0.row == lab).any()
        if keep:      # the process under tile 4 on file (tile 4 is centred on one of its NP-DCVs)
            t4 = T0[(T0.row == lab) & (T0.tile == 4)]
            if len(t4) != 1:
                raise SystemExit(f"STOP: {lab}: {ft} holds {len(t4)} rows for tile 4, not 1; re-pick with `points {lab}`")
            q4 = (t4[["x_nm", "y_nm", "z_nm"]].to_numpy(float)[0] - ctr) / 1000
            d4, j4 = cKDTree(x["V"][x["nid"]]).query(q4); pr = int(x["vl"][x["nid"][j4]]) if d4 <= MP.TOL_UM else -9
            if pr not in ok:
                raise SystemExit(f"STOP: {lab}: tile 4 on file lies on mesh label {pr} (-1 cell body, -2 primary neurite, -3 other mesh, "
                                 f"-9 none; processes that pass: {ok}) -- its process does not pass the rule; re-pick with `points {lab}`, "
                                 "then `fetch`, `tiles` and a new by-eye score")
        else:
            pr = int(max(ok, key=lambda k: n_on[k]))
        P = x["Q"][x["ql"] == pr]; c = cp.loc[pr]
        proc_lab = (f"mesh process {pr} of the census ({c.length_um:.2f} um long, equivalent radius {c.r_eq_um:.2f} um; passes the rule "
                    f">= {L} um, >= {R} um; {len(P)} NP-DCVs)")
        if keep:
            g0 = T0[T0.row == lab].copy(); g0["process"] = proc_lab
            tiles.extend(g0.to_dict("records"))
            print(f"  {lab}: tiles on file kept, on {proc_lab}", flush=True)
        else:
            t = _path_tiles(x["V"], x["F"], P, Rs)
            vz = VOX[ds][2]
            kj = _junction_section(x["V"], x["F"], t["J"], Rs, vz / 1000)
            jnote = "neck in plane" if kj is not None else "neck out of plane (no section within +-12 shows it); junction section used"
            kj = 0 if kj is None else kj
            for k, key in [(1, "J"), (2, "J"), (3, "M"), (4, "D")]:
                p = ctr + 1000 * t[key]
                sec = int(round(p[2] / vz)) + (kj if k in (1, 2) else 0) + (1 if k == 2 else 0)
                tiles.append(dict(row=lab, ds=ds, root=rid, tile=k, x_nm=round(p[0], 1), y_nm=round(p[1], 1), z_nm=round(sec * vz, 1),
                                  section=sec, soma_cx=ctr[0], soma_cy=ctr[1], soma_cz=ctr[2], R_surf_um=round(Rs, 3),
                                  u_x=t["u"][0], u_y=t["u"][1], u_z=t["u"][2], junction_path_um=round(t["L_junction_um"], 2),
                                  process=proc_lab, junction_section=jnote))
            print(f"  {lab}: NEW tiles on {proc_lab}; junction path {t['L_junction_um']:.2f} um; {jnote}, offset {kj}", flush=True)
        for q in P:
            p = ctr + 1000 * q
            dcvs.append(dict(row=lab, ds=ds, root=rid, x_nm=round(p[0], 1), y_nm=round(p[1], 1), z_nm=round(p[2], 1)))
    os.makedirs(OUT, exist_ok=True)
    pd.DataFrame(tiles).to_csv(ft, index=False)
    pd.DataFrame(dcvs).to_csv(fd, index=False)


# ---------------------------------------------------------------------------------------------------------------- fetch (O2)
def _token(domain):
    """CAVE token for `domain`: the domain-specific secret file first, then the global cave-secret.json."""
    d = os.path.expanduser("~/.cloudvolume/secrets")
    names = sorted(os.listdir(d)) if os.path.isdir(d) else []
    for nm in [f"{domain}-cave-secret.json", "cave-secret.json"]:
        f = os.path.join(d, nm)
        if os.path.exists(f):
            j = json.load(open(f))
            print("token for", domain, "from", nm, flush=True)
            return j.get("token") or j.get("access_token")
    print("no token for", domain, "among", names, flush=True)
    return None


def fetch(tiles_csv, out):
    import requests
    from cloudvolume import CloudVolume
    import tensorstore as ts
    os.makedirs(out, exist_ok=True)
    T = pd.read_csv(tiles_csv, dtype={"root": str})
    em_f = CloudVolume("precomputed://https://bossdb-open-data.s3.amazonaws.com/flywire/fafbv14", use_https=True, mip=1,
                       fill_missing=True, progress=False)
    sg_f = CloudVolume("precomputed://gs://flywire_v141_m783", use_https=True, mip=0, fill_missing=True, progress=False)
    em_b = ts.open({"driver": "neuroglancer_precomputed", "kvstore": {"driver": "file",
                    "path": os.environ.get("BANC_DATA_ROOT", "/path/to/BANC") + "/EM-4nm"}}, read=True).result()
    sg_b = ts.open({"driver": "neuroglancer_precomputed", "kvstore": {"driver": "file",
                    "path": os.environ.get("BANC_DATA_ROOT", "/path/to/BANC") + "/BANC_888_segmentation"}, "scale_index": 0},
                   read=True).result()
    res = tuple(float(u.multiplier) for u in sg_b.dimension_units[:3])
    if res != SEGVOX["banc"]:
        raise SystemExit(f"STOP: BANC seg scale 0 is {res}")
    if tuple(float(x) for x in em_f.resolution) != (8.0, 8.0, 40.0):
        raise SystemExit(f"STOP: FAFB EM mip 1 is {em_f.resolution}")
    TOK = {"fafb": _token("prod.flywire-daf.com"), "banc": _token("data.proofreading.zetta.ai")}
    em_f0 = CloudVolume("precomputed://https://bossdb-open-data.s3.amazonaws.com/flywire/fafbv14", use_https=True, mip=0,
                        fill_missing=True, progress=False)
    em_f2 = CloudVolume("precomputed://https://bossdb-open-data.s3.amazonaws.com/flywire/fafbv14", use_https=True, mip=2,
                        fill_missing=True, progress=False)
    GCV, GERR = {}, {}
    for ds, url in [("fafb", "graphene://https://prod.flywire-daf.com/segmentation/1.0/fly_v31"),
                    ("banc", "graphene://https://data.proofreading.zetta.ai/segmentation/table/wclee_fly_cns_001")]:
        try:
            cv = CloudVolume(url, mip=0, use_https=True, agglomerate=False, fill_missing=True, progress=False, secrets=TOK[ds])
            r = tuple(float(x) for x in cv.resolution)
            if r != SEGVOX[ds]:
                raise RuntimeError(f"graphene mip 0 is {r}, flat seg is {SEGVOX[ds]}")
            GCV[ds] = cv
        except Exception as ex:
            GERR[ds] = f"{type(ex).__name__}: {str(ex)[:300]}"
            print("graphene", ds, "NOT reachable:", GERR[ds], flush=True)
    API = {"fafb": "https://prod.flywire-daf.com/segmentation/api/v1/table/fly_v31",
           "banc": "https://data.proofreading.zetta.ai/segmentation/api/v1/table/wclee_fly_cns_001"}
    EMS, SEGS, keys, SVS, SRC = [], [], [], {}, {}
    for _, t in T.iterrows():
        vx, vy, vz = VOX[t.ds]; H = int(round(FIELD_NM / vx / 2))
        cx, cy, z = int(round(t.x_nm / vx)), int(round(t.y_nm / vy)), int(t.section)
        sx0, sy0 = (cx - H) * vx / 16.0, (cy - H) * vy / 16.0
        s0x, s0y = int(np.floor(sx0)), int(np.floor(sy0)); nS = int(np.ceil(2 * H * vx / 16.0)) + 2
        if t.ds == "fafb":
            em = np.squeeze(np.asarray(em_f[cx - H:cx + H, cy - H:cy + H, z:z + 1])); src = "mip1 (8 nm)"
            if em.std() == 0:                         # missing mip-1 chunk: the 4-nm level, 2 x 2 mean; else 16 nm, upsampled
                try:
                    a = np.squeeze(np.asarray(em_f0[2 * (cx - H):2 * (cx + H), 2 * (cy - H):2 * (cy + H), z:z + 1])).astype(float)
                    em = a.reshape(2 * H, 2, 2 * H, 2).mean((1, 3)); src = "mip0 (4 nm) 2x2 mean"
                except Exception as ex:
                    print("mip0 failed", ex, flush=True)
            if em.std() == 0:
                a = np.squeeze(np.asarray(em_f2[(cx - H) // 2:(cx + H) // 2, (cy - H) // 2:(cy + H) // 2, z:z + 1]))
                em = np.repeat(np.repeat(a, 2, 0), 2, 1)[:2 * H, :2 * H]; src = "mip2 (16 nm) upsampled"
            SRC[f"{t.row}|{t.tile}"] = src
            L = np.squeeze(np.asarray(sg_f[s0x:s0x + nS, s0y:s0y + nS, z:z + 1]))
        else:
            em = np.asarray(em_b[cx - H:cx + H, cy - H:cy + H, z].read().result()).squeeze()
            L = np.asarray(sg_b[s0x:s0x + nS, s0y:s0y + nS, z].read().result()).squeeze()
        if em.std() == 0:
            print(f"BLANK EM at {t.row} tile {t.tile} in every source -- tile left blank", flush=True)
        f = int(round(16.0 / vx))                                       # seg px -> EM px
        Lu = np.repeat(np.repeat(L, f, 0), f, 1)
        ox, oy = int(round((sx0 - s0x) * f)), int(round((sy0 - s0y) * f))
        Lu = Lu[ox:ox + 2 * H, oy:oy + 2 * H]
        EMS.append(em.astype(np.uint8).T); SEGS.append(Lu.astype(np.uint64).T)     # stored row = y, col = x
        host = (Lu == np.uint64(int(t.root)))
        print(t.row, t.tile, t.ds, "em", em.shape, "host px", int(host.sum()), "host at centre",
              bool(host[H - 2:H + 3, H - 2:H + 3].any()), flush=True)
        keys.append(f"{t.row}|{t.tile}")
        if t.ds in GCV:
            try:
                S = np.squeeze(np.asarray(GCV[t.ds][s0x:s0x + nS, s0y:s0y + nS, z:z + 1]))
                hm = L == np.uint64(int(t.root))
                SVS.setdefault(t.row, []).append((int(t.tile), S, hm, (ox, oy, f, H)))
            except Exception as ex:
                GERR[t.row] = f"{type(ex).__name__}: {str(ex)[:300]}"
    json.dump(SRC, open(os.path.join(out, "em_proof_em_source.json"), "w"), indent=1)
    np.savez_compressed(os.path.join(out, "em_proof_crops.npz"), keys=np.array(keys), em=np.array(EMS, dtype=object),
                        seg=np.array(SEGS, dtype=object), allow_pickle=True)
    # ---- merge check: for the host supervoxels of every tile, their root at an early timestamp of the chunkedgraph (the
    # automated segmentation before proofreading). Per tile: share of host pixels by early root; per row: whether the
    # junction tiles (1-2) and the process tiles (3-4) share the dominant early root. Per-pixel maps saved for drawing.
    rows, EARLY = [], {}
    for (lab, ds, rid), _g in T.groupby(["row", "ds", "root"], sort=False):
        rec = dict(row=lab, ds=ds, root=rid)
        if lab not in SVS:
            rec["error"] = GERR.get(lab, GERR.get(ds, "no supervoxels read")); rows.append(rec); print("merge", rec, flush=True); continue
        allsv = np.unique(np.concatenate([S[hm] for _, S, hm, _ in SVS[lab]])); allsv = allsv[allsv != 0]
        hdr = {"Authorization": f"Bearer {TOK[ds]}"} if TOK[ds] else {}
        er = {}
        for ts_label, tsv in [("2020-06-01", 1590969600), ("2022-01-01", 1640995200)]:
            r = requests.post(f"{API[ds]}/roots_binary?timestamp={tsv}", data=allsv.astype(np.uint64).tobytes(), headers=hdr, timeout=120)
            er[ts_label] = dict(zip(allsv.tolist(), np.frombuffer(r.content, np.uint64).tolist())) if r.status_code == 200 else f"HTTP {r.status_code}"
        early = er["2020-06-01"]
        if not isinstance(early, dict):
            rec["error"] = f"roots_binary {early}"; rows.append(rec); continue
        dom = {}
        for tile, S, hm, (ox, oy, f, H) in SVS[lab]:
            e = np.zeros(S.shape, np.uint64); e[hm] = [early.get(int(v), 0) for v in S[hm]]
            vals, cnt = np.unique(e[hm & (S != 0)], return_counts=True)
            order = np.argsort(-cnt); dom[tile] = [(str(vals[i]), round(float(cnt[i] / cnt.sum()), 4)) for i in order[:4]]
            idx = {v: i + 1 for i, v in enumerate(vals[order])}
            m = np.zeros(S.shape, np.uint8); m[hm] = [idx.get(int(v), 0) if int(v) in idx else 0 for v in e[hm]]
            mu = np.repeat(np.repeat(m, f, 0), f, 1)[ox:ox + 2 * H, oy:oy + 2 * H]
            EARLY[f"{lab}|{tile}"] = mu.T
        ids1 = set(x[0] for x in dom.get(1, []) + dom.get(2, []))
        ids34 = set(x[0] for x in dom.get(3, []) + dom.get(4, []))
        rec.update(n_svs=int(len(allsv)), early_2020_by_tile=json.dumps(dom),
                   process_tiles_share_junction_early_root=bool(dom.get(3) and dom.get(4) and dom[3][0][0] in ids1 and dom[4][0][0] in ids1),
                   n_early_roots_all_tiles=len(ids1 | ids34),
                   late_2022_n_roots=len(set(er["2022-01-01"].values())) if isinstance(er["2022-01-01"], dict) else er["2022-01-01"])
        print("merge", rec, flush=True)
        rows.append(rec)
    np.savez_compressed(os.path.join(out, "em_proof_early.npz"), keys=np.array(list(EARLY)), early=np.array(list(EARLY.values()), dtype=object),
                        allow_pickle=True)
    pd.DataFrame(rows).to_csv(os.path.join(out, "em_proof_merge.csv"), index=False)


# ---------------------------------------------------------------------------------------------------------------- tiles
def _mesh_abs(lab, ds, rid, ctr):
    """Mesh (nm, absolute) and faces (0-based) of a row's neuron, from the same caches points() reads."""
    if ds == "fafb":
        md = "data/cache/cytoneme_survey/" + ("mesh_fafb_dnc" if lab.startswith("DNc") else "mesh_fafb")
        V = pd.read_csv(f"{md}/mesh_{rid}_v.csv.gz").values * 1000 + ctr; F = pd.read_csv(f"{md}/mesh_{rid}_f.csv.gz").values - 1
    else:
        md = {(d, i): m for d, i, _, m in MP.TILES}[(ds, rid)]     # the CAVE mesh crop of the gallery (um, centred on the survey centre)
        V, F = MP.read_mesh(md, rid); V = V * 1000 + ctr
    return V, F


def tiles(d):
    """npz from `fetch` -> per tile: EM (contrast-stretched), host edge (host + enclosed holes <= 0.5 um^2, so organelles and
    vesicles do not draw rings), other segments' edges, early-root map; per row a locator silhouette (the mesh projected on the
    EM section plane, x right / y down as in the tiles, 20 nm px) and the tile and NP-DCV positions in tile fractions."""
    from PIL import Image, ImageDraw
    from scipy import ndimage as ndi
    z = np.load(os.path.join(d, "em_proof_crops.npz"), allow_pickle=True)
    ez = os.path.join(d, "em_proof_early.npz")
    EARLY = dict(zip(*[np.load(ez, allow_pickle=True)[k] for k in ("keys", "early")])) if os.path.exists(ez) else {}
    T = pd.read_csv(f"{OUT}/em_proof_tiles.csv", dtype={"root": str})
    Dv = pd.read_csv(f"{OUT}/em_proof_dcvs.csv", dtype={"root": str})
    os.makedirs(TILES, exist_ok=True)
    marks, locs = [], []
    for key, em, L in zip(z["keys"], z["em"], z["seg"]):
        lab, k = key.split("|"); t = T[(T.row == lab) & (T.tile == int(k))].iloc[0]
        vx = VOX[t.ds][0]; H = em.shape[0] // 2
        host = L == np.uint64(int(t.root))
        holes = ndi.binary_fill_holes(host) & ~host; hl, nh = ndi.label(holes)
        if nh:
            sz = ndi.sum(holes, hl, range(1, nh + 1)) * (vx / 1000) ** 2
            host = host | np.isin(hl, 1 + np.where(sz <= 0.5)[0])
        lo, hi = np.percentile(em, [0.5, 99.5]); g = np.clip((em.astype(float) - lo) / max(hi - lo, 1) * 255, 0, 255)
        edge_any = np.zeros_like(host)
        edge_any[:-1, :] |= L[:-1, :] != L[1:, :]; edge_any[:, :-1] |= L[:, :-1] != L[:, 1:]
        # edge 8 nm wide in both datasets (1 px FAFB, 2 px BANC), so the outline prints at the same weight
        host_edge = host & ~ndi.binary_erosion(host, structure=np.ones((3, 3), bool), iterations=max(1, int(round(8 / vx))))
        other_edge = edge_any & ~ndi.binary_dilation(host, iterations=2)
        stem = f"{TILES}/{lab}_{k}"
        Image.fromarray(g.astype(np.uint8)).save(stem + "_em.png")
        Image.fromarray((host_edge * 255).astype(np.uint8)).save(stem + "_host.png")
        Image.fromarray((other_edge * 255).astype(np.uint8)).save(stem + "_other.png")
        if key in EARLY:
            Image.fromarray(np.asarray(EARLY[key], np.uint8)).save(stem + "_early.png")
        x0 = (round(t.x_nm / vx) - H) * vx; y0 = (round(t.y_nm / vx) - H) * vx; W = 2 * H * vx
        if int(k) == 4:
            q = Dv[(Dv.row == lab) & (np.abs(Dv.z_nm - t.z_nm) <= VOX[t.ds][2])]
            for _, r in q.iterrows():
                fx, fy = (r.x_nm - x0) / W, (r.y_nm - y0) / W
                if 0.04 < fx < 0.96 and 0.04 < fy < 0.96:
                    marks.append(dict(row=lab, tile=4, fx=round(fx, 4), fy=round(fy, 4)))
    for (lab, ds, rid), g in T.groupby(["row", "ds", "root"], sort=False):
        ctr = g[["soma_cx", "soma_cy", "soma_cz"]].values[0]; R = 1000 * g.R_surf_um.iloc[0]
        V, F = _mesh_abs(lab, ds, rid, ctr)
        # window: the tiles and the process's NP-DCVs plus 2 um, so the soma edge and the process both show (the whole soma
        # silhouette filled the thumbnail and hid the process)
        pts = np.r_[g[["x_nm", "y_nm"]].values, Dv[Dv.row == lab][["x_nm", "y_nm"]].values]
        lo_ = pts.min(0) - 2000; hi_ = pts.max(0) + 2000; side = max(hi_ - lo_); c = (lo_ + hi_) / 2; lo_ = c - side / 2
        px = 20.0; n = int(side / px)
        keep = np.all(np.linalg.norm(V[F] - ctr, axis=2) < 1000 * (g.R_surf_um.iloc[0] + 4), axis=1)
        im = Image.new("L", (n, n), 0); dr = ImageDraw.Draw(im)
        for tri in V[F[keep]]:
            dr.polygon([((u[0] - lo_[0]) / px, (u[1] - lo_[1]) / px) for u in tri], fill=255)
        im.save(f"{TILES}/{lab}_locator.png")
        for _, t in g.iterrows():
            locs.append(dict(row=lab, what=f"tile{t.tile}", fx=(t.x_nm - lo_[0]) / side, fy=(t.y_nm - lo_[1]) / side, side_nm=side))
        for _, r in Dv[Dv.row == lab].iterrows():
            locs.append(dict(row=lab, what="dcv", fx=(r.x_nm - lo_[0]) / side, fy=(r.y_nm - lo_[1]) / side, side_nm=side))
        print(lab, "locator", n, "px", round(side / 1000, 1), "um", flush=True)
    pd.DataFrame(marks).to_csv(f"{OUT}/em_proof_tile_marks.csv", index=False)
    pd.DataFrame(locs).to_csv(f"{OUT}/em_proof_locator.csv", index=False)


if __name__ == "__main__":
    st = sys.argv[1]
    if st == "points":
        points(repick=[r for r in sys.argv[2].split(",") if r] if len(sys.argv) > 2 and sys.argv[2] != "keep" else ())
    elif st == "fetch":
        fetch(sys.argv[2], sys.argv[3])
    elif st == "tiles":
        tiles(sys.argv[2])
    else:
        raise SystemExit("stage: points [<row,row>] | fetch | tiles")
