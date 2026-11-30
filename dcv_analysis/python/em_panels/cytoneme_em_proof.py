#!/usr/bin/env python3
"""S11 cytoneme EM proof (ASB 2026-11-11: "For main cytoneme cell type hits, can we show EM cutouts in the supp, so reader is
assured they are indeed cytonemes of that neuron and not false merges of another neuron.").

One row per Figure 3e gallery hit (the SAME neuron and the SAME process as 3e, `cell_dcv_v4_cytoneme_gallery_stats.txt`):
s-LNv_b (BANC 720575941505232578), DNc02 720575940625733351, DNc01 720575940632991815 (the SIFa neuron of S11's omega panel),
KCg-m 720575940606967730, OCC02b 720575940632231193, Dm20 720575940618322833, IbSpsP 720575940625213898 (FAFB).
Process = 3e's choice: FAFB, the mesh-confirmed process with the most NP-DCVs (`.cyt_tile_fafb`); BANC, the largest
single-linkage cluster (0.8 um, >= 10 NP-DCVs) of the in_thin NP-DCVs of `lnv_cytoneme_points_exemplar.csv.gz` that reaches
farthest past the soma surface (3e draws them all).

Four tiles per row, 2.0 um field, centred on:
  1 the JUNCTION: walking the shortest mesh-surface path from the vertex nearest the process's NP-DCV centroid toward the soma,
    the first vertex inside R_surf + 0.5 um, on the nearest section (within 12) whose in-plane mesh slice joins soma and process (R_surf = the survey's calibrated soma surface; BANC: the soma radius of
    lnv_cytoneme_processes.csv, nucleus-centred);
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
  points  (laptop)  -> data/derived/cytoneme_em_proof/em_proof_tiles.csv, em_proof_dcvs.csv
  fetch   (O2)      python cytoneme_em_proof.py fetch em_proof_tiles.csv out/   -> out/em_proof_crops.npz, out/em_proof_merge.csv
  tiles   (laptop)  python python/em_panels/cytoneme_em_proof.py tiles <dir with em_proof_crops.npz>  -> data/derived/cytoneme_em_proof/tiles/*.png,
                    em_proof_tile_marks.csv, em_proof_locator.csv
Panel: R/figures/panels_cytoneme_em_proof.R.
"""
import json
import os
import sys

import numpy as np
import pandas as pd

OUT = "data/derived/cytoneme_em_proof"
CACHE = "data/cache/cytoneme_em_proof"          # BANC mesh export, O2 outputs (gitignored)
TILES = "data/derived/cytoneme_em_proof/tiles"   # drawn PNGs (tracked; the panel reads them)
CYT = "data/derived/cytoneme_survey"
FIELD_NM = 2000.0
ROWS = [("s-LNv_b", "banc", "720575941505232578"), ("DNc02", "fafb", "720575940625733351"),
        ("DNc01", "fafb", "720575940632991815"), ("KCg-m", "fafb", "720575940606967730"),
        ("OCC02b", "fafb", "720575940632231193"), ("Dm20", "fafb", "720575940618322833"),
        ("IbSpsP", "fafb", "720575940625213898")]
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


def points():
    from scipy.cluster.hierarchy import fcluster, linkage
    E = pd.read_csv(f"{CYT}/cytoneme_survey_exemplar_points_fafb.csv.gz", dtype={"id": str})
    Dn = pd.read_csv(f"{CYT}/dnc_exemplar_points_fafb.csv.gz", dtype={"id": str})
    chk = pd.read_csv(f"{CYT}/cytoneme_mesh_check_fafb.csv", dtype={"id": str})
    dchk = pd.read_csv(f"{CYT}/dnc_mesh_check_fafb.csv", dtype={"id": str})
    SV = pd.read_csv(f"{CYT}/cytoneme_survey_neurons_fafb.csv.gz", dtype={"id": str})
    tiles, dcvs = [], []
    for lab, ds, rid in ROWS:
        if ds == "fafb":
            dnc = lab.startswith("DNc"); src, cc = (Dn, dchk) if dnc else (E, chk)
            e = src[src.id == rid]; conf = cc[(cc.id == rid) & (cc.verdict == "confirmed")].proc.tolist()
            pr = int(e[e.proc.isin(conf)].proc.value_counts().index[0])
            P = e[e.proc == pr][["x_um", "y_um", "z_um"]].values; Rs = float(e.R_surf_um.iloc[0])
            md = "data/cache/cytoneme_survey/" + ("mesh_fafb_dnc" if dnc else "mesh_fafb")
            V = pd.read_csv(f"{md}/mesh_{rid}_v.csv.gz").values; F = pd.read_csv(f"{md}/mesh_{rid}_f.csv.gz").values - 1
            ctr = SV.loc[SV.id == rid, ["cx", "cy", "cz"]].values[0].astype(float)
            proc_lab = f"survey process {pr} (mesh-confirmed, {len(P)} NP-DCVs)"
        else:
            nu = pd.read_csv("data/banc/banc_888_nuclei.csv.gz", dtype={"pt_root_id": str})
            ctr = nu.loc[(nu.pt_root_id == rid) & (nu.n_nuclei_on_root == 1), ["x_nm", "y_nm", "z_nm"]].values[0].astype(float)
            prc = pd.read_csv("data/derived/presynapse/lnv_cytoneme_processes.csv", dtype={"root_id": str})
            Rs = float(prc.loc[prc.root_id == rid, "soma_r_um"].iloc[0])
            bp = pd.read_csv("data/derived/presynapse/lnv_cytoneme_points_exemplar.csv.gz")
            Pt = bp.loc[bp.in_thin, ["dx_nm", "dy_nm", "dz_nm"]].values / 1000
            dmr = bp.loc[bp.in_thin, "d_minus_r_um"].values
            cl = fcluster(linkage(Pt, "single"), 0.8, "distance")
            # the cluster of >= 10 thin-process NP-DCVs that reaches farthest past the soma surface (median d - R): v1 took the
            # largest (30 NP-DCVs, median 1.2 um out), whose tiles were 82-87% s-LNv segment, i.e. soma cytoplasm, not a process
            cs = pd.DataFrame(dict(cl=cl, d=dmr)).groupby("cl").d.agg(["size", "median"])
            top = cs[cs["size"] >= 10]["median"].idxmax()
            P = Pt[cl == top]
            mv = f"{CACHE}/mesh_banc_{rid}_v.csv.gz"
            if not os.path.exists(mv):
                raise SystemExit(f"STOP: {mv} absent -- export the cached bancr mesh (data/cache_banc_mesh/{rid}.rds) first")
            V = (pd.read_csv(mv).values - ctr) / 1000; F = pd.read_csv(f"{CACHE}/mesh_banc_{rid}_f.csv.gz").values - 1
            keep = np.linalg.norm(V, axis=1) < 15; idx = np.where(keep)[0]; rm = -np.ones(len(V), int); rm[idx] = np.arange(len(idx))
            F = rm[F]; F = F[np.all(F >= 0, axis=1)]; V = V[idx]
            proc_lab = f"in_thin NP-DCV cluster reaching farthest past the soma surface ({len(P)} NP-DCVs)"
        t = _path_tiles(V, F, P, Rs)
        vz = VOX[ds][2]
        kj = _junction_section(V, F, t["J"], Rs, vz / 1000)
        jnote = "neck in plane" if kj is not None else "neck out of plane (no section within +-12 shows it); junction section used"
        kj = 0 if kj is None else kj
        for k, key in [(1, "J"), (2, "J"), (3, "M"), (4, "D")]:
            p = ctr + 1000 * t[key]
            sec = int(round(p[2] / vz)) + (kj if k in (1, 2) else 0) + (1 if k == 2 else 0)
            tiles.append(dict(row=lab, ds=ds, root=rid, tile=k, x_nm=round(p[0], 1), y_nm=round(p[1], 1), z_nm=round(sec * vz, 1),
                              section=sec, soma_cx=ctr[0], soma_cy=ctr[1], soma_cz=ctr[2], R_surf_um=round(Rs, 3),
                              u_x=t["u"][0], u_y=t["u"][1], u_z=t["u"][2], junction_path_um=round(t["L_junction_um"], 2),
                              process=proc_lab, junction_section=jnote))
        for q in P:
            p = ctr + 1000 * q
            dcvs.append(dict(row=lab, ds=ds, root=rid, x_nm=round(p[0], 1), y_nm=round(p[1], 1), z_nm=round(p[2], 1)))
        print(lab, ds, rid, proc_lab, "junction path", round(t["L_junction_um"], 2), "um;", jnote, "offset", kj, flush=True)
    os.makedirs(OUT, exist_ok=True)
    pd.DataFrame(tiles).to_csv(f"{OUT}/em_proof_tiles.csv", index=False)
    pd.DataFrame(dcvs).to_csv(f"{OUT}/em_proof_dcvs.csv", index=False)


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
                    "path": "/n/data3_vast/hms/neurobio/htem/temcagt/datasets/BANC/EM-4nm"}}, read=True).result()
    sg_b = ts.open({"driver": "neuroglancer_precomputed", "kvstore": {"driver": "file",
                    "path": "/n/data3_vast/hms/neurobio/htem/temcagt/datasets/BANC/BANC_888_segmentation"}, "scale_index": 0},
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
        V = pd.read_csv(f"{CACHE}/mesh_banc_{rid}_v.csv.gz").values.astype(float); F = pd.read_csv(f"{CACHE}/mesh_banc_{rid}_f.csv.gz").values - 1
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
        points()
    elif st == "fetch":
        fetch(sys.argv[2], sys.argv[3])
    elif st == "tiles":
        tiles(sys.argv[2])
    else:
        raise SystemExit("stage: points | fetch | tiles")
