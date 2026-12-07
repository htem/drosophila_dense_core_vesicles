#!/usr/bin/env python3
"""cytoneme_soma_contact.py -- which neurons do NP-DCV-filled soma processes ('cytonemes') run against? O2 only.
Hypothesis: some cell types may use a soma process that runs along another neuron's soma, with no synapse, as an
alternative form of somatic communication (e.g. CB2919).

PROBE    a stretch of one neuron's own segment, measured on the flat segmentation (FAFB: FlyWire v783 flywire_v141_m783,
         16 x 16 x 40 nm; BANC: BANC_888_segmentation, 16 x 16 x 45 nm). Two kinds:
         proc  a called soma process (python/cytonemes/cytoneme_survey.py): own voxels 1-7 um past the survey's soma surface
               (SURF_K x R), > 1.5 um from the primary-neurite path, in the 26-connected components that hold the process's
               NP-DCVs (snapped <= 0.4 um). The first 1 um past the surface is left out of every probe, so a soma bulge
               (pear-shaped soma) does not count as process.
         pn    the proximal primary neurite: own voxels 1-10 um past the surface within 1.5 um of the primary-neurite path
               (SWC, cytoneme_survey.primary_path), in the components that hold the path. This is the cortex-cable null.
LENGTH   geodesic distance from the probe's base (voxels within 0.15 um of its inner end) on a 32 x 32 x 40(45) nm grid;
         the probe is cut into 0.1 um geodesic bins and each bin into connected pieces ('segments'), each 0.1 um long (a
         branch counts separately). length = 0.1 um x segments.
CONTACT  a boundary voxel of the probe (own voxel with a 6-neighbour that is not own) is within 100 nm (voxel centres) of
         neuron L if any voxel of L lies within that ball. 'soma' contact: that voxel of L lies inside L's soma, i.e.
         within SURF_K x R_L of L's soma centre (the survey's soma; SURF_K 1.5 as sensitivity). 'any' contact: any voxel
         of a neuron in the meta table. A segment contacts L if any of its boundary voxels does; contact length with L =
         0.1 um x such segments. Glia and unproofread fragments are not neurons and are ignored (a glial sheath therefore
         cannot be seen here; that is checked by eye on EM).
NP-DCVs  each NP-DCV of the neuron (the triage NP-DCV call's NP-only table, np_dcv_table(ds), settings/np_dcv_source.csv) is snapped to the nearest probe voxel (<= 0.3 um) and inherits
         that segment's contact flags.

    python cytoneme_soma_contact.py states  <out>                         read the curated FlyWire states (CAVE token)
    python cytoneme_soma_contact.py probes  <ds> <probes.json> <out> <nproc> [<keep_segment_roots>]   measure prepared probes
    python cytoneme_soma_contact.py matched <ds> <matched.csv> <out> <nproc>  pn probes of matched neurons (SWC here)
    python cytoneme_soma_contact.py called  <ds> <out> <nproc> <budget_s> [<priority_types>]  every called K=2 process
    python cytoneme_soma_contact.py siteprobes <out> <nproc>              cable at each state's crosshair (after states)
    python cytoneme_soma_contact.py sites   <out> <centre,centre,...>   mesh ids + EM sites for the vignette (after probes)
    python cytoneme_soma_contact.py vignette <out> <ids.csv> -           meshes + EM tiles around the CB2919 somata
Inputs staged in the workdir: cytoneme_survey.py (imported), cytoneme_survey_{neurons,processes}_<ds>.csv.gz,
cytoneme_survey_run_<ds>.json. Writes <out>/<tag>_{summary,pairs,segments}.csv.gz and a run json.
"""
import glob
import json
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import cell_dcv_source as cds  # noqa: E402  rep_column(): is_rep_subpixel, is_rep only with a warning
from fetch.fetch_data import o2_root, connectomes_root, o2_path   # O2 copy, else the public copy
from common.np_dcv_source import np_dcv_table   # the triage NP-DCV call

D1 = o2_root()
RF = o2_path("fig3_np_rebuild", "run_final_20261107")   # wt/: meta only (no NP call)
CN = connectomes_root()
CFG = {
    "fafb": dict(seg="precomputed://gs://flywire_v141_m783", https=True,
                 meta=os.path.join(RF, "wt", "data", "fafb", "fafb_783_meta.feather"), meta_id="fafb_783_id",
                 det=np_dcv_table("fafb"), root="root_783", xyz=("x", "y", "z"),
                 rep=None, survey_cfg="fafb"),
    "banc": dict(seg="file://" + os.environ.get("BANC_DATA_ROOT", "/path/to/BANC") + "/BANC_888_segmentation", https=False,
                 meta=os.path.join(RF, "wt", "data", "banc", "banc_888_meta.feather"), meta_id="banc_888_id",
                 det=np_dcv_table("banc"), root="root_id",
                 xyz=("global_x_nm", "global_y_nm", "global_z_nm"), rep=cds.REP_SUBPIXEL, survey_cfg="banc"),
}
D_LO_UM, D_HI_UM, PN_HI_UM = 1.0, 7.0, 10.0
PN_TUBE_UM, PN_EXCL_UM = 1.5, 1.5
CONTACT_NM, BIN_UM, SNAP_UM, DCV_SNAP_UM = 100.0, 0.1, 0.4, 0.3
PAD_PROC_UM, PAD_PN_UM = 2.0, 1.5
SITE_UM, SITE_DLO_UM = 3.0, 0.25
STATES = ["4576848520937472", "5910288948264960", "5528453084872704"]


def log(m):
    print(time.strftime("%H:%M:%S"), m, flush=True)


# ------------------------------------------------------------------------------------------------ tables
class Somata:
    """Soma centre (nm) and R (um) of every surveyed neuron, looked up by uint64 id; plus the meta neuron set."""
    def __init__(self, ds, surf_k):
        so = pd.read_csv(f"cytoneme_survey_neurons_{ds}.csv.gz", dtype={"id": str}, usecols=["id", "R_um", "cx", "cy", "cz"])
        so = so.dropna(subset=["cx"])
        ids = so.id.astype(np.uint64).to_numpy(); o = np.argsort(ids)
        self.ids = ids[o]; self.ctr = so[["cx", "cy", "cz"]].to_numpy(float)[o]; self.R = so.R_um.to_numpy(float)[o]
        self.surf_k = surf_k
        try:
            m = pd.read_feather(CFG[ds]["meta"], columns=[CFG[ds]["meta_id"]])
            mid = pd.to_numeric(m[CFG[ds]["meta_id"]].astype(str), errors="coerce").dropna().astype(np.uint64).to_numpy()
        except Exception as e:                                         # loud fallback
            log(f"WARNING meta not read ({type(e).__name__}: {e}); 'any' contact falls back to surveyed somata only")
            mid = self.ids
        self.neur = np.unique(np.concatenate([mid, self.ids]))

    def lookup(self, labs):
        k = np.searchsorted(self.ids, labs); k[k >= len(self.ids)] = 0
        return k, self.ids[k] == labs

    def is_neuron(self, labs):
        k = np.searchsorted(self.neur, labs); k[k >= len(self.neur)] = 0
        return self.neur[k] == labs


_CV = {}


def get_cv(ds):
    if ds not in _CV:
        from cloudvolume import CloudVolume
        _CV[ds] = CloudVolume(CFG[ds]["seg"], use_https=CFG[ds]["https"], mip=0, fill_missing=True, progress=False)
    return _CV[ds]


def fetch_box(ds, lo_nm, hi_nm):
    cv = get_cv(ds); res = np.array(cv.resolution, float)
    b0 = np.array(cv.bounds.minpt, int); b1 = np.array(cv.bounds.maxpt, int)
    i0 = np.maximum(np.floor(lo_nm / res).astype(int), b0); i1 = np.minimum(np.ceil(hi_nm / res).astype(int), b1)
    vol = np.asarray(cv[i0[0]:i1[0], i0[1]:i1[1], i0[2]:i1[2]])[..., 0]
    return vol, i0, res


# ------------------------------------------------------------------------------------------------ the measurement
def ball(res, r_nm):
    h = np.ceil(r_nm / res).astype(int)
    g = np.stack(np.meshgrid(*[np.arange(-a, a + 1) for a in h], indexing="ij"), -1).reshape(-1, 3)
    dn = np.linalg.norm(g * res, axis=1)
    k = dn <= r_nm
    return g[k], dn[k], h


def measure(p, ds, S, getbox=fetch_box, keep_segments=False):
    """p: dict(pid, root (uint64), kind 'proc'|'pn', ctr (3,) nm, Rs (um), seeds (n,3) nm or None, path (m,3) nm or None,
    dcv (k,3) nm or None). Returns (summary dict, pairs DataFrame, segments DataFrame or None)."""
    t0 = time.time(); root = np.uint64(p["root"]); ctr = np.asarray(p["ctr"], float); Rs = float(p["Rs"])
    out = dict(pid=p["pid"], root=str(p["root"]), kind=p["kind"], status="ok")
    path = p.get("path"); path = None if path is None or len(path) == 0 else np.asarray(path, float)
    if p["kind"] == "proc":
        reg = np.asarray(p["seeds"], float); pad = PAD_PROC_UM; dhi = D_HI_UM
    elif p["kind"] == "site":                    # a state's crosshair: own cable within SITE_UM of it, >= SITE_DLO_UM past the surface
        reg = np.asarray(p["seeds"], float); pad = SITE_UM + 0.3; dhi = D_HI_UM
    else:
        if path is None:
            out["status"] = "no_path"; return out, None, None
        dp = np.linalg.norm(path - ctr, axis=1) / 1000 - Rs
        reg = path[(dp >= D_LO_UM) & (dp <= PN_HI_UM)]; pad = PAD_PN_UM; dhi = PN_HI_UM + 0.2
        if len(reg) < 3:
            out["status"] = "path_short"; return out, None, None
    try:
        vol, i0, res = getbox(ds, reg.min(0) - pad * 1000, reg.max(0) + pad * 1000)
    except Exception as e:
        out["status"] = f"fetch_failed:{type(e).__name__}"; return out, None, None
    own = vol == root
    oi = np.argwhere(own)
    if len(oi) == 0:
        out["status"] = "root_absent"; return out, None, None
    oxyz = (oi + i0 + 0.5) * res
    d = np.linalg.norm(oxyz - ctr, axis=1) / 1000 - Rs
    cand = (d >= (SITE_DLO_UM if p["kind"] == "site" else D_LO_UM)) & (d <= dhi)
    if p["kind"] == "site":
        cand &= cKDTree(reg).query(oxyz, k=1)[0] <= SITE_UM * 1000
    elif p["kind"] == "pn":
        cand &= cKDTree(reg).query(oxyz, k=1, distance_upper_bound=PN_TUBE_UM * 1000)[0] <= PN_TUBE_UM * 1000
    elif path is not None:
        cand &= cKDTree(path).query(oxyz, k=1)[0] > PN_EXCL_UM * 1000
    if cand.sum() == 0:
        out["status"] = "no_candidate_voxels"; return out, None, None
    cm = np.zeros(vol.shape, bool); ci = oi[cand]; cm[tuple(ci.T)] = True
    lab, nlab = ndi.label(cm, structure=np.ones((3, 3, 3), bool))
    cx = oxyz[cand]; tr = cKDTree(cx)
    snap = {"proc": SNAP_UM, "site": 0.6}.get(p["kind"], PN_TUBE_UM)
    dd, jj = tr.query(reg, k=1, distance_upper_bound=snap * 1000)
    hit = np.unique(lab[tuple(ci[jj[np.isfinite(dd)]].T)])
    hit = hit[hit > 0]
    out["n_seeds"] = int(len(reg)); out["n_seeds_snapped"] = int(np.isfinite(dd).sum())
    if len(hit) == 0:
        out["status"] = "seeds_not_on_segment"; return out, None, None
    M = np.isin(lab, hit)
    mi = np.argwhere(M); mxyz = (mi + i0 + 0.5) * res
    md = np.linalg.norm(mxyz - ctr, axis=1) / 1000 - Rs
    out.update(n_vox=int(len(mi)), vol_um3=float(len(mi) * np.prod(res) / 1e9), d_min_um=float(md.min()), d_max_um=float(md.max()))
    # ---- geodesic on a 2 x 2 (xy) coarse grid
    cidx = mi.copy(); cidx[:, :2] //= 2
    cu, cinv = np.unique(cidx, axis=0, return_inverse=True); cinv = cinv.ravel()
    cres = res * np.array([2, 2, 1])
    ccoord = cu.astype(float)
    cd = np.full(len(cu), np.inf); np.minimum.at(cd, cinv, md)               # min d per coarse cell
    tree_c = cKDTree(ccoord * cres)
    pairs = tree_c.query_pairs(np.linalg.norm(cres) * 1.01, output_type="ndarray")
    if len(pairs) == 0:
        pairs = np.zeros((0, 2), int)
    w = np.linalg.norm((ccoord[pairs[:, 0]] - ccoord[pairs[:, 1]]) * cres, axis=1) / 1000
    G = coo_matrix((w, (pairs[:, 0], pairs[:, 1])), shape=(len(cu), len(cu))).tocsr()
    base = np.where(cd <= cd.min() + 0.15)[0]
    gd = dijkstra(G, directed=False, indices=base, min_only=True)
    unreached = ~np.isfinite(gd)
    if unreached.any():                                   # pieces not joined to the base (crop edge): own geodesic from their own inner end
        ncc, lc = connected_components(G, directed=False)
        for c_ in np.unique(lc[unreached]):
            m_ = np.where(lc == c_)[0]; b_ = m_[cd[m_] <= cd[m_].min() + 0.15]
            gd[m_] = dijkstra(G, directed=False, indices=b_, min_only=True)[m_]
    gbin = np.floor(gd / BIN_UM).astype(np.int64)
    same = gbin[pairs[:, 0]] == gbin[pairs[:, 1]]
    Gs = coo_matrix((np.ones(same.sum()), (pairs[same, 0], pairs[same, 1])), shape=(len(cu), len(cu)))
    nseg, segc = connected_components(Gs, directed=False)
    seg_vox = segc[cinv]
    out["length_um"] = float(nseg * BIN_UM); out["geodesic_max_um"] = float(np.nanmax(gd))
    # ---- boundary voxels and the 100 nm neighbourhood
    ownpad = np.pad(own, 1, constant_values=True)
    nb_not_own = np.zeros(len(mi), bool)
    for ax in range(3):
        for s in (-1, 1):
            q = mi + 1; q[:, ax] += s
            nb_not_own |= ~ownpad[tuple(q.T)]
    bi = np.where(nb_not_own)[0]
    out["n_boundary"] = int(len(bi))
    offs, odist, h = ball(res, CONTACT_NM)
    B = mi[bi]; shp = np.array(vol.shape); recs = []
    for o, od in zip(offs, odist):
        q = B + o
        ok = np.all((q >= 0) & (q < shp), axis=1)
        if not ok.any():
            continue
        qo = q[ok]; L = vol[tuple(qo.T)]
        n_ = (L != 0) & (L != root)
        if not n_.any():
            continue
        n_[n_] = S.is_neuron(L[n_])
        if not n_.any():
            continue
        qo = qo[n_]; L = L[n_]
        k, has = S.lookup(L)
        dc = np.linalg.norm((qo + i0 + 0.5) * res - S.ctr[k], axis=1) / 1000
        sm = has & (dc <= S.surf_k * S.R[k]); sm15 = has & (dc <= 1.5 * S.R[k])
        recs.append((np.where(ok)[0][n_], L, np.full(len(L), od), sm, sm15, has))
    segs = None
    if keep_segments:
        sc = pd.DataFrame({"seg": seg_vox, "x": mxyz[:, 0], "y": mxyz[:, 1], "z": mxyz[:, 2], "d": md})
        segs = sc.groupby("seg").agg(x=("x", "mean"), y=("y", "mean"), z=("z", "mean"), d=("d", "mean"), n=("d", "size")).reset_index()
        segs["gd_um"] = pd.Series(gd).groupby(pd.Series(segc)).mean().reindex(segs.seg).to_numpy()
        segs.insert(0, "pid", p["pid"])
    # ---- NP-DCVs onto segments
    dseg = np.array([], int)
    if p.get("dcv") is not None and len(p["dcv"]):
        dv = np.asarray(p["dcv"], float)
        dq, dj = cKDTree(mxyz).query(dv, k=1, distance_upper_bound=DCV_SNAP_UM * 1000)
        dseg = seg_vox[dj[np.isfinite(dq)]]
    out["n_dcv"] = int(len(dseg))
    if not recs:
        out.update(contact_soma_um=0.0, contact_any_um=0.0, contact_soma15_um=0.0, n_soma_nbrs=0, n_any_nbrs=0, n_dcv_soma=0,
                   n_dcv_any=0, frac_boundary_soma=0.0, secs=round(time.time() - t0, 1))
        return out, pd.DataFrame(), segs
    df = pd.DataFrame({"b": np.concatenate([r[0] for r in recs]), "lab": np.concatenate([r[1] for r in recs]),
                       "dist": np.concatenate([r[2] for r in recs]), "soma": np.concatenate([r[3] for r in recs]),
                       "soma15": np.concatenate([r[4] for r in recs]), "has": np.concatenate([r[5] for r in recs])})
    df["seg"] = seg_vox[bi[df.b.to_numpy()]]
    # per segment x label flags
    sl = df.groupby(["seg", "lab"]).agg(soma=("soma", "any"), soma15=("soma15", "any"), has=("has", "any")).reset_index()
    # per segment, any soma / any neuron
    seg_soma = set(sl.seg[sl.soma]); seg_any = set(sl.seg); seg_soma15 = set(sl.seg[sl.soma15])
    nd = pd.Series(dseg).value_counts() if len(dseg) else pd.Series(dtype=int)

    def ndcv(segset):
        return int(nd[nd.index.isin(list(segset))].sum()) if len(nd) else 0
    mn_any = df.groupby("lab").dist.min(); mn_soma = df[df.soma].groupby("lab").dist.min()
    pr = []
    for L, g in sl.groupby("lab"):
        ss = set(g.seg[g.soma]); sa = set(g.seg)
        pr.append(dict(pid=p["pid"], lab=str(np.uint64(L)), soma_um=len(ss) * BIN_UM, any_um=len(sa) * BIN_UM,
                       soma15_um=int(g.soma15.sum()) * BIN_UM,
                       min_d_any_nm=float(mn_any[L]), min_d_soma_nm=float(mn_soma.get(L, np.nan)),
                       n_dcv_soma=ndcv(ss), n_dcv_any=ndcv(sa), has_soma_entry=bool(g.has.any())))
    pr = pd.DataFrame(pr)
    if keep_segments and segs is not None:
        lab_soma = sl[sl.soma].groupby("seg").lab.apply(lambda s: ";".join(str(np.uint64(x)) for x in s))
        lab_any = sl.groupby("seg").lab.apply(lambda s: ";".join(str(np.uint64(x)) for x in s))
        segs["soma_labs"] = segs.seg.map(lab_soma).fillna(""); segs["any_labs"] = segs.seg.map(lab_any).fillna("")
        dc = pd.Series(dseg).value_counts(); segs["n_dcv"] = segs.seg.map(dc).fillna(0).astype(int)
    bsoma = df[df.soma].b.nunique()
    out.update(contact_soma_um=len(seg_soma) * BIN_UM, contact_any_um=len(seg_any) * BIN_UM, contact_soma15_um=len(seg_soma15) * BIN_UM,
               n_soma_nbrs=int((pr.soma_um > 0).sum()), n_any_nbrs=int(len(pr)), n_dcv_soma=ndcv(seg_soma), n_dcv_any=ndcv(seg_any),
               frac_boundary_soma=float(bsoma / max(len(bi), 1)), secs=round(time.time() - t0, 1))
    return out, pr, segs


# ------------------------------------------------------------------------------------------------ drivers
def surf_k(ds):
    return json.load(open(f"cytoneme_survey_run_{ds}.json"))["call"]["surf_k"]


_S = {}


def _work(args):
    p, ds, keep = args
    if ds not in _S:
        _S[ds] = Somata(ds, surf_k(ds))
    try:
        return measure(p, ds, _S[ds], keep_segments=keep)
    except Exception as e:
        return dict(pid=p["pid"], root=str(p["root"]), kind=p["kind"], status=f"error:{type(e).__name__}:{str(e)[:120]}"), None, None


def run_pool(probes, ds, out, tag, nproc, keep_ids=(), budget_s=None):
    from multiprocessing import Pool
    t0 = time.time(); summ, prs, sgs = [], [], []
    args = [(p, ds, keep_ids == "all" or p["root"] in keep_ids) for p in probes]
    with Pool(nproc) as pool:
        for i, (s, pr, sg) in enumerate(pool.imap_unordered(_work, args, chunksize=1)):
            summ.append(s)
            if pr is not None and len(pr):
                prs.append(pr)
            if sg is not None:
                sgs.append(sg)
            if (i + 1) % 50 == 0 or i + 1 == len(args):
                log(f"{tag}: {i + 1}/{len(args)} ({time.time() - t0:.0f} s)")
                flush(out, tag, summ, prs, sgs)
            if budget_s and time.time() - t0 > budget_s:
                log(f"{tag}: BUDGET {budget_s} s reached after {i + 1}/{len(args)} probes; stopping (coverage recorded)")
                pool.terminate(); break
    flush(out, tag, summ, prs, sgs)
    return dict(n_probes=len(args), n_done=len(summ), secs=round(time.time() - t0))


def flush(out, tag, summ, prs, sgs):
    pd.DataFrame(summ).to_csv(os.path.join(out, f"{tag}_summary.csv.gz"), index=False)
    (pd.concat(prs, ignore_index=True) if prs else pd.DataFrame()).to_csv(os.path.join(out, f"{tag}_pairs.csv.gz"), index=False)
    if sgs:
        pd.concat(sgs, ignore_index=True).to_csv(os.path.join(out, f"{tag}_segments.csv.gz"), index=False)


def swc_path(ds, rid, ctr, R):
    import cytoneme_survey as cs
    c = cs.CFG[CFG[ds]["survey_cfg"]]
    f = os.path.join(c["swc"], c["swc_fmt"].format(rid))
    if not os.path.exists(f):
        return None
    _, xyz, _, pi = cs.read_swc(f)
    return cs.primary_path(xyz, pi, ctr, R)


def cmd_matched(ds, mfile, out, nproc):
    """pn probes for neurons listed in mfile (id column), path from the SWC."""
    S = Somata(ds, surf_k(ds)); m = pd.read_csv(mfile, dtype={"id": str})
    so = pd.read_csv(f"cytoneme_survey_neurons_{ds}.csv.gz", dtype={"id": str}).set_index("id")
    probes = []
    for rid in m.id.unique():
        r = so.loc[rid]; ctr = np.array([r.cx, r.cy, r.cz]); path = swc_path(ds, rid, ctr, r.R_um)
        probes.append(dict(pid=f"{rid}_pn", root=int(rid), kind="pn", ctr=ctr, Rs=S.surf_k * r.R_um, seeds=None, path=path, dcv=None))
    return run_pool(probes, ds, out, f"matched_{ds}", nproc, keep_ids="all")


def find_points_cache(ds):
    pats = [f"{os.path.dirname(os.environ.get('DCV_SSL_DATA1', '/path/to/dcv_ssl'))}/{'*/' * k}data/cache/cytoneme_survey/cytoneme_survey_points_{ds}.parquet" for k in range(0, 5)]
    pats += [os.path.join(RF, "wt", "data", "cache", "cytoneme_survey", f"cytoneme_survey_points_{ds}.parquet")]
    for pt in pats:
        h = sorted(glob.glob(pt), key=os.path.getmtime)
        if h:
            return h[-1]
    return None


def cmd_called(ds, out, nproc, budget_s, prio=""):
    """Every called K = 2 process (DCV screen; mesh check not applied), probes in priority-then-random order."""
    import cytoneme_survey as cs
    sk = surf_k(ds)
    so = pd.read_csv(f"cytoneme_survey_neurons_{ds}.csv.gz", dtype={"id": str})
    pr = pd.read_csv(f"cytoneme_survey_processes_{ds}.csv.gz", dtype={"id": str})
    ids = pr.id[pr.cyt_k2].unique()
    so = so.sort_values("id").reset_index(drop=True)
    cache = find_points_cache(ds)
    info = dict(points_cache=cache, n_neurons=int(len(ids)), n_processes=int(pr.cyt_k2.sum()))
    log(f"called {ds}: points cache {cache}")
    if cache:
        soma_c = pd.read_csv(cache.replace("points", "soma").replace(".parquet", ".csv.gz"), dtype={"id": str})
        pts = pd.read_parquet(cache)
        pts["id"] = soma_c.id.to_numpy()[pts.k.to_numpy()]
        pts = pts[pts.id.isin(set(ids))]
    else:                                                 # loud fallback: re-read the NP table for these neurons
        log("WARNING points cache not found: re-reading the NP table for the called neurons")
        import pyarrow.parquet as pq, pyarrow as pa, pyarrow.compute as pc
        c = CFG[ds]; want = np.sort(ids.astype(np.uint64)); rows = []
        pf = pq.ParquetFile(c["det"])
        if c["rep"]:   # is_rep_subpixel; is_rep (warned) for a table cut from the plain export
            c = dict(c, rep=cds.rep_column(pf.schema_arrow.names, c["det"]))
        for i in range(pf.num_row_groups):
            t = pf.read_row_group(i, columns=[c["root"], *c["xyz"]] + ([c["rep"]] if c["rep"] else []))
            if c["rep"]:
                t = t.filter(t.column(c["rep"]))
            r = pc.cast(t.column(c["root"]), pa.uint64()).to_numpy(zero_copy_only=False)
            kk = np.searchsorted(want, r); kk[kk >= len(want)] = 0; ok = want[kk] == r
            if ok.any():
                rows.append(pd.DataFrame({"id": r[ok].astype(str), "x": t.column(c["xyz"][0]).to_numpy(zero_copy_only=False)[ok],
                                          "y": t.column(c["xyz"][1]).to_numpy(zero_copy_only=False)[ok],
                                          "z": t.column(c["xyz"][2]).to_numpy(zero_copy_only=False)[ok]}))
        P = pd.concat(rows, ignore_index=True)
        sx = so.set_index("id").loc[P.id]
        P["dx"] = P.x.to_numpy() - sx.cx.to_numpy(); P["dy"] = P.y.to_numpy() - sx.cy.to_numpy(); P["dz"] = P.z.to_numpy() - sx.cz.to_numpy()
        P["d"] = np.sqrt(P.dx ** 2 + P.dy ** 2 + P.dz ** 2) / 1000 - sx.R_um.to_numpy()
        pts = P[(P.d >= -1) & (P.d <= 8)]
        info["points_cache"] = "re-read " + c["det"]
    rng = np.random.default_rng(20261111)
    pri = set(x for x in prio.split(",") if x)
    meta_t = so.set_index("id").cell_type
    order = sorted(ids, key=lambda r: (0 if meta_t.get(r) in pri else 1, rng.random()))
    so_i = so.set_index("id"); G = dict(tuple(pts.groupby("id")))
    probes = []
    for rid in order:
        r = so_i.loc[rid]; ctr = np.array([r.cx, r.cy, r.cz]); R = r.R_um
        path = swc_path(ds, rid, ctr, R)
        if path is None or rid not in G:
            continue
        q = G[rid]; d = ((q.d.to_numpy() + R) / R - sk) * R; P = q[["dx", "dy", "dz"]].to_numpy(float)
        _, pp, pid = cs.call_neuron(P, d, ctr, R, path, labels=True)
        dcv = (P[d >= 0.5] + ctr)
        for j, pj in enumerate(pp):
            if not cs.is_cyt(pd.DataFrame([pj]), cs.K_MAIN).iat[0]:
                continue
            probes.append(dict(pid=f"{rid}_{j}", root=int(rid), kind="proc", ctr=ctr, Rs=sk * R, seeds=P[pid == j] + ctr,
                               path=path, dcv=dcv, cell_type=meta_t.get(rid)))
    info["n_probes_built"] = len(probes)
    info.update(run_pool(probes, ds, out, f"called_{ds}", nproc, budget_s=budget_s))
    return info


def cmd_probes(ds, pj, out, nproc, keep=""):
    probes = json.load(open(pj))
    for p in probes:
        for k in ("ctr", "seeds", "path", "dcv"):
            p[k] = None if p.get(k) is None else np.asarray(p[k], float)
    tag = os.path.basename(pj).replace(".json", "")
    return run_pool(probes, ds, out, tag, nproc, keep_ids="all" if keep == "all" else set(int(x) for x in keep.split(",") if x))


def cmd_states(out):
    import requests
    toks = [t for t in (json.load(open(f)).get("token") for f in sorted(glob.glob(os.path.expanduser("~/.cloudvolume/secrets/*secret*.json")))) if t]
    res = {}
    for sid in STATES:
        st = None
        for tok in toks:                          # every secret is tried, as some may have expired
            r = requests.get(f"https://globalv1.flywire-daf.com/nglstate/{sid}", headers={"Authorization": f"Bearer {tok}"}, timeout=60)
            if r.ok:
                st = r.json(); break
        json.dump(st, open(os.path.join(out, f"state_{sid}.json"), "w"))
        sel = {}
        if st:
            for L in st.get("layers", []):
                if L.get("type", "").startswith("segmentation"):
                    sel[L.get("name")] = dict(segments=L.get("segments", []), hidden=L.get("hiddenSegments", []),
                                              colors=L.get("segmentColors", {}))
            pos = st["navigation"]["pose"]["position"]
            res[sid] = dict(http=r.status_code, position_nm=list(np.array(pos["voxelCoordinates"]) * np.array(pos["voxelSize"])),
                            layers=sel)
        else:
            res[sid] = dict(http=r.status_code)
    json.dump(res, open(os.path.join(out, "states_summary.json"), "w"), indent=1)
    return res


def cmd_vignette(out, idsfile, centre_root, ds="fafb"):
    """Meshes (within 14 um of each CB2919 soma centre) of the listed ids, and EM tiles (8 nm, FlyWire-aligned FAFB v14)
    at listed sites (sites.csv: site, x, y, z nm) with the flat-seg labels (16 nm), the NP-DCVs on the section and, for a
    contact site, the outline masks of its two neurons (<site>_{src,part}_edge.png)."""
    from cloudvolume import CloudVolume
    from PIL import Image
    import pyarrow.parquet as pq
    ids = pd.read_csv(idsfile, dtype={"id": str, "centre": str})
    cv = get_cv(ds); so = pd.read_csv(f"cytoneme_survey_neurons_{ds}.csv.gz", dtype={"id": str}).set_index("id")
    os.makedirs(os.path.join(out, "mesh"), exist_ok=True)
    done = 0
    for cen, g in ([] if os.environ.get("CSC_SKIP_MESH") else ids.groupby("centre")):   # CSC_SKIP_MESH=1: EM tiles only
        c = so.loc[cen, ["cx", "cy", "cz"]].to_numpy(float)
        for rid in g.id.unique():
            fo = os.path.join(out, "mesh", f"mesh_{cen}_{rid}_v.csv.gz")
            if os.path.exists(fo):
                continue
            try:
                m = cv.mesh.get(int(rid)); m = m[int(rid)] if isinstance(m, dict) else m
                v = (np.asarray(m.vertices, float) - c) / 1000; f = np.asarray(m.faces, np.int64).reshape(-1, 3)
                keep = np.all(np.linalg.norm(v[f], axis=2) <= 14.0, axis=1)
                f = f[keep]; u, inv = np.unique(f.ravel(), return_inverse=True)
                pd.DataFrame(v[u], columns=["x", "y", "z"]).round(4).to_csv(fo, index=False)
                pd.DataFrame(inv.reshape(-1, 3) + 1, columns=["a", "b", "c"]).to_csv(fo.replace("_v.csv", "_f.csv"), index=False)
                done += 1
            except Exception as e:
                log(f"WARNING mesh {rid}: {type(e).__name__}: {e}")
    sites_f = os.path.join(os.path.dirname(idsfile) or ".", "sites.csv")
    nt = 0
    if os.path.exists(sites_f):
        sites = pd.read_csv(sites_f)
        em = CloudVolume("precomputed://https://bossdb-open-data.s3.amazonaws.com/flywire/fafbv14", use_https=True, progress=False,
                         mip=1, fill_missing=True)
        roots = ids.id.unique().tolist()
        det = pq.read_table(CFG[ds]["det"], columns=[CFG[ds]["root"], "x", "y", "z"],
                            filters=[(CFG[ds]["root"], "in", [str(x) for x in roots])]).to_pandas()
        os.makedirs(os.path.join(out, "em"), exist_ok=True)
        HALF = 125                                                    # 8 nm px: 2.0 um square
        for s in sites.itertuples():
            vx, vy, vz = int(round(s.x / 8)), int(round(s.y / 8)), int(round(s.z / 40))
            img = np.squeeze(np.asarray(em[vx - HALF:vx + HALF, vy - HALF:vy + HALF, vz:vz + 1])).T
            sg = np.squeeze(np.asarray(cv[(vx - HALF) // 2:(vx + HALF) // 2, (vy - HALF) // 2:(vy + HALF) // 2, vz:vz + 1])).T
            Image.fromarray(img.astype(np.uint8)).save(os.path.join(out, "em", f"{s.site}_em.png"))
            np.save(os.path.join(out, "em", f"{s.site}_seg.npy"), sg.astype(np.uint64))
            dd = det[(abs(det.z - vz * 40) <= 60) & (abs(det.x / 8 - vx) < HALF) & (abs(det.y / 8 - vy) < HALF)].copy()
            dd["px"] = dd.x / 8 - (vx - HALF); dd["py"] = dd.y / 8 - (vy - HALF)
            dd.to_csv(os.path.join(out, "em", f"{s.site}_det.csv"), index=False)
            # outlines of the two neurons of a contact site (<source root>_<probe>_<apposed root>_<k>) on the 8 nm tile:
            # the 16 nm labels upsampled x2, a pixel of the neuron with a 4-neighbour that is not (the panel burns them in)
            nm = str(s.site).split("_")
            if len(nm) == 4 and nm[0].isdigit() and nm[2].isdigit():
                up = np.kron(sg.astype(np.uint64), np.ones((2, 2), dtype=np.uint64))
                for who, rid in (("src", nm[0]), ("part", nm[2])):
                    m = up == np.uint64(int(rid))
                    e = m & ~(np.roll(m, 1, 0) & np.roll(m, -1, 0) & np.roll(m, 1, 1) & np.roll(m, -1, 1))
                    Image.fromarray((e * 255).astype(np.uint8)).save(os.path.join(out, "em", f"{s.site}_{who}_edge.png"))
            json.dump(dict(site=s.site, vx8=vx, vy8=vy, z=vz, half=HALF, seg_origin16=[(vx - HALF) // 2, (vy - HALF) // 2], std=float(img.std())),
                      open(os.path.join(out, "em", f"{s.site}_info.json"), "w"))
            nt += 1
    return dict(meshes=done, tiles=nt)


def cmd_sites(out, centres, n_hl=3):
    """EM sites and mesh ids for the vignette. highlighted.csv (staged): id, state, x, y, z (crosshair nm) of the states'
    highlighted segments. Mesh ids: every neuron within 100 nm (soma or any compartment) of the centre neurons' process
    and site probes, plus the highlighted ones. EM sites: each state crosshair, and for each site/process probe of a
    centre neuron the soma-contact segments with each highlighted neuron (3 per pair, 20/50/80% of the contact's geodesic
    span)."""
    cen = [c for c in centres.split(",") if c]
    hl = pd.read_csv("highlighted.csv", dtype={"id": str, "state": str})
    prs, sgs = [], []
    for stem in ("probes_fafb", "sites_fafb"):
        fp = os.path.join(out, f"{stem}_pairs.csv.gz"); fs = os.path.join(out, f"{stem}_segments.csv.gz")
        if os.path.exists(fp) and os.path.getsize(fp) > 30:
            prs.append(pd.read_csv(fp, dtype={"pid": str, "lab": str}))
        if os.path.exists(fs) and os.path.getsize(fs) > 30:
            sgs.append(pd.read_csv(fs, dtype={"pid": str, "soma_labs": str, "any_labs": str}))
    pr = pd.concat(prs, ignore_index=True); sg = pd.concat(sgs, ignore_index=True)
    ids = []; sites = []
    for s_ in hl.drop_duplicates("state").itertuples():
        if pd.notna(s_.x):                            # rows with no crosshair (e.g. the matrix's DNc02 -> IPC pair) add ids only
            sites.append(dict(site=f"state{s_.state}", x=s_.x, y=s_.y, z=s_.z))
    H = set(hl.id)
    for c in cen:
        pp = pr[pr.pid.str.startswith(c + "_") & ~pr.pid.str.endswith("_pn")]
        for lab in set(pp.lab) | H:
            ids.append(dict(centre=c, id=lab))
        ids.append(dict(centre=c, id=c))
        for pid, g in pp.groupby("pid"):
            s2 = sg[sg.pid == pid]
            for lab in g.lab[(g.soma_um > 0) & g.lab.isin(H)]:
                cs_ = s2[s2.soma_labs.fillna("").str.split(";").apply(lambda x: lab in x)].sort_values("gd_um")
                for k, qv in enumerate([0.2, 0.5, 0.8][:n_hl]):
                    if len(cs_):
                        r = cs_.iloc[min(int(qv * len(cs_)), len(cs_) - 1)]
                        sites.append(dict(site=f"{pid}_{lab}_{k}", x=r.x, y=r.y, z=r.z))
    pd.DataFrame(ids).drop_duplicates().to_csv(os.path.join(out, "vignette_ids.csv"), index=False)
    pd.DataFrame(sites).drop_duplicates("site").to_csv(os.path.join(out, "sites.csv"), index=False)
    return dict(n_ids=len(ids), n_sites=len(sites), highlighted=sorted(H))


def cmd_siteprobes(out, nproc, ds="fafb"):
    """One 'site' probe per (state, selected surveyed neuron of the source type): own cable within SITE_UM of the state's
    crosshair, >= SITE_DLO_UM past the soma surface (the state views sit ~1 um past the spherical surface, inside the 1 um the
    process probes leave out). Writes highlighted.csv (every selected segment of every state) for cmd_sites."""
    import pyarrow.parquet as pq
    st = json.load(open(os.path.join(out, "states_summary.json")))
    so = pd.read_csv(f"cytoneme_survey_neurons_{ds}.csv.gz", dtype={"id": str}).set_index("id")
    sk = surf_k(ds); hl = []; probes = []
    for sid, v in st.items():
        if "position_nm" not in v:
            continue
        x, y, z = v["position_nm"]
        for L in v["layers"].values():
            for seg in L.get("segments", []):
                hl.append(dict(id=seg, state=sid, x=x, y=y, z=z, layer_colour=L.get("colors", {}).get(seg, "")))
    hl = pd.DataFrame(hl)
    if os.path.exists("extra_highlighted.csv"):     # pairs to tile that are not in a state (id, state label, no crosshair)
        hl = pd.concat([hl, pd.read_csv("extra_highlighted.csv", dtype={"id": str, "state": str})], ignore_index=True)
    hl.to_csv("highlighted.csv", index=False); hl.to_csv(os.path.join(out, "highlighted.csv"), index=False)
    roots = sorted(set(hl.id) & set(so.index))
    det = pq.read_table(CFG[ds]["det"], columns=[CFG[ds]["root"], "x", "y", "z"],
                        filters=[(CFG[ds]["root"], "in", [str(r) for r in roots])]).to_pandas()
    det[CFG[ds]["root"]] = det[CFG[ds]["root"]].astype(str)
    for h in hl.itertuples():
        if pd.isna(h.x) or h.id not in so.index or so.loc[h.id, "cell_type"] != "CB2919":
            continue
        r = so.loc[h.id]; ctr = np.array([r.cx, r.cy, r.cz])
        dv = det[det[CFG[ds]["root"]] == h.id][["x", "y", "z"]].to_numpy(float)
        probes.append(dict(pid=f"{h.id}_s{h.state}", root=int(h.id), kind="site", ctr=ctr, Rs=sk * r.R_um,
                           seeds=np.array([[h.x, h.y, h.z]]), path=None, dcv=dv))
    info = dict(n_highlighted=int(len(hl)), n_site_probes=len(probes))
    info.update(run_pool(probes, ds, out, f"sites_{ds}", nproc, keep_ids="all"))
    return info


def main():
    a = sys.argv[1:]; cmd = a[0]
    out = {"states": lambda: a[1], "probes": lambda: a[3], "matched": lambda: a[3], "called": lambda: a[2], "vignette": lambda: a[1],
           "sites": lambda: a[1], "siteprobes": lambda: a[1]}[cmd]()
    os.makedirs(out, exist_ok=True)
    if cmd == "states":
        r = cmd_states(out)
    elif cmd == "probes":
        r = cmd_probes(a[1], a[2], out, int(a[4]), a[5] if len(a) > 5 else "")
    elif cmd == "matched":
        r = cmd_matched(a[1], a[2], out, int(a[4]))
    elif cmd == "called":
        r = cmd_called(a[1], out, int(a[3]), float(a[4]), a[5] if len(a) > 5 else "")
    elif cmd == "siteprobes":
        r = cmd_siteprobes(out, int(a[2]))
    elif cmd == "sites":
        r = cmd_sites(out, a[2])
    elif cmd == "vignette":
        r = cmd_vignette(out, a[2], a[3])
    rf = os.path.join(out, "cytoneme_soma_contact_run.json")
    run = json.load(open(rf)) if os.path.exists(rf) else {}
    run[f"{cmd}_{a[1] if cmd != 'states' else ''}"] = dict(r if isinstance(r, dict) else {}, argv=a, date=time.strftime("%Y-%m-%d %H:%M"),
                                                           params=dict(D_LO_UM=D_LO_UM, D_HI_UM=D_HI_UM, PN_HI_UM=PN_HI_UM, PN_TUBE_UM=PN_TUBE_UM,
                                                                       PN_EXCL_UM=PN_EXCL_UM, CONTACT_NM=CONTACT_NM, BIN_UM=BIN_UM))
    json.dump(run, open(rf, "w"), indent=1, default=str)
    log(f"{cmd} done: {json.dumps(r, default=str)[:400]}")


if __name__ == "__main__":
    main()
