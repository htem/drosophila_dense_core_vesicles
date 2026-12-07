#!/usr/bin/env python3
"""dcv_membrane_contact.py -- which NP-DCVs sit against their host neuron's plasma membrane, and where are they?

An INVENTORY of where membrane-adjacent NP-DCVs are found: no null model.

POPULATION  the two-pools cohort of panel 3h (data/derived/presynapse/presyn_pools_cohort.csv), NP-DCVs of the triage NP-DCV call's
            NP-only table (np_dcv_table(ds), settings/np_dcv_source.csv).
COVARIATES  (every NP-DCV of a cohort neuron)
            comp      compartment rule on the split SWC: soma = nearest node <= 5 um geodesic from the SWC root or the DCV <= 10 um
                      Euclidean from it; else the nearest node's label (7 pn, 4 linker, 2 axon, 3 dendrite; other labels, or a
                      neuron with no 2/3 label anywhere -> undet)
            r_node    SWC radius (nm) of the nearest node (caliber); quintiles are taken within neuron in analysis
            d_pre     3D distance (nm) to the nearest own presynapse
            n1        other NP-DCVs of the same neuron within 1 um (3D)
SAMPLE      up to N_PER NP-DCVs per stratum comp x near (<= 1 um), seed SEED + neuron index; weights = stratum size / sampled
CONTACT     representative section z of the detection; flat segmentation at 16 nm (BANC_888_segmentation 16x16x45 / FlyWire
            flywire_v141_m783 16x16x40). Host mask = host voxels + enclosed holes <= HOLE_UM2 in a (2H+1)^2 crop. d = in-plane
            distance from the centroid to the nearest non-host voxel centre; edge gap g = d - 8 - r, r = equivalent radius.
            Membrane-adjacent: g <= 16 nm (primary), <= 32 nm (sensitivity). Also a 3D gap over sections z-2..z+2, and the
            gap for three centroid conventions (OFFS).

    python dcv_membrane_contact.py run  <banc|fafb> <cohort.csv> <out_dir> <nproc> [<max_neurons>] [<pn_packets.csv.gz>]
    python dcv_membrane_contact.py emsheet banc <out_dir> <n_each>       blind EM crops for the contact sheet (BANC)
    python dcv_membrane_contact.py gallery banc <out_dir> <n_per>       EM-4nm gallery candidates per compartment (BANC)
    python dcv_membrane_contact.py maskrun <ds> <samples.parquet> <out> <nproc>   mask-based contact for existing samples
    python dcv_membrane_contact.py empool banc <samples.parquet> <mask.parquet> <old_sheet_key.csv> <out>   EM pools
    python dcv_membrane_contact.py probe2 banc <key.csv> <out>        the frozen-rule measures (appose_one) for scored crops
    python dcv_membrane_contact.py apposerun banc <samples.parquet> <out> <nproc>   the same for every sample
    python dcv_membrane_contact.py topup <ds> <cohort.csv> <prior.parquet> <out> <nproc> <part> <nparts> <pass> [<pn_packets.csv.gz>|-]
                                      second sample: new NP-DCVs to reach DMC_TOPUP_TARGET scored per neuron,
                                      even over compartments; contact_one + appose_one on each; soma-capture numerator (pass 1)
    python dcv_membrane_contact.py empool2 banc <samples> <appose.parquet> <sheet1_key> <out> <tau> <ext_col> <ext_thr>
    python dcv_membrane_contact.py probe banc <sheet_key.csv> <out>   calibration measures on scored crops (mask, EM gap, obliqueness)
    python dcv_membrane_contact.py maskpoints fafb <dmc_omega_control_fafb.csv> <out.csv>   positive-control masks
    python dcv_membrane_contact.py points <banc|fafb> <points.csv> <out.csv>  gap for arbitrary points (positive control)
"""
import glob
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # python/ (the shared packages)
from common import cell_dcv_source as cds  # noqa: E402  sub-pixel whole-cell exports, export_files(), rep_column()
from fetch.fetch_data import o2_root, connectomes_root, o2_path   # O2 copy, else the public copy
from common.np_dcv_source import np_dcv_table   # the triage NP-DCV call

D1 = o2_root()
RF = o2_path("fig3_np_rebuild", "run_final_20261107")   # wt/: SWC cache, synapses (no NP call)
CN = connectomes_root()
VOLR = os.path.join(os.environ.get("DCV_DETECTOR_ROOT", "/path/to/banc_dcv"), "outputs/bancdcvvol")   # v6 instance volumes (dcv_masks.py)
CFG = {
    "banc": dict(det=np_dcv_table("banc"), root="root_id",
                 xyz=("global_x_nm", "global_y_nm", "global_z_nm"), area="area", rep=cds.REP_SUBPIXEL,
                 syn=os.path.join(CN, "banc", "banc_888", "banc_888_synapses_v3_enriched.parquet"), syn_pre="pre_root_id",
                 syn_xyz=("presyn_x", "presyn_y", "presyn_z"), syn_vox=(16.0, 16.0, 45.0),
                 swc=os.path.join(CN, "banc", "banc_888", "banc_banc_space_split_swc", "{}_split.swc"),
                 seg=os.environ.get("BANC_DATA_ROOT", "/path/to/BANC") + "/BANC_888_segmentation", seg_kv="file",
                 vox=(16.0, 16.0, 45.0),
                 em=os.environ.get("BANC_DATA_ROOT", "/path/to/BANC") + "/EM-sharded-8nm-jpegq75/v0",
                 trunk=os.path.join(D1, "f3r_trunk"),
                 mito=os.path.join(os.environ.get("DCV_MITO", "/path/to/mitochondria"), "banc_mito_hosts_v888.parquet"),
                 mito_root="host_root_id", mito_xyz=("centroid_x_vox16", "centroid_y_vox16", "centroid_z_vox16"),
                 mito_vox=(16.0, 16.0, 45.0), mito_conf=("high", "medium"),
                 inst=os.path.join(VOLR, "banc_cell_dcv_instance_16nm_v6_thr0.8.zarr")),
    "fafb": dict(det=np_dcv_table("fafb"), root="root_783",
                 xyz=("x", "y", "z"), area="area_px8", rep=None,
                 syn=os.path.join(RF, "wt", "data", "fafb", "fafb_783_synapses.parquet"), syn_pre="pre",
                 syn_xyz=("x", "y", "z"), syn_vox=(1.0, 1.0, 1.0),
                 swc=os.path.join(CN, "fafb", "fafb_fafb_space_swc", "{}.swc"),
                 seg="gs://flywire_v141_m783", seg_kv="gcs", vox=(16.0, 16.0, 40.0), em=None,
                 trunk=os.path.join(D1, "f3r_trunk"),
                 mito=os.path.join(os.environ.get("DCV_MITO", "/path/to/mitochondria"), "fafb_783_mito_table_all.parquet"),
                 mito_root="root_id", mito_xyz=("x_nm", "y_nm", "z_nm"), mito_vox=(1.0, 1.0, 1.0), mito_conf=None,
                 inst=os.path.join(VOLR, "fafb_cell_dcv_instance_16nm_v6_thr0.8.zarr")),
}
N_PER = int(os.environ.get("DMC_N_PER", "15"))
SEED = 20261111
H = 40                       # crop half-width, voxels (640 nm at 16 nm)
HOLE_UM2 = 0.5
SOMA_GEO, SOMA_EUC = 5000.0, 10000.0
NEAR_NM = 1000.0
OFFS = {"p8": 8.0, "p0": 0.0, "p2": 2.0}   # centroid convention, nm added to x and y (primary p8)
LABS = {7: "pn", 4: "linker", 2: "axon", 3: "dendrite"}
COMPS = ["soma", "pn", "linker", "axon", "dendrite", "undet"]


# ------------------------------------------------------------------------------------------------------------ inputs
def load_det(ds_, roots):
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.dataset as pds
    c = CFG[ds_]
    d = pds.dataset(c["det"])
    rt = d.schema.field(c["root"]).type
    vals = pa.array(np.asarray(sorted(roots), dtype=np.uint64)).cast(rt) if not pa.types.is_string(rt) else \
        pa.array([str(r) for r in sorted(roots)])
    flt = pc.field(c["root"]).isin(vals)
    if c["rep"]:
        # is_rep_subpixel (area then the sub-pixel area); is_rep, warned, for an NP table cut from the plain export,
        # whose `area` is the 16 nm binary-mask area
        flt = flt & (pc.field(cds.rep_column(d.schema.names, c["det"])) == True)  # noqa: E712
    cols = ["group_id", c["root"], *c["xyz"], c["area"]]
    t = d.to_table(columns=cols, filter=flt).to_pandas()
    t.columns = ["group_id", "root", "x", "y", "z", "area"]
    t["root"] = t.root.astype(np.int64)
    return t


def load_pre(ds_, roots):
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.dataset as pds
    c = CFG[ds_]
    d = pds.dataset(c["syn"])
    rt = d.schema.field(c["syn_pre"]).type
    vals = pa.array([str(r) for r in sorted(roots)]) if (pa.types.is_string(rt) or pa.types.is_large_string(rt)) else \
        pa.array(np.asarray(sorted(roots), dtype=np.int64)).cast(rt)
    t = d.to_table(columns=[c["syn_pre"], *c["syn_xyz"]], filter=pc.field(c["syn_pre"]).isin(vals)).to_pandas()
    t.columns = ["root", "x", "y", "z"]
    t["root"] = t.root.astype(np.int64)
    for a, v in zip("xyz", c["syn_vox"]):
        t[a] = t[a].astype(float) * v
    return t


def load_mito(ds_, roots):
    """own mitochondria as centroid points (nm). BANC: host_root_id (never the CAVE root), confidence high + medium,
    status == ok where the column exists. FAFB: mito_table_all, all rows."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.dataset as pds
    c = CFG[ds_]
    d = pds.dataset(c["mito"])
    names = d.schema.names
    print("mito columns:", names, flush=True)
    rt = d.schema.field(c["mito_root"]).type
    vals = pa.array([str(r) for r in sorted(roots)]) if (pa.types.is_string(rt) or pa.types.is_large_string(rt)) else \
        pa.array(np.asarray(sorted(roots), dtype=np.int64)).cast(rt)
    cols = [c["mito_root"], *c["mito_xyz"]] + [k for k in ("confidence", "status") if k in names]
    t = d.to_table(columns=cols, filter=pc.field(c["mito_root"]).isin(vals)).to_pandas()
    n0 = len(t)
    if c["mito_conf"] and "confidence" in t:
        t = t[t.confidence.astype(str).isin(c["mito_conf"])]
    if c["mito_conf"] and "status" in t:
        t = t[t.status.astype(str) == "ok"]
    print(f"mito: {n0:,} own rows, {len(t):,} kept (confidence/status filter)", flush=True)
    out = pd.DataFrame(dict(root=t[c["mito_root"]].astype(np.int64).to_numpy()))
    for a, col, v in zip("xyz", c["mito_xyz"], c["mito_vox"]):
        out[a] = t[col].astype(float).to_numpy() * v
    return out


def read_swc(path):
    a = np.loadtxt(path, comments="#", ndmin=2)
    from common.swc_prune import prune_table                # DCV_TWIG_PRUNE_UM: short terminal twigs off at the read
    a = prune_table(a)
    nid = a[:, 0].astype(np.int64)
    idx = {v: i for i, v in enumerate(nid)}
    par = np.array([idx.get(int(p), -1) for p in a[:, 6]], np.int64)
    return a[:, 1].astype(int), a[:, 2:5], a[:, 5], par


def geodesic_from_root(xyz, par):
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import dijkstra
    n = len(par)
    ch = np.where(par >= 0)[0]
    w = np.linalg.norm(xyz[ch] - xyz[par[ch]], axis=1)
    G = csr_matrix((w, (ch, par[ch])), shape=(n, n))
    roots = np.where(par < 0)[0]
    root = int(roots[0])
    return root, dijkstra(G, directed=False, indices=root), len(roots)


# ------------------------------------------------------------------------------------------------------------ segmentation
_VOL = {}


def seg_vol(ds_):
    if ds_ not in _VOL:
        import tensorstore as ts
        c = CFG[ds_]
        kv = {"driver": "file", "path": c["seg"]} if c["seg_kv"] == "file" else \
            {"driver": "http", "base_url": "https://storage.googleapis.com/" + c["seg"].replace("gs://", "") + "/"}
        ctx = ts.Context({"cache_pool": {"total_bytes_limit": int(os.environ.get("DMC_CACHE", 600_000_000))}})
        V = ts.open({"driver": "neuroglancer_precomputed", "kvstore": kv, "scale_index": 0}, read=True, context=ctx).result()
        info_res = tuple(float(u.multiplier) for u in V.dimension_units[:3])
        if info_res != tuple(c["vox"]):
            raise SystemExit(f"STOP: {c['seg']} scale 0 is {info_res} nm, the code assumes {c['vox']}")
        _VOL[ds_] = V
    return _VOL[ds_]


def contact_one(ds_, host, x, y, z_nm, r_nm, want3d=True):
    """-> dict of gaps (nm) for one centroid. x, y, z_nm in the dataset's nm frame (export convention)."""
    c = CFG[ds_]
    vx, vy, vz = c["vox"]
    V = seg_vol(ds_)
    zi = int(round(z_nm / vz))
    ix, iy = int(np.floor((x + OFFS["p8"]) / vx)), int(np.floor((y + OFFS["p8"]) / vy))
    x0, y0 = ix - H, iy - H
    z0, z1 = max(zi - 2, 0), zi + 3
    L = np.asarray(V[x0:x0 + 2 * H + 1, y0:y0 + 2 * H + 1, z0:z1].read().result())
    if L.ndim == 4:
        L = L[..., 0]
    kz = zi - z0
    out = dict(seg_centre=int(L[H, H, kz]))
    hostm = (L == np.uint64(host))
    filled = np.zeros_like(hostm)
    n_fill = 0
    for k in range(L.shape[2]):
        h2 = hostm[:, :, k]
        f2 = ndi.binary_fill_holes(h2)
        holes = f2 & ~h2
        if holes.any():
            lab, nl = ndi.label(holes)
            sz = np.bincount(lab.ravel())
            big = np.where(sz * vx * vy / 1e6 > HOLE_UM2)[0]
            big = big[big > 0]
            if len(big):
                f2 = f2 & ~np.isin(lab, big)
            if k == kz:
                n_fill = int(nl)
        filled[:, :, k] = f2
    # disc QC
    gx, gy = np.meshgrid((np.arange(2 * H + 1) + x0 + 0.5) * vx, (np.arange(2 * H + 1) + y0 + 0.5) * vy, indexing="ij")
    cx, cy = x + OFFS["p8"], y + OFFS["p8"]
    disc = (gx - cx) ** 2 + (gy - cy) ** 2 <= max(r_nm, vx / 2) ** 2
    out["disc_host_frac"] = float(hostm[:, :, kz][disc].mean()) if disc.any() else np.nan
    out["disc_filled_frac"] = float(filled[:, :, kz][disc].mean()) if disc.any() else np.nan
    out["n_holes_filled"] = n_fill
    f2 = filled[:, :, kz]
    nh = np.argwhere(~f2)
    if not len(nh):
        for k in OFFS:
            out[f"g2_{k}"] = np.nan
        out.update(g3=np.nan, nn_label=-1, crop_all_host=True)
        return out
    pts = np.c_[(nh[:, 0] + x0 + 0.5) * vx, (nh[:, 1] + y0 + 0.5) * vy]
    T = cKDTree(pts)
    for k, o in OFFS.items():
        d, j = T.query([x + o, y + o])
        out[f"g2_{k}"] = float(d - vx / 2 - r_nm)
        if k == "p8":
            nl_ = L[nh[j, 0], nh[j, 1], kz]
            out["nn_label"] = 0 if nl_ == 0 else 1
            out["d_edge_crop"] = float(min(nh[j, 0], nh[j, 1], 2 * H - nh[j, 0], 2 * H - nh[j, 1]))
    if want3d:
        n3 = np.argwhere(~filled)
        # 3D: distance from the centroid to the nearest point of a non-host voxel BOX (anisotropic voxels: the boundary to
        # the next section lies half a section away, not half a 16-nm voxel), minus r (the DCV as a sphere of radius r)
        lo = np.c_[(n3[:, 0] + x0) * vx, (n3[:, 1] + y0) * vy, (n3[:, 2] + z0 - 0.5) * vz]
        q = np.array([cx, cy, zi * vz])
        dd = np.maximum(np.maximum(lo - q, 0), q - (lo + [vx, vy, vz]))
        out["g3"] = float(np.sqrt((dd ** 2).sum(1)).min() - r_nm)
    out["crop_all_host"] = False
    return out



# ------------------------------------------------------------------------------------------------------------ mask contact
# The detection's OWN 16-nm instance mask (label == group_id), on the flat segmentation's
# grid; contact pixel = mask pixel that is non-host or has a non-host 8-neighbour; arc = contact share of perimeter pixels.
_INST = {}
HM = 40          # crop half-width (voxels) for the host mask and its hole filling, as contact_one
ZW = 4           # sections either side searched for the detection's own label


def inst_vol(ds_):
    if ds_ not in _INST:
        import tensorstore as ts
        ctx = ts.Context({"cache_pool": {"total_bytes_limit": int(os.environ.get("DMC_CACHE", 600_000_000))}})
        _INST[ds_] = ts.open({"driver": "zarr", "kvstore": {"driver": "file", "path": CFG[ds_]["inst"]}}, read=True,
                             context=ctx).result()
    return _INST[ds_]


def host_filled(L, host, vx, vy):
    hostm = (L == np.uint64(host))
    filled = np.zeros_like(hostm)
    for k in range(L.shape[2]):
        h2 = hostm[:, :, k]
        f2 = ndi.binary_fill_holes(h2)
        holes = f2 & ~h2
        if holes.any():
            lab, _ = ndi.label(holes)
            sz = np.bincount(lab.ravel())
            big = np.where(sz * vx * vy / 1e6 > HOLE_UM2)[0]
            big = big[big > 0]
            if len(big):
                f2 = f2 & ~np.isin(lab, big)
        filled[:, :, k] = f2
    return filled


def mask_contact(ds_, gid, host, x, y, z_nm):
    c = CFG[ds_]
    vx, vy, vz = c["vox"]
    zi = int(round(z_nm / vz))
    ix, iy = int(np.floor(x / vx)), int(np.floor(y / vy))     # instance_table convention: voxel i spans [16i, 16i+16)
    x0, y0, z0 = ix - HM, iy - HM, max(zi - ZW, 0)
    sl = (slice(x0, x0 + 2 * HM + 1), slice(y0, y0 + 2 * HM + 1), slice(z0, zi + ZW + 1))
    I = np.asarray(inst_vol(ds_)[sl].read().result())
    if I.ndim == 4:
        I = I[..., 0]
    L = np.asarray(seg_vol(ds_)[sl].read().result())
    if L.ndim == 4:
        L = L[..., 0]
    kz = zi - z0
    out = dict(m_how="own")
    g = np.uint64(gid) if I.dtype.kind == "u" else gid
    M = (I == g)
    if not M[:, :, kz].any():                                  # slab-halo row: the label within 2 px of the centroid
        win = I[HM - 2:HM + 3, HM - 2:HM + 3, kz]
        labs = win[win != 0]
        if not len(labs):
            out.update(m_how="none", m_n=0)
            return out
        g2 = np.bincount(labs.astype(np.int64)).argmax() if labs.max() < 2 ** 62 else labs[0]
        M = (I == I.dtype.type(g2))
        out["m_how"] = "other"
    F = host_filled(L, host, vx, vy)
    nonhost_near = ndi.binary_dilation(~F, structure=np.ones((3, 3, 1), bool))
    cont = M & nonhost_near
    perim = M & ~ndi.binary_erosion(M, structure=np.array([[[0], [1], [0]], [[1], [1], [1]], [[0], [1], [0]]], bool))
    secs = np.where(M.any(axis=(0, 1)))[0]
    out.update(m_n=int(M[:, :, kz].sum()), m_contact=int(cont[:, :, kz].sum()), m_perim=int(perim[:, :, kz].sum()),
               m_arc=float((cont & perim)[:, :, kz].sum() / max(perim[:, :, kz].sum(), 1)),
               m_host_frac=float(F[:, :, kz][M[:, :, kz]].mean()) if M[:, :, kz].any() else np.nan,
               m_contact_sum=int(cont.sum()), m_n_sum=int(M.sum()), m_nsec=int(len(secs)),
               m_contact_max=int(max(cont[:, :, k].sum() for k in secs)) if len(secs) else 0)
    return out


def _maskrun_one(args):
    ds_, S = args
    rows = []
    for d in S.astype({"group_id": object, "root": object}).itertuples():
        try:
            o = mask_contact(ds_, int(d.group_id), int(d.root), float(d.x), float(d.y), float(d.z))
        except Exception as e:  # noqa: BLE001
            print(f"WARNING mask {d.root} {d.group_id}: {e!r}", flush=True)
            o = dict(m_how="error")
        rows.append(dict(group_id=d.group_id, root=d.root, **o))
    return pd.DataFrame(rows)


def maskrun(ds_, samples, out, nproc):
    """mask-based contact for every row of an existing samples parquet (same sampling as the disc run)"""
    from multiprocessing import Pool
    t0 = time.time()
    S = pd.read_parquet(samples, columns=["group_id", "root", "x", "y", "z"])
    print(f"maskrun {ds_}: {len(S):,} samples; instance zarr {CFG[ds_]['inst']}", flush=True)
    _ = inst_vol(ds_); print("instance volume", _.shape, _.dtype, flush=True)
    S = S.sort_values(["root", "z", "y", "x"])
    parts = [g for _, g in S.groupby("root")]
    res = []
    with Pool(nproc) as pool:
        for i, r in enumerate(pool.imap_unordered(_maskrun_one, [(ds_, g) for g in parts], chunksize=4)):
            res.append(r)
            if i % 500 == 0:
                print(f"  {i+1}/{len(parts)} neurons ({time.time()-t0:.0f}s)", flush=True)
    R = pd.concat(res)
    R.to_parquet(os.path.join(out, f"dmc_mask_{ds_}.parquet"), index=False)
    print("m_how:", R.m_how.value_counts().to_dict(), f"({time.time()-t0:.0f}s)", flush=True)


def empool(ds_, samples, maskpq, oldkey, out, seed=20261113):
    """EM crops for the second blind sheet and the gallery (the rule is chosen afterwards, from the scores):
    pool A = 400 random QC-pass samples, pool B = 400 random among n_contact >= 3 (both excluding the first sheet's 80);
    gallery = per compartment an ordered random draw of 40 among n_contact >= 3. 8-nm EM (sheet) and 4-nm EM (gallery)."""
    import tensorstore as ts
    c = CFG[ds_]
    S = pd.read_parquet(samples).merge(pd.read_parquet(maskpq), on=["group_id", "root"], how="inner")
    old = set(pd.read_csv(oldkey).group_id.astype(np.int64))
    ok = S[((S.seg_centre == S.root) | (S.disc_host_frac >= 0.5)) & S.m_n.fillna(0).gt(0) & ~S.group_id.astype(np.int64).isin(old)]
    rng = np.random.default_rng(seed)
    A = ok.iloc[rng.choice(len(ok), 400, replace=False)].assign(pool="A")
    ok3 = ok[ok.m_contact >= 3]
    Bp = ok3.iloc[rng.choice(len(ok3), 400, replace=False)].assign(pool="B")
    gal = []
    for cp in ["soma", "pn", "linker", "dendrite", "axon"]:
        g = ok3[ok3.comp == cp]
        g = g.iloc[rng.permutation(len(g))[:40]]
        gal.append(g.assign(pool="G", draw=np.arange(1, len(g) + 1)))
    P = pd.concat([A, Bp] + gal).reset_index(drop=True)
    em8 = ts.open({"driver": "neuroglancer_precomputed", "kvstore": {"driver": "file", "path": c["em"]}}, read=True).result()
    em4 = ts.open({"driver": "neuroglancer_precomputed",
                   "kvstore": {"driver": "file", "path": os.environ.get("BANC_DATA_ROOT", "/path/to/BANC") + "/EM-4nm"}},
                  read=True).result()
    E8, E4, H4, M4 = [], [], [], []
    for _, d in P.iterrows():
        zi = int(round(d.z / c["vox"][2]))
        if d.pool in ("A", "B"):
            px, py = int(round((d.x + 8) / 8)), int(round((d.y + 8) / 8))
            E8.append(np.asarray(em8[px - 50:px + 50, py - 50:py + 50, zi].read().result()).squeeze().astype(np.uint8))
        else:
            px, py = int(round((d.x + 8) / 4)), int(round((d.y + 8) / 4))
            E4.append(np.asarray(em4[px - 100:px + 100, py - 100:py + 100, zi].read().result()).squeeze().astype(np.uint8))
            sx, sy = (px - 100) // 4, (py - 100) // 4
            L = np.asarray(seg_vol(ds_)[sx:sx + 51, sy:sy + 51, zi].read().result()).squeeze()
            I = np.asarray(inst_vol(ds_)[sx:sx + 51, sy:sy + 51, zi].read().result()).squeeze()
            up = lambda a: np.repeat(np.repeat(a, 4, 0), 4, 1)[(px - 100) - sx * 4:(px - 100) - sx * 4 + 200,
                                                                (py - 100) - sy * 4:(py - 100) - sy * 4 + 200]
            H4.append(up((L == np.uint64(d.root)).astype(np.uint8)))
            M4.append(up((I == I.dtype.type(int(d.group_id))).astype(np.uint8)))
    np.savez_compressed(os.path.join(out, f"dmc_empool_{ds_}.npz"), em8=np.stack(E8), em4=np.stack(E4), host4=np.stack(H4),
                        mask4=np.stack(M4))
    P.drop(columns=[k for k in P.columns if k.startswith("Unnamed")]).to_csv(os.path.join(out, f"dmc_empool_key_{ds_}.csv"),
                                                                               index=False)
    print("empool:", P.pool.value_counts().to_dict(), flush=True)


# ------------------------------------------------------------------------------------------------------------ probe (calibration)
# Calibration of a rule for vesicles docking at the membrane for release: candidate measures on the 80 scored crops of blind
# sheet 1 only. (1) mask contact (mask_contact); (2) EM-intensity gap at native 4 nm
# along the line from the mask centroid to the nearest host-membrane point, largest section; (3) membrane obliqueness: the
# shift of that nearest host-membrane point between the adjacent sections.
def _bilinear(img, xs, ys):
    x0 = np.clip(np.floor(xs).astype(int), 0, img.shape[0] - 2); y0 = np.clip(np.floor(ys).astype(int), 0, img.shape[1] - 2)
    fx, fy = xs - x0, ys - y0
    return (img[x0, y0] * (1 - fx) * (1 - fy) + img[x0 + 1, y0] * fx * (1 - fy) + img[x0, y0 + 1] * (1 - fx) * fy
            + img[x0 + 1, y0 + 1] * fx * fy)


def probe_one(ds_, em4, gid, host, x, y, z_nm, F4=100):
    c = CFG[ds_]
    vx, vy, vz = c["vox"]
    out = mask_contact(ds_, gid, host, x, y, z_nm)
    zi = int(round(z_nm / vz))
    ix, iy = int(np.floor(x / vx)), int(np.floor(y / vy))
    x0, y0, z0 = ix - HM, iy - HM, max(zi - 2, 0)
    sl = (slice(x0, x0 + 2 * HM + 1), slice(y0, y0 + 2 * HM + 1), slice(z0, zi + 3))
    I = np.asarray(inst_vol(ds_)[sl].read().result()); I = I[..., 0] if I.ndim == 4 else I
    L = np.asarray(seg_vol(ds_)[sl].read().result()); L = L[..., 0] if L.ndim == 4 else L
    kz = zi - z0
    M = I[:, :, kz] == I.dtype.type(gid)
    if not M.any():
        return dict(out, p_ok=False)
    Fh = host_filled(L, host, vx, vy)
    # mask centroid and equivalent radius (nm, crop frame: voxel i spans [16 i, 16 i + 16) from x0)
    mx, my = np.nonzero(M)
    C = np.array([(mx.mean() + 0.5) * vx, (my.mean() + 0.5) * vy]); r_m = np.sqrt(M.sum() * vx * vy / np.pi)
    def nearest_nonhost(k):
        nh = np.argwhere(~Fh[:, :, k])
        if not len(nh):
            return None, np.nan
        pts = np.c_[(nh[:, 0] + 0.5) * vx, (nh[:, 1] + 0.5) * vy]
        d, j = cKDTree(pts).query(C)
        return pts[j], float(d)
    Q, dQ = nearest_nonhost(kz)
    if Q is None:
        return dict(out, p_ok=False)
    dn = [nearest_nonhost(k)[1] for k in range(Fh.shape[2]) if k != kz]
    oblq = float(np.nanmax(np.abs(np.array(dn) - dQ))) if len(dn) else np.nan
    # EM at 4 nm around the mask centroid
    cxg, cyg = x0 * vx + C[0], y0 * vy + C[1]                 # global nm
    px, py = int(round(cxg / 4)), int(round(cyg / 4))
    E = np.asarray(em4[px - F4:px + F4, py - F4:py + F4, zi].read().result()).squeeze().astype(float)
    ex0, ey0 = (px - F4) * 4.0, (py - F4) * 4.0               # global nm of pixel [0, 0]'s corner
    u = (Q - C) / max(np.linalg.norm(Q - C), 1e-6); v = np.array([-u[1], u[0]])
    t = np.arange(0, dQ + 60, 1.0)                              # nm from the centroid, through the membrane point
    prof = np.zeros_like(t)
    for w in (-8, -4, 0, 4, 8):                                 # a 16-nm-wide band, 5 lines
        gx = cxg + t * u[0] + w * v[0]; gy = cyg + t * u[1] + w * v[1]
        prof += _bilinear(E, (gx - ex0) / 4 - 0.5, (gy - ey0) / 4 - 0.5)
    prof /= 5
    # local reference levels from the same 4-nm crop: host cytoplasm away from membranes and DCVs; dark membrane level
    up = lambda a: np.repeat(np.repeat(a, 4, 0), 4, 1)
    ox, oy = int(round((ex0 - x0 * vx) / 4)), int(round((ey0 - y0 * vy) / 4))
    Fh4 = up(Fh[:, :, kz])[ox:ox + 2 * F4, oy:oy + 2 * F4]
    anyd = up(I[:, :, kz] != 0)[ox:ox + 2 * F4, oy:oy + 2 * F4]
    if Fh4.shape != E.shape:
        return dict(out, p_ok=False, p_note="crop shape mismatch")
    inner = ndi.binary_erosion(Fh4, iterations=10) & ~ndi.binary_dilation(anyd, iterations=10)   # >= 40 nm from both
    cyto = float(np.median(E[inner])) if inner.sum() > 50 else np.nan
    edge = Fh4 & ~ndi.binary_erosion(Fh4, iterations=3)
    memb = float(np.percentile(E[edge], 20)) if edge.sum() > 20 else np.nan
    # troughs: DCV limiting membrane near the mask edge, plasma membrane near the segmentation boundary
    def tmin(lo, hi):
        m = (t >= lo) & (t <= hi)
        if not m.any():
            return np.nan, np.nan
        j = np.argmin(np.where(m, prof, np.inf)); return float(t[j]), float(prof[j])
    t_d, i_d = tmin(r_m - 16, r_m + 12)
    t_p, i_p = tmin(max(dQ - 24, (t_d if np.isfinite(t_d) else 0) + 4), dQ + 28)
    if np.isfinite(t_d) and np.isfinite(t_p) and t_p > t_d + 2:
        seg = (t > t_d) & (t < t_p); peak = float(prof[seg].max()) if seg.any() else max(i_d, i_p)
    else:
        peak = max(i_d, i_p) if np.isfinite(i_p) else np.nan
    base = min(i_d, i_p) if np.isfinite(i_p) else np.nan
    gap_ratio = (peak - base) / (cyto - base) if np.isfinite(cyto) and cyto > base else np.nan
    return dict(out, p_ok=True, p_r_mask_nm=r_m, p_dQ_nm=dQ, p_edge_gap_nm=dQ - 8 - r_m, p_oblique_nm=oblq,
                p_t_dcv=t_d, p_t_pm=t_p, p_sep_nm=(t_p - t_d) if np.isfinite(t_p) and np.isfinite(t_d) else np.nan,
                p_i_dcv=i_d, p_i_pm=i_p, p_peak=peak, p_cyto=cyto, p_memb=memb, p_gap_ratio=gap_ratio,
                p_nogap=bool(gap_ratio < 0.5) if np.isfinite(gap_ratio) else None), prof, E


def probe(ds_, key_csv, out):
    import tensorstore as ts
    K = pd.read_csv(key_csv)
    em4 = ts.open({"driver": "neuroglancer_precomputed",
                   "kvstore": {"driver": "file", "path": os.environ.get("BANC_DATA_ROOT", "/path/to/BANC") + "/EM-4nm"}},
                  read=True).result()
    print("EM-4nm", em4.shape, em4.dtype, [float(u.multiplier) for u in em4.dimension_units[:3]], flush=True)
    rows, profs, ems = [], {}, {}
    for _, d in K.iterrows():
        try:
            r = probe_one(ds_, em4, int(d.group_id), int(d.root), float(d.x), float(d.y), float(d.z))
            if isinstance(r, tuple):
                r, pr, E = r; profs[f"t{int(d.tile)}"] = pr; ems[f"t{int(d.tile)}"] = E.astype(np.uint8)
        except Exception as e:  # noqa: BLE001
            print(f"WARNING probe tile {d.tile}: {e!r}", flush=True)
            r = dict(p_ok=False, p_note=repr(e)[:120])
        rows.append(dict(tile=int(d.tile), group_id=int(d.group_id), **r))
    R = pd.DataFrame(rows)
    R.to_csv(os.path.join(out, f"dmc_probe80_{ds_}.csv"), index=False)
    np.savez_compressed(os.path.join(out, f"dmc_probe80_{ds_}_profiles.npz"), **profs)
    np.savez_compressed(os.path.join(out, f"dmc_probe80_{ds_}_em4.npz"), **ems)
    print(R.describe().T.to_string(), flush=True)


# ------------------------------------------------------------------------------------------------------------ appose (frozen rule)
# The frozen rule. ONE function measures everything the rule needs, for the calibration crops and the cohort
# alike: equatorial-section EM gap profile (4 nm), mask contact extent (all / largest contiguous run / arc), obliqueness
# (z +- 1), the neighbour label across the membrane (descriptive).
_EM4 = {}


def em4_vol():
    if "v" not in _EM4:
        import tensorstore as ts
        ctx = ts.Context({"cache_pool": {"total_bytes_limit": int(os.environ.get("DMC_CACHE", 600_000_000))}})
        _EM4["v"] = ts.open({"driver": "neuroglancer_precomputed", "kvstore": {"driver": "file",
                             "path": os.environ.get("BANC_DATA_ROOT", "/path/to/BANC") + "/EM-4nm"}}, read=True, context=ctx).result()
    return _EM4["v"]


def appose_one(ds_, gid, host, x, y, z_nm, F4=64, want_profile=False):
    c = CFG[ds_]
    vx, vy, vz = c["vox"]
    zi = int(round(z_nm / vz))
    ix, iy = int(np.floor(x / vx)), int(np.floor(y / vy))
    x0, y0, z0 = ix - HM, iy - HM, max(zi - 1, 0)
    sl = (slice(x0, x0 + 2 * HM + 1), slice(y0, y0 + 2 * HM + 1), slice(z0, zi + 2))
    I = np.asarray(inst_vol(ds_)[sl].read().result()); I = I[..., 0] if I.ndim == 4 else I
    L = np.asarray(seg_vol(ds_)[sl].read().result()); L = L[..., 0] if L.ndim == 4 else L
    kz = zi - z0
    out = dict(a_how="own")
    lab = I.dtype.type(gid)
    M = I[:, :, kz] == lab
    if not M.any():
        win = I[HM - 2:HM + 3, HM - 2:HM + 3, kz]; labs = win[win != 0]
        if not len(labs):
            return dict(a_how="none")
        vals, cnt = np.unique(labs, return_counts=True); lab = vals[np.argmax(cnt)]
        M = I[:, :, kz] == lab; out["a_how"] = "other"
    Fh = host_filled(L, host, vx, vy)
    F2 = Fh[:, :, kz]
    near_nh = ndi.binary_dilation(~F2, structure=np.ones((3, 3), bool))
    cont = M & near_nh
    perim = M & ~ndi.binary_erosion(M, structure=np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]], bool))
    cl, ncl = ndi.label(cont, structure=np.ones((3, 3), bool))
    out.update(a_n=int(M.sum()), a_contact=int(cont.sum()), a_contact_cc=int(np.bincount(cl.ravel())[1:].max()) if ncl else 0,
               a_perim=int(perim.sum()), a_arc=float((cont & perim).sum() / max(perim.sum(), 1)),
               a_mask_host=float(F2[M].mean()))
    mx, my = np.nonzero(M)
    C = np.array([(mx.mean() + 0.5) * vx, (my.mean() + 0.5) * vy]); r_m = float(np.sqrt(M.sum() * vx * vy / np.pi))
    def nearest_nonhost(k):
        nh = np.argwhere(~Fh[:, :, k])
        if not len(nh):
            return None, np.nan, None
        pts = np.c_[(nh[:, 0] + 0.5) * vx, (nh[:, 1] + 0.5) * vy]
        d, j = cKDTree(pts).query(C)
        return pts[j], float(d), tuple(nh[j])
    Q, dQ, qv = nearest_nonhost(kz)
    if Q is None:
        return dict(out, a_ok=False, a_note="no membrane in crop")
    nb = L[qv[0], qv[1], kz]
    out["a_nb_label"] = "none(0)" if nb == 0 else "other root"
    dadj = [nearest_nonhost(k)[1] for k in range(Fh.shape[2]) if k != kz]
    shift = float(np.nanmax(np.abs(np.array(dadj) - dQ))) if len(dadj) else np.nan
    out.update(a_r_nm=r_m, a_dQ_nm=dQ, a_edge_gap_nm=dQ - vx / 2 - r_m, a_shift_nm=shift, a_oblique=bool(shift >= r_m),
               a_nsec_adj=len(dadj))
    if ds_ != "banc":            # FAFB: FlyWire-frame EM reads blank on O2; EM gap test not available
        return dict(out, a_ok=True, a_note="no EM (FAFB)", a_gap_ratio=np.nan)
    em4 = em4_vol()
    cxg, cyg = x0 * vx + C[0], y0 * vy + C[1]
    px, py = int(round(cxg / 4)), int(round(cyg / 4))
    E = np.asarray(em4[px - F4:px + F4, py - F4:py + F4, zi].read().result()).squeeze().astype(float)
    ex0, ey0 = (px - F4) * 4.0, (py - F4) * 4.0
    u = (Q - C) / max(np.linalg.norm(Q - C), 1e-6); v = np.array([-u[1], u[0]])
    t = np.arange(0, dQ + 60, 1.0)
    prof = np.zeros_like(t)
    for w in (-8, -4, 0, 4, 8):
        gx = cxg + t * u[0] + w * v[0]; gy = cyg + t * u[1] + w * v[1]
        prof += _bilinear(E, (gx - ex0) / 4 - 0.5, (gy - ey0) / 4 - 0.5)
    prof /= 5
    up = lambda a: np.repeat(np.repeat(a, 4, 0), 4, 1)
    ox, oy = int(round((ex0 - x0 * vx) / 4)), int(round((ey0 - y0 * vy) / 4))
    Fh4 = up(F2)[ox:ox + 2 * F4, oy:oy + 2 * F4]
    anyd = up(I[:, :, kz] != 0)[ox:ox + 2 * F4, oy:oy + 2 * F4]
    if Fh4.shape != E.shape:
        return dict(out, a_ok=False, a_note="crop shape mismatch")
    inner = ndi.binary_erosion(Fh4, iterations=10) & ~ndi.binary_dilation(anyd, iterations=10)
    cyto = float(np.median(E[inner])) if inner.sum() > 50 else np.nan
    def tmin(lo, hi):
        m = (t >= lo) & (t <= hi)
        if not m.any():
            return np.nan, np.nan
        j = np.argmin(np.where(m, prof, np.inf)); return float(t[j]), float(prof[j])
    t_d, i_d = tmin(r_m - 16, r_m + 12)
    t_p, i_p = tmin(max(dQ - 24, (t_d if np.isfinite(t_d) else 0) + 4), dQ + 28)
    if np.isfinite(t_d) and np.isfinite(t_p) and t_p > t_d + 2:
        seg = (t > t_d) & (t < t_p); peak = float(prof[seg].max()) if seg.any() else max(i_d, i_p)
    else:
        peak = max(i_d, i_p) if np.isfinite(i_p) else np.nan
    base = min(i_d, i_p) if np.isfinite(i_p) else np.nan
    gr = (peak - base) / (cyto - base) if (np.isfinite(cyto) and np.isfinite(base) and cyto > base) else np.nan
    out.update(a_ok=True, a_t_dcv=t_d, a_t_pm=t_p, a_sep_nm=(t_p - t_d) if np.isfinite(t_p) and np.isfinite(t_d) else np.nan,
               a_peak=peak, a_base=base, a_cyto=cyto, a_gap_ratio=gr, a_n_cyto_px=int(inner.sum()))
    if want_profile:
        return out, prof, E
    return out


def probe2(ds_, key_csv, out):
    K = pd.read_csv(key_csv)
    rows, profs, ems = [], {}, {}
    for _, d in K.iterrows():
        try:
            r = appose_one(ds_, int(d.group_id), int(d.root), float(d.x), float(d.y), float(d.z), want_profile=True)
            if isinstance(r, tuple):
                r, pr, E = r; profs[f"t{int(d.tile)}"] = pr; ems[f"t{int(d.tile)}"] = E.astype(np.uint8)
        except Exception as e:  # noqa: BLE001
            print(f"WARNING probe2 tile {d.tile}: {e!r}", flush=True); r = dict(a_ok=False, a_note=repr(e)[:120])
        rows.append(dict(tile=int(d.tile), group_id=int(d.group_id), **r))
    R = pd.DataFrame(rows)
    tag = os.path.splitext(os.path.basename(key_csv))[0]
    R.to_csv(os.path.join(out, f"dmc_probe2_{tag}.csv"), index=False)
    np.savez_compressed(os.path.join(out, f"dmc_probe2_{tag}_profiles.npz"), **profs)
    np.savez_compressed(os.path.join(out, f"dmc_probe2_{tag}_em4.npz"), **ems)
    print(R.describe().T.to_string(), flush=True)


def _appose_part(args):
    # IDs travel as int64 arrays, NEVER through iterrows: on an all-numeric frame iterrows upcasts each row to float64 and an
    # 18-digit root id loses its last digits, and then no detection matches its host
    ds_, S = args
    rows = []
    for gid, root, x, y, z in zip(S.group_id.to_numpy(np.int64), S.root.to_numpy(np.int64), S.x.to_numpy(float),
                                  S.y.to_numpy(float), S.z.to_numpy(float)):
        try:
            o = appose_one(ds_, int(gid), int(root), x, y, z)
        except Exception as e:  # noqa: BLE001
            print(f"WARNING appose {root} {gid}: {e!r}", flush=True); o = dict(a_ok=False, a_note=repr(e)[:80])
        rows.append(dict(group_id=int(gid), root=int(root), **o))
    R = pd.DataFrame(rows)
    R["group_id"] = R.group_id.astype(np.int64); R["root"] = R.root.astype(np.int64)
    return R


def apposerun(ds_, samples, out, nproc, part=None, nparts=None):
    """part k of nparts (optional): neurons are dealt round-robin by sorted root id, so the parts are disjoint and cover all
    neurons; each part writes dmc_appose_<ds>_partKK.parquet (merge locally)"""
    from multiprocessing import Pool
    t0 = time.time()
    S = pd.read_parquet(samples, columns=["group_id", "root", "x", "y", "z"])
    S["root"] = S.root.astype(np.int64); S["group_id"] = S.group_id.astype(np.int64)
    S = S.sort_values(["root", "z", "y", "x"])
    if nparts:
        u = np.sort(S.root.unique()); keep = u[part::nparts]
        S = S[S.root.isin(keep)]
        print(f"part {part}/{nparts}: {len(keep):,} of {len(u):,} neurons", flush=True)
    print(f"apposerun {ds_}: {len(S):,} samples", flush=True)
    parts = [g for _, g in S.groupby("root")]
    res = []
    with Pool(nproc) as pool:
        for i, r in enumerate(pool.imap_unordered(_appose_part, [(ds_, g) for g in parts], chunksize=4)):
            res.append(r)
            if i % 500 == 0:
                print(f"  {i+1}/{len(parts)} neurons ({time.time()-t0:.0f}s)", flush=True)
    R = pd.concat(res)
    mh = float(R.a_mask_host.median()) if "a_mask_host" in R else np.nan
    print(f"median share of mask pixels on the host: {mh:.3f}", flush=True)
    if not mh > 0.5:
        raise SystemExit("STOP: masks do not sit on their host segment -- id or frame bug")
    sfx = f"_part{part:02d}" if nparts else ""
    R.to_parquet(os.path.join(out, f"dmc_appose_{ds_}{sfx}.parquet"), index=False)
    print("a_ok:", R.a_ok.value_counts(dropna=False).to_dict(), f"({time.time()-t0:.0f}s)", flush=True)


def empool2(ds_, samples, apq, oldkey, out, tau, ext_col, ext_thr, seed=20261113):
    """after the frozen rule: fresh blind sheet (40 called-apposed + 40 not; oblique excluded from both) and the gallery pool
    (per compartment an ordered random draw of 40 among called-apposed). 8-nm EM for the sheet, 4-nm EM + host + mask for the gallery."""
    import tensorstore as ts
    c = CFG[ds_]
    S = pd.read_parquet(samples).merge(pd.read_parquet(apq), on=["group_id", "root"], how="inner")
    old = set(pd.read_csv(oldkey).group_id.astype(np.int64))
    ok = S[((S.seg_centre == S.root) | (S.disc_host_frac >= 0.5)) & (S.a_ok == True) & (S.a_oblique == False)  # noqa: E712
           & S.a_gap_ratio.notna() & ~S.group_id.astype(np.int64).isin(old)]
    call = (ok.a_gap_ratio < tau) & (ok[ext_col] >= ext_thr)
    rng = np.random.default_rng(seed)
    yes, no = ok[call], ok[~call]
    sheet = pd.concat([yes.iloc[rng.choice(len(yes), 40, replace=False)].assign(call="apposed"),
                       no.iloc[rng.choice(len(no), 40, replace=False)].assign(call="not_apposed")])
    sheet = sheet.iloc[rng.permutation(len(sheet))].assign(pool="S", tile=np.arange(101, 181))
    gal = []
    for cp in ["soma", "pn", "linker", "dendrite", "axon"]:
        g = yes[(yes.comp == cp) & ~yes.group_id.isin(sheet.group_id)]
        g = g.iloc[rng.permutation(len(g))[:40]]
        gal.append(g.assign(pool="G", draw=np.arange(1, len(g) + 1)))
    P = pd.concat([sheet] + gal).reset_index(drop=True)
    em8 = ts.open({"driver": "neuroglancer_precomputed", "kvstore": {"driver": "file", "path": c["em"]}}, read=True).result()
    em4 = em4_vol()
    E8, E4, H4, M4 = [], [], [], []
    for _, d in P.iterrows():
        zi = int(round(d.z / c["vox"][2]))
        if d.pool == "S":
            px, py = int(round((d.x + 8) / 8)), int(round((d.y + 8) / 8))
            E8.append(np.asarray(em8[px - 50:px + 50, py - 50:py + 50, zi].read().result()).squeeze().astype(np.uint8))
            px, py = int(round((d.x + 8) / 4)), int(round((d.y + 8) / 4))
            E4.append(np.asarray(em4[px - 100:px + 100, py - 100:py + 100, zi].read().result()).squeeze().astype(np.uint8))
            H4.append(np.zeros((200, 200), np.uint8)); M4.append(np.zeros((200, 200), np.uint8))
        else:
            px, py = int(round((d.x + 8) / 4)), int(round((d.y + 8) / 4))
            E4.append(np.asarray(em4[px - 100:px + 100, py - 100:py + 100, zi].read().result()).squeeze().astype(np.uint8))
            sx, sy = (px - 100) // 4, (py - 100) // 4
            L = np.asarray(seg_vol(ds_)[sx:sx + 51, sy:sy + 51, zi].read().result()).squeeze()
            I = np.asarray(inst_vol(ds_)[sx:sx + 51, sy:sy + 51, zi].read().result()).squeeze()
            up = lambda a: np.repeat(np.repeat(a, 4, 0), 4, 1)[(px - 100) - sx * 4:(px - 100) - sx * 4 + 200,
                                                                (py - 100) - sy * 4:(py - 100) - sy * 4 + 200]
            H4.append(up((L == np.uint64(d.root)).astype(np.uint8))); M4.append(up((I == I.dtype.type(int(d.group_id))).astype(np.uint8)))
    np.savez_compressed(os.path.join(out, f"dmc_empool2_{ds_}.npz"), em8=np.stack(E8), em4=np.stack(E4), host4=np.stack(H4), mask4=np.stack(M4))
    P.to_csv(os.path.join(out, f"dmc_empool2_key_{ds_}.csv"), index=False)
    print("empool2:", P.pool.value_counts().to_dict(), "called-apposed in eligible:", int(call.sum()), "of", len(ok), flush=True)


def apposepoints(ds_, pcsv, out, near_nm=300.0):
    """positive controls: every own NP-DCV within near_nm (3D) of each annotated point (site, kind, root, x, y, z in nm)"""
    p = pd.read_csv(pcsv, dtype={"root": str})
    D = load_det(ds_, p.root.astype(np.int64).unique())
    rows = []
    for _, d in p.iterrows():
        q = D[D.root == int(d.root)]
        dist = np.sqrt((q.x - d.x) ** 2 + (q.y - d.y) ** 2 + (q.z - d.z) ** 2)
        for _, e in q[dist <= near_nm].assign(dist=dist[dist <= near_nm]).iterrows():
            try:
                o = appose_one(ds_, int(e.group_id), int(d.root), e.x, e.y, e.z)
            except Exception as ex:  # noqa: BLE001
                o = dict(a_ok=False, a_note=repr(ex)[:80])
            rows.append({**d.to_dict(), "group_id": e.group_id, "dist_nm": e.dist, **o})
    R = pd.DataFrame(rows); R.to_csv(out, index=False)
    print(f"{len(R)} NP-DCVs near {p.shape[0]} points", flush=True)


def maskpoints(ds_, ctrl_csv, out):
    """mask contact for the positive-control detections (the omega-site rows of dmc_omega_control_<ds>.csv with a group_id)"""
    C = pd.read_csv(ctrl_csv, dtype={"root": str})
    C = C[C.what == "np_dcv"]
    D = load_det(ds_, C.root.astype(np.int64).unique())
    D = D[D.group_id.isin(C.group_id.astype(np.int64))]
    rows = []
    for _, d in D.iterrows():
        rows.append(dict(group_id=d.group_id, root=d.root, **mask_contact(ds_, int(d.group_id), int(d.root), d.x, d.y, d.z)))
    R = C.merge(pd.DataFrame(rows), on="group_id", how="left", suffixes=("", "_m"))
    R.to_csv(out, index=False)
    print(R[["site", "dist_nm", "g2_p8", "m_how", "m_n", "m_contact", "m_perim", "m_arc", "m_contact_sum"]].to_string(), flush=True)

# ------------------------------------------------------------------------------------------------------------ per neuron
def pn_s_lookup(ds_, root, D):
    """arc length s (um) of the neuron's NP-DCVs on the primary neurite from the PN measure (trunk_dcv_<ds>.parquet)"""
    T = _TRUNK.get("t")
    if T is None:
        return None
    t = T[T.id == root]
    if not len(t):
        return None
    tr = cKDTree(t[["x", "y", "z"]].to_numpy(float))
    d, j = tr.query(D[["x", "y", "z"]].to_numpy(float))
    s = t.s_um.to_numpy()[j]
    s[d > 50] = np.nan
    return s


_TRUNK = {}


def neuron(args):
    ds_, k, root, D, P, PK, M = args
    t0 = time.time()
    c = CFG[ds_]
    rec = dict(root=root, n_np=len(D), status="ok")
    path = c["swc"].format(root)
    try:
        lab, xyz, rad, par = read_swc(path)
        rt, geo, nroots = geodesic_from_root(xyz, par)
        rec["swc_roots"] = nroots
    except Exception as e:  # noqa: BLE001
        rec["status"] = f"swc_error:{type(e).__name__}"
        print(f"WARNING neuron {root}: SWC {path} unreadable ({e!r}); neuron skipped", flush=True)
        return rec, None
    X = D[["x", "y", "z"]].to_numpy(float)
    dn, nn = cKDTree(xyz).query(X)
    soma = (geo[nn] <= SOMA_GEO) | (np.linalg.norm(X - xyz[rt], axis=1) <= SOMA_EUC)
    split = np.isin(lab, [2, 3]).any()
    comp = np.array([LABS.get(int(l), "undet") for l in lab[nn]], dtype=object)
    if not split:
        comp[:] = "undet"
    comp[soma] = "soma"
    d_pre = cKDTree(P).query(X)[0] if len(P) else np.full(len(X), np.inf)
    n1 = cKDTree(X).query_ball_point(X, r=1000.0, return_length=True) - 1
    D = D.assign(comp=comp, r_node=rad[nn], d_node=dn, d_pre=d_pre, n1=n1, near=d_pre <= NEAR_NM)
    rng = np.random.default_rng(SEED + k)
    picks, strata = [], []
    for (cp, ne), g in D.groupby(["comp", "near"]):
        m = min(N_PER, len(g))
        strata.append(dict(root=root, comp=cp, near=bool(ne), n=len(g), n_s=m))
        picks.append(g.iloc[rng.choice(len(g), m, replace=False)])
    S = pd.concat(picks)
    st = pd.DataFrame(strata)
    S = S.merge(st[["comp", "near", "n", "n_s"]], on=["comp", "near"], how="left")
    S["w"] = S.n / S.n_s
    S = S.drop(columns=["n", "n_s"])
    if PK is not None:
        s = pn_s_lookup(ds_, root, S)
        if s is not None:
            pk = PK[PK.id == root]
            inpk = np.array([bool(((pk.lo_um <= v) & (v <= pk.hi_um)).any()) if np.isfinite(v) else np.nan for v in s], dtype=object)
            S["pn_s"] = s
            S["pn_packet"] = np.where(S.comp.to_numpy() == "pn", inpk, None)
    if M is not None and len(M):
        tm = cKDTree(M)
        XS = S[["x", "y", "z"]].to_numpy(float)
        S["d_mito"] = tm.query(XS)[0]
        S["n_mito_05"] = tm.query_ball_point(XS, r=500.0, return_length=True)
        S["n_mito_1"] = tm.query_ball_point(XS, r=1000.0, return_length=True)
    else:
        S["d_mito"] = np.inf; S["n_mito_05"] = 0; S["n_mito_1"] = 0
    rec["n_mito"] = 0 if M is None else len(M)
    S = S.sort_values(["z", "y", "x"])
    rows = []
    for _, d in S.iterrows():
        r_nm = 8.0 * np.sqrt(max(d.area, 0) / np.pi)
        try:
            o = contact_one(ds_, root, d.x, d.y, d.z, r_nm)
        except Exception as e:  # noqa: BLE001
            print(f"WARNING {root} group {d.group_id}: seg read failed ({e!r}); row kept with NaN gaps", flush=True)
            o = dict(seg_centre=-1)
        o.update(r_nm=r_nm)
        if os.environ.get("DMC_MASK", "1") == "1" and CFG[ds_].get("inst"):
            try:
                o.update(mask_contact(ds_, int(d.group_id), root, d.x, d.y, d.z))
            except Exception as e:  # noqa: BLE001
                print(f"WARNING {root} group {d.group_id}: mask read failed ({e!r})", flush=True)
                o.update(m_how="error")
        rows.append(o)
    S = pd.concat([S.reset_index(drop=True), pd.DataFrame(rows)], axis=1)
    rec.update(n_sampled=len(S), secs=time.time() - t0, split=bool(split))
    return rec, (S, pd.DataFrame(strata))


def run(ds_, cohort, out, nproc, max_n=None, pk_csv=None):
    from multiprocessing import Pool
    os.makedirs(out, exist_ok=True)
    co = pd.read_csv(cohort, dtype={"id": str})
    co = co[co.dataset == ds_]
    roots = co.id.astype(np.int64).to_numpy()
    if max_n:
        roots = np.random.default_rng(SEED).choice(roots, int(max_n), replace=False)
    t0 = time.time()
    D = load_det(ds_, roots)
    print(f"{ds_}: {len(D):,} NP-DCVs on {D.root.nunique():,} of {len(roots):,} cohort roots ({time.time()-t0:.0f}s)", flush=True)
    P = load_pre(ds_, roots)
    print(f"{ds_}: {len(P):,} presynapse rows ({time.time()-t0:.0f}s)", flush=True)
    PK = None
    if pk_csv:
        PK = pd.read_csv(pk_csv, dtype={"id": str})
        PK["id"] = PK.id.astype(np.int64)
        tf = glob.glob(os.path.join(CFG[ds_]["trunk"], "**", f"trunk_dcv_{ds_}.parquet"), recursive=True)
        tf = [f for f in tf if "_pn" in f or "pn" in os.path.dirname(f)] or tf
        if tf:
            T = pd.read_parquet(tf[0])
            print(f"PN measure table {tf[0]}: {len(T):,} rows, columns {list(T.columns)[:12]}", flush=True)
            T["id"] = T.id.astype(np.int64)
            _TRUNK["t"] = T[T.id.isin(roots)][["id", "s_um", "x", "y", "z"]]
        else:
            print("WARNING: no trunk_dcv_<ds>.parquet found under", CFG[ds_]["trunk"], "-> pn_packet left NA", flush=True)
    try:
        Mi = load_mito(ds_, roots)
    except Exception as e:  # noqa: BLE001
        print(f"WARNING: mitochondria not loaded ({e!r}); d_mito = inf for every sample", flush=True)
        Mi = pd.DataFrame(columns=["root", "x", "y", "z"])
    gM = dict(tuple(Mi.groupby("root")))
    gD = dict(tuple(D.groupby("root")))
    gP = dict(tuple(P.groupby("root")))
    jobs = [(ds_, k, int(r), gD[r], gP[r][["x", "y", "z"]].to_numpy(float) if r in gP else np.zeros((0, 3)), PK,
             gM[r][["x", "y", "z"]].to_numpy(float) if r in gM else None)
            for k, r in enumerate(sorted(gD))]
    del D, P
    recs, S, ST = [], [], []
    with Pool(nproc) as pool:
        for i, (rec, res) in enumerate(pool.imap_unordered(neuron, jobs, chunksize=1)):
            recs.append(rec)
            if res is not None:
                S.append(res[0]); ST.append(res[1])
            if i % 200 == 0:
                print(f"  {i+1}/{len(jobs)} neurons ({time.time()-t0:.0f}s)", flush=True)
    pd.DataFrame(recs).to_csv(os.path.join(out, f"dmc_neurons_{ds_}.csv.gz"), index=False)
    S = pd.concat(S)
    S.to_parquet(os.path.join(out, f"dmc_samples_{ds_}.parquet"), index=False)
    pd.concat(ST).to_csv(os.path.join(out, f"dmc_strata_{ds_}.csv.gz"), index=False)
    print(f"done: {len(S):,} sampled NP-DCVs, {len(recs):,} neurons ({time.time()-t0:.0f}s)", flush=True)


# ------------------------------------------------------------------------------------------------------------ top-up sample
# At least 100 per neuron, evenly across compartments. Keeps every NP-DCV already sampled
# (no re-scoring) and draws NEW ones, uniformly at random within compartment among not-yet-sampled NP-DCVs, so that each
# neuron reaches TOPUP_TARGET scored (non-oblique, measured) NP-DCVs split evenly over its compartments (soma, pn, linker,
# dendrite, axon; soma + undet for a neuron with no split). A compartment that cannot reach its share gives the remainder to
# the neuron's other compartments (water-filling on expected yield). Within a compartment x near cell the union of the old
# draw (simple random, <= N_PER) and the new draw (uniform over the cell's remaining NP-DCVs) is a simple random sample of the
# cell, so the design weight is N_cell / n_cell(union): computed locally at merge.
TOPUP_SEED = 20261119
TOPUP_TARGET = int(os.environ.get("DMC_TOPUP_TARGET", "100"))
# the SUB-PIXEL whole-cell exports; a file, a folder of parts or _partNN parts
PINNED = {ds_: os.path.join(D1, "pinned_exports_v2_20261027", cds.WHOLE_CELL_EXPORT[ds_]) for ds_ in ("banc", "fafb")}


def topup_allocate(N, drawn, scored, ybar, target=TOPUP_TARGET, safety=1.10, a=10.0):
    """new draws per compartment of one neuron (arrays over its eligible compartments). y = per-compartment scored yield
    shrunk to the dataset compartment mean (a pseudo-draws); equal scored goal per compartment, water-filled."""
    N, drawn, scored, ybar = (np.asarray(v, float) for v in (N, drawn, scored, ybar))
    y = (scored + a * ybar) / (drawn + a)
    cap = scored + (N - drawn) * y
    goal = np.zeros(len(N)); free = np.ones(len(N), bool); left = float(target)
    while free.any():
        t = left / free.sum()
        lim = free & (cap <= t)
        if not lim.any():
            goal[free] = t
            break
        goal[lim] = cap[lim]; left -= cap[lim].sum(); free &= ~lim
    need = np.maximum(goal - scored, 0)
    return np.minimum(N - drawn, np.ceil(need / np.maximum(y, 0.05) * safety)).astype(int)


def load_all_det(ds_, roots):
    """ALL whole-cell detections (sub-pixel export, before the NP carve-out), one row per DCV -- for soma capture
    (host-root detections in the SWC-rule soma / soma volume / soma-table density)."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.dataset as pds
    d = pds.dataset(cds.export_files(PINNED[ds_]))
    names = d.schema.names
    rc = next(c for c in ("root_id", "root_783", "pt_root_id", "root") if c in names)
    xyz = next(t for t in (("global_x_nm", "global_y_nm", "global_z_nm"), ("x", "y", "z")) if all(c in names for c in t))
    rep = cds.rep_column(names, PINNED[ds_])   # is_rep_subpixel
    rt = d.schema.field(rc).type
    vals = pa.array([str(r) for r in sorted(roots)]) if pa.types.is_string(rt) else \
        pa.array(np.asarray(sorted(roots), dtype=np.uint64)).cast(rt)
    flt = pc.field(rc).isin(vals)
    if rep:
        flt = flt & (pc.field(rep) == True)  # noqa: E712
    t = d.to_table(columns=[rc, *xyz], filter=flt).to_pandas()
    t.columns = ["root", "x", "y", "z"]
    t["root"] = t.root.astype(np.int64)
    print(ds_, "pinned export", PINNED[ds_], "root", rc, "xyz", xyz, "rep", rep, f"{len(t):,} rows", flush=True)
    return t


def neuron_topup(args):
    ds_, k, root, D, P, PK, M, A, prior, ybar, pass_id = args
    t0 = time.time()
    rec = dict(root=root, n_np=len(D), status="ok", pass_id=pass_id)
    try:
        lab, xyz, rad, par = read_swc(CFG[ds_]["swc"].format(root))
        rt, geo, nroots = geodesic_from_root(xyz, par)
    except Exception as e:  # noqa: BLE001
        rec["status"] = f"swc_error:{type(e).__name__}"
        print(f"WARNING neuron {root}: SWC unreadable ({e!r}); neuron skipped", flush=True)
        return rec, None
    T = cKDTree(xyz)
    X = D[["x", "y", "z"]].to_numpy(float)
    dn, nn = T.query(X)
    soma = (geo[nn] <= SOMA_GEO) | (np.linalg.norm(X - xyz[rt], axis=1) <= SOMA_EUC)
    split = bool(np.isin(lab, [2, 3]).any())
    comp = np.array([LABS.get(int(l), "undet") for l in lab[nn]], dtype=object)
    if not split:
        comp[:] = "undet"
    comp[soma] = "soma"
    d_pre = cKDTree(P).query(X)[0] if len(P) else np.full(len(X), np.inf)
    n1 = cKDTree(X).query_ball_point(X, r=1000.0, return_length=True) - 1
    D = D.assign(comp=comp, r_node=rad[nn], d_node=dn, d_pre=d_pre, n1=n1, near=d_pre <= NEAR_NM)
    if A is not None and len(A):                                   # soma capture numerator (pass 1 only)
        XA = A[["x", "y", "z"]].to_numpy(float)
        _, na = T.query(XA)
        rec["all_total"] = len(A)
        rec["all_soma"] = int(((geo[na] <= SOMA_GEO) | (np.linalg.norm(XA - xyz[rt], axis=1) <= SOMA_EUC)).sum())
    rec["np_soma"] = int(soma.sum()); rec["split"] = split
    strata = D.groupby(["comp", "near"]).size().rename("n").reset_index().assign(root=root)
    pr = prior if prior is not None else pd.DataFrame(columns=["group_id", "scored"])
    drawn_mask = D.group_id.isin(pr.group_id.to_numpy())
    elig = ["soma", "pn", "linker", "dendrite", "axon"] if split else ["soma", "undet"]
    cs = [cp for cp in elig if (D.comp == cp).any()]
    if not cs:
        rec.update(n_new=0, secs=time.time() - t0)
        return rec, (None, strata)
    Nc = np.array([(D.comp == cp).sum() for cp in cs])
    pg = pr[["group_id", "scored"]].merge(D[["group_id", "comp"]], on="group_id", how="inner")   # this neuron's comp call
    dr = np.array([(pg.comp == cp).sum() for cp in cs]); sc = np.array([pg.scored[pg.comp == cp].sum() for cp in cs])
    new = topup_allocate(Nc, dr, sc, np.array([ybar.get(cp, 0.5) for cp in cs]))
    rng = np.random.default_rng(TOPUP_SEED + 1_000_000 * pass_id + k)
    picks = []
    for cp, m in zip(cs, new):
        if m <= 0:
            continue
        pool = D[(D.comp == cp) & ~drawn_mask]
        picks.append(pool.iloc[rng.choice(len(pool), min(int(m), len(pool)), replace=False)])
    rec.update({f"new_{cp}": int(m) for cp, m in zip(cs, new)})
    rec.update({f"prior_scored_{cp}": int(s) for cp, s in zip(cs, sc)})
    if not picks:
        rec.update(n_new=0, secs=time.time() - t0)
        return rec, (None, strata)
    S = pd.concat(picks)
    if PK is not None:
        s = pn_s_lookup(ds_, root, S)
        if s is not None:
            pk = PK[PK.id == root]
            inpk = np.array([bool(((pk.lo_um <= v) & (v <= pk.hi_um)).any()) if np.isfinite(v) else np.nan for v in s], dtype=object)
            S["pn_s"] = s
            S["pn_packet"] = np.where(S.comp.to_numpy() == "pn", inpk, None)
    if M is not None and len(M):
        tm = cKDTree(M); XS = S[["x", "y", "z"]].to_numpy(float)
        S["d_mito"] = tm.query(XS)[0]
        S["n_mito_05"] = tm.query_ball_point(XS, r=500.0, return_length=True)
        S["n_mito_1"] = tm.query_ball_point(XS, r=1000.0, return_length=True)
    else:
        S["d_mito"] = np.inf; S["n_mito_05"] = 0; S["n_mito_1"] = 0
    S = S.sort_values(["z", "y", "x"]).reset_index(drop=True)
    rows = []
    # ids travel as int64 arrays, never through iterrows (float64 loses the last digits of an 18-digit id)
    for gid, x, y, z, ar in zip(S.group_id.to_numpy(np.int64), S.x.to_numpy(float), S.y.to_numpy(float), S.z.to_numpy(float),
                                S.area.to_numpy(float)):
        r_nm = 8.0 * np.sqrt(max(ar, 0) / np.pi)
        try:
            o = contact_one(ds_, root, x, y, z, r_nm)
        except Exception as e:  # noqa: BLE001
            print(f"WARNING {root} group {gid}: seg read failed ({e!r}); row kept with NaN gaps", flush=True)
            o = dict(seg_centre=-1)
        o.update(r_nm=r_nm)
        try:
            o.update(appose_one(ds_, int(gid), int(root), x, y, z))
        except Exception as e:  # noqa: BLE001
            print(f"WARNING appose {root} {gid}: {e!r}", flush=True)
            o.update(a_ok=False, a_note=repr(e)[:80])
        rows.append(o)
    S = pd.concat([S, pd.DataFrame(rows)], axis=1)
    S["pass_id"] = pass_id
    rec.update(n_new=len(S), secs=time.time() - t0)
    return rec, (S, strata)


def topup(ds_, cohort, prior_pq, out, nproc, part, nparts, pass_id, pk_csv=None):
    """prior_pq: every NP-DCV sampled so far (group_id, root, scored); scored = ok & own/other host & not oblique (& gap
    measured in BANC). Writes out/dmc_topup_<ds>_p<pass>_part<k>.parquet (new samples, appose columns included),
    _strata_ (root x comp x near NP-DCV counts) and _neurons_ (per-neuron record incl. soma-capture numerator)."""
    from multiprocessing import Pool
    os.makedirs(out, exist_ok=True)
    t0 = time.time()
    co = pd.read_csv(cohort, dtype={"id": str})
    allr = np.sort(co[co.dataset == ds_].id.astype(np.int64).unique())
    idx = {int(r): i for i, r in enumerate(allr)}               # seed index = position in the sorted cohort (stable over parts)
    roots = allr[part::nparts]
    PR = pd.read_parquet(prior_pq)
    PR["root"] = PR.root.astype(np.int64); PR["group_id"] = PR.group_id.astype(np.int64)
    if "comp" in PR and "scored" in PR:
        g = PR.groupby("comp").scored.agg(["sum", "size"])
        ybar = (g["sum"] / g["size"]).to_dict()
    else:
        ybar = {}
    print(f"topup {ds_} pass {pass_id} part {part}/{nparts}: {len(roots):,} of {len(allr):,} neurons; prior {len(PR):,} rows; "
          f"ybar {ybar}", flush=True)
    D = load_det(ds_, roots)
    P = load_pre(ds_, roots)
    A = load_all_det(ds_, roots) if pass_id == 1 else pd.DataFrame(columns=["root", "x", "y", "z"])
    PK = None
    if pk_csv:
        PK = pd.read_csv(pk_csv, dtype={"id": str}); PK["id"] = PK.id.astype(np.int64)
        tf = glob.glob(os.path.join(CFG[ds_]["trunk"], "**", f"trunk_dcv_{ds_}.parquet"), recursive=True)
        tf = [f for f in tf if "_pn" in f or "pn" in os.path.dirname(f)] or tf
        if tf:
            Tt = pd.read_parquet(tf[0]); Tt["id"] = Tt.id.astype(np.int64)
            _TRUNK["t"] = Tt[Tt.id.isin(roots)][["id", "s_um", "x", "y", "z"]]
        else:
            print("WARNING: no trunk_dcv table -> pn_packet left NA", flush=True)
    try:
        Mi = load_mito(ds_, roots)
    except Exception as e:  # noqa: BLE001
        print(f"WARNING: mitochondria not loaded ({e!r}); d_mito = inf for every new sample", flush=True)
        Mi = pd.DataFrame(columns=["root", "x", "y", "z"])
    print(f"loaded: {len(D):,} NP-DCVs, {len(P):,} presynapses, {len(A):,} all detections, {len(Mi):,} mito ({time.time()-t0:.0f}s)",
          flush=True)
    gM, gD, gP, gA = (dict(tuple(x.groupby("root"))) for x in (Mi, D, P, A))
    gR = dict(tuple(PR.groupby("root")))
    jobs = [(ds_, idx[int(r)], int(r), gD[r], gP[r][["x", "y", "z"]].to_numpy(float) if r in gP else np.zeros((0, 3)), PK,
             gM[r][["x", "y", "z"]].to_numpy(float) if r in gM else None, gA.get(r), gR.get(r), ybar, pass_id)
            for r in sorted(gD)]
    del D, P, A
    recs, S, ST = [], [], []
    with Pool(nproc) as pool:
        for i, (rec, res) in enumerate(pool.imap_unordered(neuron_topup, jobs, chunksize=1)):
            recs.append(rec)
            if res is not None:
                if res[0] is not None:
                    S.append(res[0])
                ST.append(res[1])
            if i % 100 == 0:
                print(f"  {i+1}/{len(jobs)} neurons, {sum(len(s) for s in S):,} new ({time.time()-t0:.0f}s)", flush=True)
    tag = f"{ds_}_p{pass_id}_part{part:02d}"
    pd.DataFrame(recs).to_csv(os.path.join(out, f"dmc_topup_neurons_{tag}.csv.gz"), index=False)
    pd.concat(ST).to_csv(os.path.join(out, f"dmc_topup_strata_{tag}.csv.gz"), index=False)
    R = pd.concat(S) if S else pd.DataFrame()
    if len(R):
        R["group_id"] = R.group_id.astype(np.int64); R["root"] = R.root.astype(np.int64)
        mh = float(R.a_mask_host.median()) if "a_mask_host" in R else np.nan
        print(f"median share of mask pixels on the host: {mh:.3f}", flush=True)
        if not mh > 0.5:
            raise SystemExit("STOP: masks do not sit on their host segment -- id or frame bug")
    R.to_parquet(os.path.join(out, f"dmc_topup_{tag}.parquet"), index=False)
    print(f"done: {len(R):,} new NP-DCVs on {len(recs):,} neurons ({time.time()-t0:.0f}s)", flush=True)


# ------------------------------------------------------------------------------------------------------------ EM sheet
def emsheet(ds_, out, n_each):
    import tensorstore as ts
    c = CFG[ds_]
    S = pd.read_parquet(os.path.join(out, f"dmc_samples_{ds_}.parquet"))
    ok = S[(S.seg_centre == S.root) | (S.disc_host_frac >= 0.5)].dropna(subset=["g2_p8"])
    rng = np.random.default_rng(SEED)
    a = ok[ok.g2_p8 <= 16]; b = ok[ok.g2_p8 > 16]
    pick = pd.concat([a.iloc[rng.choice(len(a), n_each, replace=False)].assign(call="adjacent"),
                      b.iloc[rng.choice(len(b), n_each, replace=False)].assign(call="not_adjacent")])
    pick = pick.iloc[rng.permutation(len(pick))].reset_index(drop=True)
    pick["tile"] = np.arange(1, len(pick) + 1)
    em = ts.open({"driver": "neuroglancer_precomputed", "kvstore": {"driver": "file", "path": c["em"]}}, read=True).result()
    F = 50                                  # half field, 8-nm px (0.8 um field)
    crops, segs = [], []
    for _, d in pick.iterrows():
        px, py = int(round((d.x + OFFS["p8"]) / 8)), int(round((d.y + OFFS["p8"]) / 8))
        zi = int(round(d.z / c["vox"][2]))
        e = np.asarray(em[px - F:px + F, py - F:py + F, zi].read().result()).squeeze()
        crops.append(e.astype(np.uint8))
        L = np.asarray(seg_vol(ds_)[px // 2 - F // 2:px // 2 + F // 2, py // 2 - F // 2:py // 2 + F // 2, zi].read().result()).squeeze()
        segs.append((L == np.uint64(d.root)).astype(np.uint8))
    np.savez_compressed(os.path.join(out, f"dmc_emsheet_{ds_}.npz"), em=np.stack(crops), host=np.stack(segs))
    pick.to_csv(os.path.join(out, f"dmc_emsheet_key_{ds_}.csv"), index=False)
    print(f"emsheet: {len(pick)} tiles", flush=True)


def gallery(ds_, out, n_per):
    """Supplementary EM gallery candidates (>= 9 membrane-adjacent exemplars per compartment). Per compartment
    (soma, pn, linker, dendrite, axon) a random ORDERED draw (seed SEED) of n_per QC-passing membrane-adjacent samples; each is
    cut from the 4-nm EM (native; EM-4nm) at its section, 0.8 um field, with the host segment (16 nm) for the outline. The
    tiles are scored in draw order and the first 9 that pass are kept; the rest are the replacement queue."""
    import tensorstore as ts
    c = CFG[ds_]
    S = pd.read_parquet(os.path.join(out, f"dmc_samples_{ds_}.parquet"))
    ok = S[((S.seg_centre == S.root) | (S.disc_host_frac >= 0.5)) & (S.g2_p8 <= 16)]
    rng = np.random.default_rng(SEED + 1)
    pick = []
    for cp in ["soma", "pn", "linker", "dendrite", "axon"]:
        g = ok[ok.comp == cp]
        g = g.iloc[rng.permutation(len(g))[:n_per]].assign(draw=np.arange(1, min(n_per, len(g)) + 1))
        pick.append(g)
    pick = pd.concat(pick).reset_index(drop=True)
    em4 = ts.open({"driver": "neuroglancer_precomputed",
                   "kvstore": {"driver": "file", "path": os.environ.get("BANC_DATA_ROOT", "/path/to/BANC") + "/EM-4nm"}},
                  read=True).result()
    F = 100                                  # half field, 4-nm px (0.8 um field)
    crops, segs = [], []
    for _, d in pick.iterrows():
        cx, cy = d.x + OFFS["p8"], d.y + OFFS["p8"]
        px, py = int(round(cx / 4)), int(round(cy / 4))
        zi = int(round(d.z / c["vox"][2]))
        crops.append(np.asarray(em4[px - F:px + F, py - F:py + F, zi].read().result()).squeeze().astype(np.uint8))
        sx, sy = (px - F) // 4, (py - F) // 4
        L = np.asarray(seg_vol(ds_)[sx:sx + F // 2 + 1, sy:sy + F // 2 + 1, zi].read().result()).squeeze()
        segs.append(np.repeat(np.repeat((L == np.uint64(d.root)).astype(np.uint8), 4, 0), 4, 1)
                    [(px - F) - sx * 4:(px - F) - sx * 4 + 2 * F, (py - F) - sy * 4:(py - F) - sy * 4 + 2 * F])
    np.savez_compressed(os.path.join(out, f"dmc_gallery_{ds_}.npz"), em=np.stack(crops), host=np.stack(segs))
    pick.to_csv(os.path.join(out, f"dmc_gallery_key_{ds_}.csv"), index=False)
    print(f"gallery: {len(pick)} candidate tiles", pick.groupby("comp").size().to_dict(), flush=True)


def points(ds_, pcsv, out, near_nm=300.0):
    """Positive control. Each point (root, x, y, z nm; a crosshair on an omega profile) gets the gap of the point itself
    (r = 0) and of every NP-DCV of that root whose centroid lies within near_nm (3D) of it."""
    p = pd.read_csv(pcsv, dtype={"root": str})
    D = load_det(ds_, p.root.astype(np.int64).unique())
    rows = []
    for _, d in p.iterrows():
        o = contact_one(ds_, int(d.root), float(d.x), float(d.y), float(d.z), 0.0)
        rows.append({**d.to_dict(), "what": "crosshair", **o})
        q = D[D.root == int(d.root)]
        dist = np.sqrt((q.x - d.x) ** 2 + (q.y - d.y) ** 2 + (q.z - d.z) ** 2)
        for _, e in q[dist <= near_nm].assign(dist=dist[dist <= near_nm]).iterrows():
            r_nm = 8.0 * np.sqrt(max(e.area, 0) / np.pi)
            o = contact_one(ds_, int(d.root), e.x, e.y, e.z, r_nm)
            rows.append({**d.to_dict(), "what": "np_dcv", "group_id": e.group_id, "dist_nm": e.dist, "r_nm": r_nm, **o})
    R = pd.DataFrame(rows)
    R.to_csv(out, index=False)
    print(R.to_string(), flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    if not a:
        raise SystemExit(__doc__)
    if a[0] == "run":
        run(a[1], a[2], a[3], int(a[4]), int(a[5]) if len(a) > 5 and a[5] != "0" else None, a[6] if len(a) > 6 else None)
    elif a[0] == "emsheet":
        emsheet(a[1], a[2], int(a[3]))
    elif a[0] == "maskrun":
        maskrun(a[1], a[2], a[3], int(a[4]))
    elif a[0] == "empool":
        empool(a[1], a[2], a[3], a[4], a[5])
    elif a[0] == "apposepoints":
        apposepoints(a[1], a[2], a[3])
    elif a[0] == "probe2":
        probe2(a[1], a[2], a[3])
    elif a[0] == "topup":
        topup(a[1], a[2], a[3], a[4], int(a[5]), int(a[6]), int(a[7]), int(a[8]), a[9] if len(a) > 9 and a[9] != "-" else None)
    elif a[0] == "apposerun":
        apposerun(a[1], a[2], a[3], int(a[4]), *(int(v) for v in a[5:7]))
    elif a[0] == "empool2":
        empool2(a[1], a[2], a[3], a[4], a[5], float(a[6]), a[7], float(a[8]))
    elif a[0] == "probe":
        probe(a[1], a[2], a[3])
    elif a[0] == "maskpoints":
        maskpoints(a[1], a[2], a[3])
    elif a[0] == "gallery":
        gallery(a[1], a[2], int(a[3]))
    elif a[0] == "points":
        points(a[1], a[2], a[3])
    else:
        raise SystemExit(__doc__)
