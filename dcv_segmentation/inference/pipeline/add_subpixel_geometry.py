"""
add_subpixel_geometry.py
------------------------
Add continuous (sub-pixel) shape metrics to an EXISTING whole-cell enriched export, without
re-running inference or the watershed.

The cell-level run (generate_instance_seg_cell_level.py) wrote two volumes this needs: the 8 nm
probability (config `global_dcvs.path`) and the 16 nm instance labels (`--label-zarr`, ids =
the export's group_id). For each export row (one 2D section of one DCV: group_id, z,
global_x_nm, global_y_nm) this reads both around the section, selects the object by its label,
and measures its outline on the probability with subpixel_geometry.measure, exactly as
enriched_rows now does for new runs. See subpixel_geometry.py for why.

Work is split across --ntasks array tasks by the export's ROW GROUPS, which are z-contiguous
(~20 sections each); inside a row group, rows are processed tile by tile (one z, one 2048 x 2048
8 nm tile), so each chunk of both volumes is read once.

Output, one parquet shard per row group, in the export's row order: group_id, z, the continuous
SHAPE_COLUMNS and subpixel_ok. build_subpixel_export.py then writes the new export file (the
binary-mask values renamed crop_<name>). With --em, the
appearance columns (subpixel_geometry.appearance: cytoplasm reference, cytoplasm-normalised intensities,
denseness, membrane thickness, edge sharpness, halo, granularity, sparsity, core offset), measured against
the outline; at --em-nm 4 (BANC: the 4 nm EM the prediction was decimated from) also the shape of the EM's
own half-contrast outline as em_<name> and em_subpixel_ok, and the appearance is measured against that
outline (appearance_outline 1), otherwise against the probability outline (2). A row whose label was clipped from the volume (objects straddling a block core
edge are clipped there, never in the table) has subpixel_ok False and NaN shape.

With --seg, the ENCLOSURE vote: the flat segmentation read on the SAME 16 nm window as the
labels, voted over a shell around the object instead of over its own voxels. The interior vote
in generate_instance_seg_cell_level asks "what segment do this vesicle's voxels sit on", and a
vesicle whose lumen the segmentation carved out as its own object answers with its own fragment
id, at purity ~1.0 -- so purity cannot see the failure, and build_cell_dcv_master then drops the
object as an unproofread fragment. Measured on BANC IPC 720575941484353277: 74.9% of its 36,703
soma DCVs carry a root that is not the neuron's, over 19,078 distinct ids of which 16,111 carry
exactly one DCV, while only 5.3% are flagged low_purity. The soma is rescued geometrically by
assign_dcvs_to_somata; the arbour has no such fallback. Asking what SURROUNDS the vesicle instead
recovers 62% of the cases the interior vote loses (150 soma DCVs with a known answer).

  THE EXPORT MUST CARRY THE UNATTRIBUTED ROWS or there is nothing to recover: build
  build_cell_dcv_master.py with --keep-unattributed, or run against the raw cell shards.

Columns: encl_root_id, encl_purity, encl_votes, encl_clipped (per SECTION; the object-level vote
is the argmax of encl_votes summed over the group's sections, which build_subpixel_export does).

    python add_subpixel_geometry.py --export banc_888_cell_dcv_v2.parquet \
        --pred  .../banc_dcv_pred_wholecns_v6_10202026.zarr \
        --labels .../banc_cell_dcv_instance_16nm_v6_thr0.8.zarr \
        --threshold 0.8 --out out_dir --task $SLURM_ARRAY_TASK_ID --ntasks 200 [--rows keys.parquet] \
        [--em /n/data3_vast/hms/neurobio/htem/temcagt/datasets/BANC/EM-4nm --em-nm 4]     (FAFB: fafbv14-em-8nm --em-nm 8)
"""
import argparse, os, time
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import ndimage as ndi
import zarr
import subpixel_geometry as SPG

PRED_NM, LABEL_NM, TILE, R8 = 8, 16, 2048, 24     # R8: 8 nm px of context around each section (192 nm)
ERO_ITER = 2                                       # the enriched metrics' core erosion, 8 nm px
BINARY = {"area": "area", "perimeter": "perimeter", "equivalent_diameter_area": "equivalent_diameter_area",
          "major_axis_length": "major_axis_length", "minor_axis_length": "minor_axis_length",
          "eccentricity": "eccentricity", "solidity": "solidity", "core_area": "core_area"}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--export", required=True, help="the enriched parquet (one row per 2D section)")
    p.add_argument("--pred", required=True, help="8 nm probability zarr (x, y, z), uint8")
    p.add_argument("--labels", required=True, help="16 nm instance label zarr (x, y, z), ids = group_id")
    p.add_argument("--threshold", type=float, required=True, help="the run's probability threshold (0-1)")
    p.add_argument("--out", required=True)
    p.add_argument("--task", type=int, default=0)
    p.add_argument("--ntasks", type=int, default=1)
    p.add_argument("--em", default=None, help="EM (neuroglancer precomputed, file system path): adds the appearance columns, "
                   "and at 4 nm also the EM outline's shape as em_<name>")
    p.add_argument("--em-offset", type=int, nargs=3, default=None, metavar=("X", "Y", "Z"),
                   help="the config's highres_em coord_offset, in EM voxels, added to the EM's domain as "
                        "utils.open_tensorstore_vol does (FAFB fafbv14-em-8nm: 8192 0 4); without it the FAFB EM is misread")
    p.add_argument("--em-nm", type=int, choices=(4, 8), default=None, help="the EM scale to read, nm per px (BANC 4, FAFB 8)")
    p.add_argument("--rep-only", action="store_true", help="measure only is_rep rows (KMD's representative section); other rows keep NaN shape, so the shards "
                   "still align with the export. Not for production: build_subpixel_export.py re-picks the representative "
                   "section on the sub-pixel area and needs every section")
    p.add_argument("--seg", default=None, help="flat segmentation (neuroglancer precomputed): adds the "
                   "enclosure vote. Must be the same scale as the labels (16 nm)")
    p.add_argument("--seg-mip", type=int, nargs=3, default=[LABEL_NM, LABEL_NM, 45], metavar=("X","Y","Z"),
                   help="the segmentation scale to read; x and y must equal the label grid (BANC 16 16 45, "
                        "FAFB 16 16 40)")
    p.add_argument("--ring-nm", type=float, default=32.0, help="enclosure shell thickness in nm (default 32, "
                   "i.e. 2 px at 16 nm -- the shell the recovery was validated on)")
    p.add_argument("--rows", default=None, help="optional parquet of (group_id, z) keys to restrict to")
    return p.parse_args()


def main():
    a = parse_args()
    os.makedirs(a.out, exist_ok=True)
    pf = pq.ParquetFile(a.export)
    have = set(pf.schema_arrow.names)
    cols = ["group_id", "z", "global_x_nm", "global_y_nm"] + [c for c in BINARY.values() if c in have] + (["is_rep"] if a.rep_only else [])
    keys = pd.read_parquet(a.rows, columns=["group_id", "z"]) if a.rows else None
    pred = zarr.open(a.pred, mode="r"); lab = zarr.open(a.labels, mode="r")
    lvl = a.threshold * 255.0 if pred.dtype == np.uint8 else a.threshold
    em = None
    if a.em:
        import json, tensorstore as ts
        if a.em_nm is None:
            raise SystemExit("--em needs --em-nm (4 or 8)")
        path = a.em.replace("precomputed://", "").replace("file://", "")
        info = json.load(open(os.path.join(path, "info")))
        idx = [i for i, sc in enumerate(info["scales"]) if sc["resolution"][0] == a.em_nm]
        if not idx:
            raise SystemExit(f"FATAL: {path} has no {a.em_nm} nm scale")
        em = ts.open({"driver": "neuroglancer_precomputed", "kvstore": f"file://{path}", "scale_index": idx[0]}, read=True).result()
        if a.em_offset and any(a.em_offset):
            em = em[ts.d[0, 1, 2].translate_by[list(a.em_offset)]]
    seg = None
    if a.seg:
        from utils import open_tensorstore_vol
        import tensorstore as ts_
        if tuple(a.seg_mip[:2]) != (LABEL_NM, LABEL_NM):
            raise SystemExit(f"--seg-mip xy must be {LABEL_NM} nm, the label grid; got {a.seg_mip}")
        # Z IS NOT COSMETIC, AND IT IS NOT CHECKED BY THE XY TEST. BANC's sections are 45 nm and
        # FAFB's 40; both volumes publish a 16 nm xy scale, so the other dataset's z resolves to a
        # REAL scale and reads the wrong sections -- silently, because the array shape still looks
        # right. z indices here are SECTION NUMBERS (the export's `z`), so the segmentation must
        # have the same section count as the labels. Compared rather than hardcoded, so it cannot
        # go stale when a volume is rebuilt.
        seg = open_tensorstore_vol(path=a.seg, mip=a.seg_mip,
                                   ctx=ts_.Context({"cache_pool": {"total_bytes_limit": 2_000_000_000}}))
        nz_seg, nz_lab = int(seg.shape[2]), int(lab.shape[2])
        if abs(nz_seg - nz_lab) > 0.02 * nz_lab:
            raise SystemExit(
                f"--seg-mip {a.seg_mip}: the segmentation has {nz_seg:,} sections but the labels "
                f"have {nz_lab:,}. The z resolution is almost certainly wrong for this dataset "
                f"(BANC 45 nm, FAFB 40 nm).")
        print(f"enclosure   : {a.seg}  shell {a.ring_nm:g} nm "
              f"({max(int(round(a.ring_nm / LABEL_NM)), 1)} px at {LABEL_NM} nm)", flush=True)
    # one task = every ntasks-th ROW GROUP; the exports' row groups are z-contiguous (~20 sections), so a
    # task reads each tile of both volumes once, and its shards keep the export's row order (no join needed)
    for rg in range(a.task, pf.num_row_groups, a.ntasks):
        shard = f"{a.out}/subpixel_rg{rg:06d}.parquet"
        if os.path.exists(shard):
            continue
        d = pf.read_row_group(rg, columns=cols).to_pandas()
        t0 = time.time()
        res = one_group(d if keys is None else d.merge(keys, on=["group_id", "z"]), pred, lab, em, a.em_nm, lvl,
                        only=d.is_rep.to_numpy(bool) if a.rep_only else None,
                        seg=seg, ring_px=max(int(round(a.ring_nm / LABEL_NM)), 1))
        res.to_parquet(shard + ".tmp", index=False); os.replace(shard + ".tmp", shard)
        print(f"row group {rg}: {len(res):,} rows ({res.subpixel_ok.sum():,} measured), {time.time() - t0:.0f}s", flush=True)


def _vote(ids):
    """majority root over a set of segmentation ids, background excluded -> (root, purity, n_votes)"""
    ids = ids[ids != 0]
    if ids.size == 0:
        return np.uint64(0), np.nan, 0
    u, c = np.unique(ids, return_counts=True)
    k = int(c.argmax())
    return np.uint64(u[k]), float(c[k] / ids.size), int(ids.size)


def one_group(d, pred, lab, em, em_nm, lvl, only=None, seg=None, ring_px=2):
    """the shape columns for the rows of d (export order kept)"""
    d = d.reset_index(drop=True)
    x8 = np.rint(d.global_x_nm.to_numpy(float) / PRED_NM).astype(np.int64)
    y8 = np.rint(d.global_y_nm.to_numpy(float) / PRED_NM).astype(np.int64)
    out = {k: np.full(len(d), np.nan) for k in SPG.SHAPE_COLUMNS}; ok = np.zeros(len(d), bool)
    emo = {k: np.full(len(d), np.nan) for k in SPG.SHAPE_COLUMNS}; emok = np.zeros(len(d), bool)
    apo = {k: np.full(len(d), np.nan) for k in SPG.APPEARANCE_COLUMNS}
    cfo = {k: np.full(len(d), np.nan) for k in SPG.CONFIDENCE_COLUMNS}
    apsrc = np.zeros(len(d), np.int8)          # outline the appearance was measured against: 1 EM (4 nm), 2 probability, 0 none
    er = np.zeros(len(d), np.uint64); ep = np.full(len(d), np.nan)      # enclosure: root, purity
    ev = np.zeros(len(d), np.int32); ec = np.zeros(len(d), bool)        # ... vote count, clipped
    q = LABEL_NM // em_nm if em is not None else 0   # EM px per 16 nm label px
    m = q // 2                                       # EM px per 8 nm px
    gid = d.group_id.to_numpy().astype(np.uint64)
    sel = np.ones(len(d), bool) if only is None else only
    for (z, tx, ty), ix in pd.DataFrame({"z": d.z, "tx": x8 // TILE, "ty": y8 // TILE})[sel].groupby(["z", "tx", "ty"]).indices.items():
        ix = np.flatnonzero(sel)[ix]
        # one window covering every section of this tile, on the 16 nm grid (even 8 nm origin)
        xa16 = max(int(x8[ix].min() - R8) // 2, 0); xb16 = min(int(x8[ix].max() + R8) // 2 + 1, lab.shape[0])
        ya16 = max(int(y8[ix].min() - R8) // 2, 0); yb16 = min(int(y8[ix].max() + R8) // 2 + 1, lab.shape[1])
        L16 = np.asarray(lab[xa16:xb16, ya16:yb16, int(z)])
        # the flat segmentation is 16 nm, the labels' own grid: the same window, no resampling
        S16 = np.asarray(seg[xa16:xb16, ya16:yb16, int(z)].read().result()).squeeze() if seg is not None else None
        P8 = np.asarray(pred[xa16 * 2:xb16 * 2, ya16 * 2:yb16 * 2, int(z)])
        L8 = np.repeat(np.repeat(L16, 2, 0), 2, 1)[:P8.shape[0], :P8.shape[1]]
        if em is not None:
            E = np.asarray(em[xa16 * q:xb16 * q, ya16 * q:yb16 * q, int(z), 0].read().result())
            Lq = np.repeat(np.repeat(L16, q, 0), q, 1)[:E.shape[0], :E.shape[1]]
        for i in ix:
            cx, cy = x8[i] - xa16 * 2, y8[i] - ya16 * 2
            xa, xb, ya, yb = max(cx - R8, 0), cx + R8 + 1, max(cy - R8, 0), cy + R8 + 1
            l = L8[xa:xb, ya:yb]; own = l == gid[i]
            if not own.any():
                continue
            if S16 is not None:
                # SHELL, NOT INTERIOR. The interior vote reads the lumen, which the segmentation
                # often carves out as its own object; the shell reads the tissue that contains the
                # vesicle. Other instances are excluded or a touching vesicle's own fragment id
                # wins the vote, which is the failure being fixed.
                a16, b16 = xa // 2, -(-xb // 2); c16, d16 = ya // 2, -(-yb // 2)
                l16 = L16[a16:b16, c16:d16]; own16 = l16 == gid[i]
                if own16.any():
                    ring = (ndi.binary_dilation(own16, iterations=ring_px)
                            & ~own16 & ~((l16 != 0) & ~own16))
                    if ring.any():
                        er[i], ep[i], ev[i] = _vote(S16[a16:b16, c16:d16][ring])
                    # the label volume clips objects at block core edges, so a mask reaching the
                    # crop border may be truncated and its shell with it
                    ec[i] = bool(own16[0].any() or own16[-1].any()
                                 or own16[:, 0].any() or own16[:, -1].any())
            s = SPG.measure(P8[xa:xb, ya:yb], own, (l != 0) & ~own, lvl, ero_px=ERO_ITER, return_outline=True)
            for k, v in SPG.confidence(P8[xa:xb, ya:yb], own, (l != 0) & ~own,
                                       full=255.0 if P8.dtype == np.uint8 else 1.0).items():
                cfo[k][i] = v
            for k in SPG.SHAPE_COLUMNS:
                out[k][i] = s[k]
            ok[i] = s["subpixel_ok"]
            if em is not None:
                lq = Lq[m * xa:m * xb, m * ya:m * yb]; ownq = lq == gid[i]; othq = (lq != 0) & ~ownq
                Ew = E[m * xa:m * xb, m * ya:m * yb]
                outline = None
                if em_nm == 4:                       # the EM's own outline (BANC)
                    e = SPG.measure_em(Ew, ownq, othq, ero_px=ERO_ITER, px_scale=2, return_outline=True)
                    for k in SPG.SHAPE_COLUMNS:
                        emo[k][i] = e[k]
                    emok[i] = e["subpixel_ok"]
                    if e["subpixel_ok"]:
                        outline, apsrc[i] = e["outline"], 1
                if outline is None and s["subpixel_ok"]:   # the probability outline, on the EM grid
                    outline, apsrc[i] = s["outline"] * m + (m - 1) / 2.0, 2
                if outline is not None:
                    ap = SPG.appearance(Ew, outline, othq, em_nm)
                    for k in SPG.APPEARANCE_COLUMNS:
                        apo[k][i] = ap[k]
    res = pd.DataFrame({"group_id": d.group_id.to_numpy(), "z": d.z.to_numpy(), **out, "subpixel_ok": ok, **cfo})
    if seg is not None:
        res["encl_root_id"] = er; res["encl_purity"] = ep
        res["encl_votes"] = ev; res["encl_clipped"] = ec
    if em is not None:
        if em_nm == 4:
            for k in SPG.SHAPE_COLUMNS:
                res[f"em_{k}"] = emo[k]
            res["em_subpixel_ok"] = emok
        for k in SPG.APPEARANCE_COLUMNS:
            res[k] = apo[k]
        res["appearance_outline"] = apsrc
    return res


if __name__ == "__main__":
    main()
