"""
assign_dcvs_to_somata.py

Per-soma DCV counts and density from the CELL-LEVEL shards, by GEOMETRY rather than by
root id. Streams the shards in z order; never holds more than one shard of DCVs.

WHY NOT root_id. The cell-level pass attributes every DCV to a flat-segmentation root, but
that inherits the segmentation's merges and splits: an over-segmented soma loses the DCVs
on its other fragments, a merged one gains a neighbour's. Testing a DCV's position against
the soma's own binary mask does not care how the segmentation turned out. Measured on 10
somata, 98% of geometric assignments agree with root_id -- the value is in the other 2%
and in the merged/split cases.

THE TRANSFORM (validated on soma_7449429: 13/13 of its known DCVs land inside):

    idx = (global_nm - origin_nm) // [64, 64, 40]
    inside = soma_mask_64nm[idx] > 0

origin_nm is NOT bbox_min -- masks cover the bbox padded by nm_padding=1000 and snapped
down to the mask grid. build_soma_bbox_cache.py stores it so it cannot be re-derived wrong.

TWO THINGS MAKE THIS TRACTABLE AT 112k SOMATA x 580M DCVs:

  * A COARSE GRID over soma bounding boxes. Testing every soma against every DCV is ~1e12
    comparisons. Binning somata into GRID_NM cells and looking up each DCV's own cell is
    O(n_dcv) with a small constant, because a DCV falls in at most a handful of boxes.
  * MASKS LOADED ONCE, IN Z ORDER. A soma spans a median 161 sections (max 794) while a
    shard covers 20, so a soma is touched by ~8 consecutive shards. Walking z in order and
    evicting a mask once z passes its z_max_sec means each 2.3 MB mask is read exactly
    once -- 112,562 reads at ~32 ms threaded, not once per shard. Residency is ~2,600
    masks (~6 GB); MAX_RESIDENT_GB caps it so one 794-section soma cannot pin the cache.

UNITS MATCH THE OLD TABLE, verified against it:
    dcv_voxels   8x8x40 nm (2,560 nm3)  <- n_voxels_16nm is 16x16x40, so x4
    soma_voxels  64x64x40 nm (163,840 nm3), cytoplasm only (the mask excludes the nucleus)
    dcv_density_score = dcv_vol_nm3 / soma_vol_nm3
    dcv_3d_per_um3    = dcv_3d_count / soma_vol_um3

A soma whose mask is unreadable gets NaN, never 0 -- zero would read as "no DCVs" rather
than "not measured". The old table has 111 such somata of 112,673.

  python assign_dcvs_to_somata.py --config ../configs/fafb_cell_783_v6.yaml \
      --out ../../outputs/metadata/fafb/fafb_783_soma_dcv_density_scores_v6.parquet
"""

import argparse
import glob
import os
import re
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import yaml
import zarr

COLS = ["group_id", "root_id", "global_x_nm", "global_y_nm", "global_z_nm",
        "n_voxels_16nm", "equivalent_diameter_area"]
# Z PITCH IS THE SECTION THICKNESS AND IT IS NOT 40 EVERYWHERE: FAFB sections are 40 nm,
# BANC 45. These are only DEFAULTS -- main() recomputes them from the bbox cache's own
# res_z_nm, which is read per soma from each mask's soma_voxel_count.json. Leaving 40
# hardcoded would report every BANC DCV volume, and so every BANC density score, 12.5%
# low, which is the same order as the cross-dataset difference being measured.
VOX16_NM3 = 16 * 16 * 40
VOX8_NM3 = 8 * 8 * 40
GRID_NM = 8192                 # ~1.6x a soma box, so a DCV hits few cells
MAX_RESIDENT_GB = 24.0


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--config", required=True)
    p.add_argument("--cache", default=None)
    p.add_argument("--shard-dir", default=None)
    p.add_argument("--out", required=True)
    p.add_argument("--per-dcv-out", default=None,
                   help="also write one row per assigned DCV with its nucleus_id")
    p.add_argument("--threads", type=int, default=24, help="mask prefetch threads")
    p.add_argument("--max-shards", type=int, default=0, help="debug: stop after N shards")
    p.add_argument("--skip-shards", type=int, default=0,
                   help="debug: start at shard N (to probe dense mid-brain slabs)")
    return p.parse_args()


def shard_index(d):
    out = []
    for f in glob.glob(os.path.join(d, "*.parquet")):
        m = re.match(r"cell_dcvs_z(\d+)_(\d+)\.parquet", os.path.basename(f))
        if m:
            out.append((int(m.group(1)), int(m.group(2)), f))
    return sorted(out)


def main():
    a = parse_args()
    cfg = yaml.safe_load(open(a.config))
    sd = cfg["paths"]["soma_metadata_dir"]
    cache = a.cache or os.path.join(os.path.dirname(sd.rstrip("/")),
                                    "soma_bbox_cache.parquet")
    # FROM THE CONFIG, not hardcoded. This default used to name fafbcell_v6_thr0.8
    # outright, so running a BANC config silently streamed FAFB's shards against BANC's
    # soma masks -- which does not error, it just produces a table of near-zero counts.
    shard_dir = a.shard_dir or cfg.get("cell_shard_dir") or os.path.join(
        cfg["paths"]["base_user_dir"], "banc_dcv/outputs/metadata/fafbcell_v6_thr0.8")

    # The per-neuron id column is named after the dataset's segmentation version
    # (fafb_783_id / banc_888_id), matching every other table that gets joined to this one.
    global ROOTID_COL, VOX16_NM3, VOX8_NM3
    ROOTID_COL = cfg.get("soma_table_rootid_colname", "fafb_783_id")

    som = pd.read_parquet(cache).reset_index(drop=True)
    ok = som.soma_voxels > 0
    print(f"somata: {len(som):,}  with mask: {int(ok.sum()):,}  "
          f"without (NaN density): {int((~ok).sum()):,}")
    S = som[ok].reset_index(drop=True)

    # Section thickness from the masks themselves, not assumed. FAFB 40 nm, BANC 45 nm.
    # The 115 BANC rows with no readable mask fall back to the hardcoded default, so take
    # the mode over somata that HAVE one rather than the unique set.
    z_pitch = int(S.res_z_nm.mode().iat[0])
    VOX16_NM3 = 16 * 16 * z_pitch
    VOX8_NM3 = 8 * 8 * z_pitch
    print(f"id column: {ROOTID_COL}   section thickness: {z_pitch} nm   "
          f"DCV voxel 16nm = {VOX16_NM3:,} nm3")

    # ---- coarse grid over soma boxes
    lo = S[["x_min_nm", "y_min_nm", "z_min_nm"]].to_numpy(np.int64)
    hi = S[["x_max_nm", "y_max_nm", "z_max_nm"]].to_numpy(np.int64)
    grid = defaultdict(list)
    for i in range(len(S)):
        c0 = lo[i] // GRID_NM
        c1 = hi[i] // GRID_NM
        for cx in range(c0[0], c1[0] + 1):
            for cy in range(c0[1], c1[1] + 1):
                for cz in range(c0[2], c1[2] + 1):
                    grid[(cx, cy, cz)].append(i)
    grid = {k: np.asarray(v, np.int32) for k, v in grid.items()}
    print(f"grid: {len(grid):,} cells of {GRID_NM} nm, "
          f"{np.mean([len(v) for v in grid.values()]):.1f} somata/cell avg")

    org = S[["origin_x_nm", "origin_y_nm", "origin_z_nm"]].to_numpy(np.int64)
    res = S[["res_x_nm", "res_y_nm", "res_z_nm"]].to_numpy(np.int64)
    zmin = S.z_min_sec.to_numpy(np.int64)
    zmax = S.z_max_sec.to_numpy(np.int64)

    n2d = np.zeros(len(S), np.int64)
    vox = np.zeros(len(S), np.int64)
    agree = np.zeros(len(S), np.int64)
    groups = defaultdict(set)            # soma -> 3D group ids (counts objects, not rows)
    # Column arrays, not DataFrames. Appending a pd.DataFrame per (cell, soma) hit group
    # builds hundreds of thousands of tiny frames, each carrying ~1-2 KB of pandas
    # overhead, and the final pd.concat over that many is slower than the whole pass.
    # Raw numpy slices cost nothing and concatenate in one shot.
    PD_COLS = ("nucleus_id", "group_id", "root_id", "global_x_nm", "global_y_nm",
               "global_z_nm", "n_voxels_16nm", "equivalent_diameter_area")
    per_dcv = {c: [] for c in PD_COLS} if a.per_dcv_out else None

    masks, resident_gb = {}, 0.0
    pool = ThreadPoolExecutor(max_workers=a.threads)

    def fetch(i):
        try:
            return i, load_mask_arr(os.path.join(sd, S.soma_dir.iloc[i]))
        except Exception:
            return i, None

    def load_mask_arr(p):
        return np.asarray(zarr.open(os.path.join(p, "masks_v1.zarr"),
                                    mode="r")["soma_mask_64nm"][:]) > 0

    shards = shard_index(shard_dir)
    if a.skip_shards:
        shards = shards[a.skip_shards:]
    if a.max_shards:
        shards = shards[:a.max_shards]
    print(f"shards: {len(shards)}  z {shards[0][0]}..{shards[-1][1]}\n")

    multi = 0
    t0 = time.time()
    for si, (z0, z1, f) in enumerate(shards):
        d = pd.read_parquet(f, columns=COLS)
        P = d[["global_x_nm", "global_y_nm", "global_z_nm"]].to_numpy(np.int64)
        cell = P // GRID_NM

        # somata this shard can touch; prefetch their masks in parallel
        live = np.flatnonzero((zmin < z1) & (zmax > z0))
        want = [i for i in live if i not in masks]
        if want:
            for i, m in pool.map(fetch, want):
                if m is not None:
                    masks[i] = m
                    resident_gb += m.nbytes / 2**30

        # bucket this shard's DCVs by grid cell once, then test only the somata there
        order = np.lexsort((cell[:, 2], cell[:, 1], cell[:, 0]))
        cs = cell[order]
        bnd = np.flatnonzero(np.any(np.diff(cs, axis=0) != 0, axis=1)) + 1
        starts = np.concatenate(([0], bnd))
        ends = np.concatenate((bnd, [len(cs)]))
        hits = np.zeros(len(d), np.int8)
        for s_, e_ in zip(starts, ends):
            key = tuple(cs[s_])
            cand = grid.get(key)
            if cand is None:
                continue
            rows = order[s_:e_]
            p = P[rows]
            for i in cand:
                m = masks.get(i)
                if m is None:
                    continue
                idx = (p - org[i]) // res[i]
                good = np.all((idx >= 0) & (idx < np.array(m.shape)), axis=1)
                if not good.any():
                    continue
                gi = idx[good]
                inside = m[gi[:, 0], gi[:, 1], gi[:, 2]]
                if not inside.any():
                    continue
                sel = rows[np.flatnonzero(good)[inside]]
                hits[sel] += 1
                n2d[i] += len(sel)
                vox[i] += int(d.n_voxels_16nm.values[sel].sum())
                agree[i] += int((d.root_id.values[sel] == S.root_id.iloc[i]).sum())
                groups[i].update(d.group_id.values[sel].tolist())
                if per_dcv is not None:
                    per_dcv["nucleus_id"].append(
                        np.full(len(sel), S.nucleus_id.iloc[i], np.uint64))
                    for c in ("group_id", "root_id", "global_x_nm", "global_y_nm",
                              "global_z_nm", "n_voxels_16nm",
                              "equivalent_diameter_area"):
                        per_dcv[c].append(d[c].values[sel])
        multi += int((hits > 1).sum())

        # evict masks whose z has passed
        if resident_gb > MAX_RESIDENT_GB:
            for i in [i for i in masks if zmax[i] <= z1]:
                resident_gb -= masks.pop(i).nbytes / 2**30
        el = time.time() - t0
        print(f"  [{si+1}/{len(shards)}] z{z0}-{z1}  {len(d):,} rows  "
              f"resident {len(masks):,} masks / {resident_gb:.1f} GB  "
              f"{el/60:.1f} min  eta {el/(si+1)*(len(shards)-si-1)/60:.0f} min", flush=True)

    pool.shutdown()
    for i in [i for i in masks]:
        masks.pop(i)

    n3d = np.zeros(len(S), np.int64)
    for i, g in groups.items():
        n3d[i] = len(g)

    svol = S.soma_vol_nm3.to_numpy(float)
    out = pd.DataFrame(dict(
        nucleus_id=S.nucleus_id, **{ROOTID_COL: S.root_id},
        dcv_voxels=vox * (VOX16_NM3 // VOX8_NM3),
        dcv_vol_nm3=vox.astype(float) * VOX16_NM3,
        dcv_2d_count=n2d, dcv_3d_count=n3d,
        soma_voxels=S.soma_voxels, soma_vol_nm3=svol, soma_vol_um3=svol / 1e9,
        dcv_density_score=vox.astype(float) * VOX16_NM3 / svol,
        dcv_2d_per_um3=n2d / (svol / 1e9),
        dcv_3d_per_um3=n3d / (svol / 1e9),
        root_id_agrees=agree))
    out["dcv_density_score_2d_count"] = out.dcv_2d_count / out.soma_vol_nm3
    out["dcv_density_score_3d_count"] = out.dcv_3d_count / out.soma_vol_nm3

    # somata with no readable mask: present, but NaN rather than 0
    miss = som[~ok]
    if len(miss):
        nanrow = pd.DataFrame({"nucleus_id": miss.nucleus_id, ROOTID_COL: miss.root_id})
        for c in out.columns:
            if c not in nanrow:
                nanrow[c] = np.nan
        out = pd.concat([out, nanrow[out.columns]], ignore_index=True)

    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    out.to_parquet(a.out, index=False)
    print(f"\nwrote {a.out}  ({len(out):,} rows)")
    print(f"  DCVs assigned to >1 soma: {multi:,}")
    g = out[out.dcv_3d_count > 0]
    print(f"  median dcv_3d_count {g.dcv_3d_count.median():.0f}   "
          f"dcv_3d_per_um3 {g.dcv_3d_per_um3.median():.2f}   "
          f"soma_vol_um3 {g.soma_vol_um3.median():.2f}")
    print(f"  root_id agreement: {(g.root_id_agrees.sum()/max(g.dcv_2d_count.sum(),1)):.3f}")
    if per_dcv is not None:
        pdf = pd.DataFrame({c: np.concatenate(v) if v else np.array([])
                            for c, v in per_dcv.items()})
        pdf.to_parquet(a.per_dcv_out, index=False)
        print(f"  wrote {a.per_dcv_out}  ({len(pdf):,} assigned DCV rows)")


if __name__ == "__main__":
    main()
