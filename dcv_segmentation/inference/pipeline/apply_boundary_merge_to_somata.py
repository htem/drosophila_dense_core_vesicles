"""
apply_boundary_merge_to_somata.py

Correct the per-soma DCV assignment table and density scores for the shard-boundary
duplication, WITHOUT re-running assign_dcvs_to_somata.py.

WHY THIS WORKS. The density scores are a pure aggregation of the per-DCV assignment
table -- verified on FAFB, where re-aggregating today's assignments reproduces today's
scores EXACTLY on all four columns (dcv_2d_count, dcv_3d_count, dcv_voxels, dcv_vol_nm3).
Nothing in the scores is unrecoverable from the assignments, so correcting the
assignments and re-aggregating gives corrected scores, and the expensive part of assign
-- reading every soma's binary mask -- never has to run again.

WHY DROPPING IS SAFE. A vesicle crossing a shard boundary was segmented twice, so the
assignment table holds BOTH copies. They sit at the SAME position, so the
centroid-in-mask test necessarily returned the same answer for both: either both were
assigned to that soma or neither was. Dropping one cannot change WHICH somata claim the
vesicle, only how many times it is counted. (Measured on a FAFB probe: of the rows at a
duplicated position, 47.5% carry the losing id and the rest the survivor -- both halves
present, as expected.)

UNITS. The sidecar's `z` is a SECTION index, from the shards' own z column; the
assignment table stores `global_z_nm`. They are related by the section thickness, which
is 40 nm for FAFB and 45 nm for BANC -- pass it with --z-pitch, there is no default.

VOLUME COMES FROM `area`, NOT `n_voxels_16nm`. The shards are one row per 2D slice, but
generate_instance_seg_cell_level.py LEFT-JOINS the object-level attribution onto those
rows ("per-slice rows, joined to the object-level attribution on group_id"), so
n_voxels_16nm, z_extent, purity and low_purity are each the OBJECT's value broadcast onto
every slice. Summing n_voxels_16nm over rows therefore counts a vesicle's whole volume
once per section it spans -- measured, x1.47 for the median FAFB soma, x1.98 over the
population, and x1.78 for BANC, so it also biased the cross-dataset ratio by ~1.12x.
`area` is genuinely per-slice. Checked on a shard: sum(area) over an object's rows equals
4 * n_voxels_16nm exactly (median ratio 1.0000), and area == 4 * n_voxels_16nm on
single-slice objects, so the two agree where they should and differ only where the
broadcast bites. The assignment table carries equivalent_diameter_area rather than area,
and area = pi/4 * d^2 recovers it exactly (max error 2e-13, 100% exact after rounding).
One slice of area in 8 nm-equivalent px IS one 8x8xz_pitch voxel, so the summed area is
dcv_voxels directly and the documented 2,560 nm3 unit still holds.

INT64 BEFORE MULTIPLYING. n_voxels_16nm is int32, so a groupby sum stays int32 and
`vox * VOX16_NM3` silently OVERFLOWS above 209,715 voxels -- which is exactly the
DCV-richest somata. It cost a false 0.8% mismatch when this was first checked by hand.

  python apply_boundary_merge_to_somata.py \
      --assignments ../../outputs/metadata/fafb/fafb_783_soma_dcv_assignments_v6.parquet \
      --links       ../../outputs/metadata/fafb/cell_dcv_boundary_merge_fafb.parquet \
      --scores      ../../outputs/metadata/fafb/fafb_783_soma_dcv_density_scores_reannot_v2.parquet \
      --z-pitch 40 \
      --out-assignments ../../outputs/metadata/fafb/fafb_783_soma_dcv_assignments_v6_merged.parquet \
      --out-scores      ../../outputs/metadata/fafb/fafb_783_soma_dcv_density_scores_reannot_v2_merged.parquet
"""

import argparse
import os
import time

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

POS = ["global_x_nm", "global_y_nm", "global_z_nm"]


def _atomic(df, path):
    """Write via a temp file and rename, so a killed run never leaves a half-written
    parquet in place of a good one -- which matters here because --out may BE --scores."""
    tmp = path + ".tmp"
    df.to_parquet(tmp, index=False)
    os.replace(tmp, path)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--assignments", required=True)
    p.add_argument("--links", required=True)
    p.add_argument("--scores", required=True,
                   help="the existing scores, for soma_vol_nm3 and the column layout")
    p.add_argument("--z-pitch", type=int, required=True, help="40 FAFB, 45 BANC")
    p.add_argument("--scores-only", action="store_true",
                   help="the assignments are already boundary-merged: re-aggregate only, "
                        "and do not rewrite them")
    p.add_argument("--out-assignments", required=True)
    p.add_argument("--out-scores", required=True)
    return p.parse_args()


def main():
    a = parse_args()
    t0 = time.time()

    lk = pd.read_parquet(a.links)
    lk["global_z_nm"] = lk.z.astype("int64") * a.z_pitch
    drop = set(map(tuple, lk[["from_group_id"] + POS].astype("int64").values))
    rmap = dict(zip(lk.from_group_id.astype("uint64"), lk.to_group_id.astype("uint64")))
    print(f"links      : {len(lk):,} duplicated slices, "
          f"{lk.from_group_id.nunique():,} joined objects")

    f = pq.ParquetFile(a.assignments)
    kept, dropped, remapped = [], 0, 0
    for b in f.iter_batches(batch_size=8_000_000):
        d = b.to_pandas()
        if not a.scores_only:
            key = pd.Series(map(tuple, d[["group_id"] + POS].astype("int64").values),
                            index=d.index)
            m = key.isin(drop)
            dropped += int(m.sum())
            d = d[~m]
            hit = d.group_id.astype("uint64").map(rmap)
            remapped += int(hit.notna().sum())
            d["group_id"] = hit.fillna(d.group_id.astype("uint64")).astype("uint64")
        kept.append(d)
    d = pd.concat(kept, ignore_index=True)
    if a.scores_only:
        print(f"assignments: {len(d):,} rows, taken as already boundary-merged")
    else:
        print(f"assignments: {f.metadata.num_rows:,} -> {len(d):,} rows  "
              f"({dropped:,} duplicate slices dropped, {remapped:,} rows remapped)")
        _atomic(d, a.out_assignments)

    # --- re-aggregate, exactly as assign_dcvs_to_somata.py does
    # per-SLICE area, recovered exactly from the per-slice equivalent diameter
    d["area"] = np.round(np.pi / 4 * d.equivalent_diameter_area.astype(float) ** 2)
    g = d.groupby("nucleus_id").agg(
        dcv_2d_count=("group_id", "size"),
        dcv_3d_count=("group_id", "nunique"),
        vox=("area", "sum"))
    g["vox"] = g.vox.astype("int64")                     # int32 overflows below
    s = pd.read_parquet(a.scores)
    s["nucleus_id"] = s.nucleus_id.astype("uint64")
    out = s.drop(columns=[c for c in g.columns if c in s.columns and c != "vox"],
                 errors="ignore").merge(g, left_on="nucleus_id", right_index=True,
                                        how="left")
    out[["dcv_2d_count", "dcv_3d_count"]] = out[["dcv_2d_count", "dcv_3d_count"]].fillna(0)
    out["vox"] = out.vox.fillna(0).astype("int64")
    # one slice of `area` in 8 nm-equivalent px IS one 8 x 8 x z_pitch voxel
    out["dcv_voxels"] = out.vox.astype(float)
    out["dcv_vol_nm3"] = out.vox.astype(float) * 8 * 8 * a.z_pitch
    out["dcv_density_score"] = out.dcv_vol_nm3 / out.soma_vol_nm3
    svol_um3 = out.soma_vol_nm3 / 1e9
    out["dcv_2d_per_um3"] = out.dcv_2d_count / svol_um3
    out["dcv_3d_per_um3"] = out.dcv_3d_count / svol_um3
    out["dcv_density_score_2d_count"] = out.dcv_2d_count / out.soma_vol_nm3
    out["dcv_density_score_3d_count"] = out.dcv_3d_count / out.soma_vol_nm3
    out = out.drop(columns=["vox"])
    # READ THE OLD TABLE BEFORE WRITING. --out-scores may BE --scores (overwrite in
    # place), in which case writing first makes the comparison read the new file and
    # report "0.0% changed" with NaN ratios -- a diagnostic that cannot fail loudly.
    old = pd.read_parquet(a.scores)
    _atomic(out, a.out_scores)
    old["nucleus_id"] = old.nucleus_id.astype("uint64")
    cmp = old[["nucleus_id", "dcv_density_score"]].merge(
        out[["nucleus_id", "dcv_density_score"]], on="nucleus_id", suffixes=("_old", "_new"))
    moved = cmp.dcv_density_score_old != cmp.dcv_density_score_new
    r = (cmp.dcv_density_score_new / cmp.dcv_density_score_old)[moved]
    print(f"scores     : {len(out):,} somata; {int(moved.sum()):,} changed "
          f"({100*moved.mean():.1f}%)")
    if len(r):
        print(f"  new/old density, among those that moved: "
              f"median {r.median():.5f}  5th {r.quantile(.05):.5f}  "
              f"min {r.min():.5f}  max {r.max():.5f}")
    print(f"wrote {os.path.basename(a.out_assignments)} and "
          f"{os.path.basename(a.out_scores)}  ({(time.time()-t0)/60:.1f} min)")


if __name__ == "__main__":
    main()
