"""
build_fafb_soma_dcv_coordinates.py

The re-annotated equivalent of fafb_783_soma_dcv_coordinates_enriched_metrics.parquet:
one row per DCV 2D-slice detection, for DCVs that fall inside a soma mask, with the full
enriched metric set.

WHY THIS IS A SEPARATE PASS. assign_dcvs_to_somata.py records WHICH DCVs are in which
soma but carries only position and size -- adding 30 metric columns to its inner loop
would have multiplied its memory. The shards already hold the metrics, so this joins the
two on group_id instead of recomputing anything.

SCHEMA MATCHES v1 with two documented differences:
  * centroid-0 / centroid-1 are NOT carried. Those were block-local pixel coordinates,
    meaningless without the block origin; global_x/y/z_nm supersedes them and is what
    every consumer actually used.
  * purity, low_purity, n_voxels_16nm, z_extent are added. They come free from the
    cell-level pass and are what make assignment quality re-thresholdable.

A DCV inside two soma masks appears once per soma (5.16% of objects, 75% of them two
nuclei sharing one root). That is deliberate: dropping or tie-breaking them would hide a
real property of the soma masks. Deduplicate on group_id if a one-row-per-object table
is wanted.

  python build_fafb_soma_dcv_coordinates.py --config ../configs/fafb_cell_783_v6.yaml \
      --out ../../outputs/metadata/fafb/fafb_783_soma_dcv_coordinates_enriched_metrics_reannot_v2.parquet
"""

import argparse
import glob
import os
import re
import time

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import yaml

# v1 column order, minus the block-local centroids, plus the cell-level extras
V1_ORDER = ["label", "z", "area", "eccentricity", "perimeter", "equivalent_diameter_area",
            "major_axis_length", "minor_axis_length", "mean_intensity", "std_intensity",
            "min_intensity", "max_intensity", "p10_intensity", "p90_intensity",
            "ring_mean_intensity", "ring_std_intensity", "contrast_mean", "contrast_ratio",
            "contrast_cnr", "core_mean_intensity", "shell_mean_intensity",
            "core_std_intensity", "shell_std_intensity", "core_area", "group_id",
            "global_x_nm", "global_y_nm", "global_z_nm", "__ROOTID__", "nucleus_id",
            "nucleus_position_nm"]   # __ROOTID__ is substituted with the dataset's id column
EXTRA = ["purity", "low_purity", "n_voxels_16nm", "z_extent"]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--config", required=True)
    p.add_argument("--assignments", default=None)
    p.add_argument("--shard-dir", default=None)
    p.add_argument("--boundary-merge", default=None,
                   help="cell_dcv_boundary_merge_<ds>.parquet from build_cell_dcv_master.py; "
                        "REQUIRED unless --no-boundary-merge is given")
    p.add_argument("--no-boundary-merge", action="store_true",
                   help="read the shards raw, duplicates and all (reproduces the old table)")
    p.add_argument("--out", required=True)
    return p.parse_args()


def main():
    a = parse_args()
    # BEFORE ANY I/O. A guard that fires only after a GB of reading is a weak guard, and
    # the thing it protects against -- silently keeping the boundary duplicates -- is
    # invisible in the output.
    if not a.boundary_merge and not a.no_boundary_merge:
        raise SystemExit(
            "--boundary-merge is required (or pass --no-boundary-merge explicitly).\n"
            "Without it a vesicle crossing a shard boundary is segmented twice and its "
            "shared sections are counted twice: 0.05-0.07% of objects, but 11-15% of "
            "somata carry at least one.")
    cfg = yaml.safe_load(open(a.config))
    base = cfg["paths"]["base_user_dir"]
    # Dataset-specific values come from the config. Hardcoding the FAFB metadata dir and
    # shard dir meant a BANC config read FAFB's assignments against FAFB's shards and
    # wrote a FAFB table under a BANC filename -- wrong, and not obviously so.
    rootid = cfg.get("soma_table_rootid_colname", "fafb_783_id")
    order = [rootid if c == "__ROOTID__" else c for c in V1_ORDER]
    shard_dir = a.shard_dir or cfg.get("cell_shard_dir") or os.path.join(
        base, "banc_dcv/outputs/metadata/fafbcell_v6_thr0.8")
    md = os.path.dirname(os.path.abspath(a.out))
    asg = a.assignments
    if not asg:
        raise SystemExit("--assignments is required: the per-DCV assignment parquet from "
                         "assign_dcvs_to_somata.py --per-dcv-out")
    print(f"id column : {rootid}\nassignments: {asg}\nshards     : {shard_dir}")

    # group_id -> the soma(s) it was assigned to. A group can appear twice (two somata).
    t0 = time.time()
    g = pd.read_parquet(asg, columns=["nucleus_id", "group_id"]).drop_duplicates()
    print(f"assignments: {len(g):,} (group_id, nucleus_id) pairs  {time.time()-t0:.0f}s")
    print(f"  distinct objects: {g.group_id.nunique():,}")

    # nucleus_position_nm, to match v1's last column
    nm = pd.read_parquet(cfg["soma_table_path"],
                         columns=[cfg.get("soma_table_nucleusid_colname", "nucleus_id"),
                                  "nucleus_position_nm"]).drop_duplicates("nucleus_id")
    nm["nucleus_id"] = nm.nucleus_id.astype("uint64")
    g = g.merge(nm, on="nucleus_id", how="left")
    print(f"  with a nucleus position: {g.nucleus_position_nm.notna().sum():,}")

    # THE SHARDS CARRY THE BOUNDARY DUPLICATION and this is one of the readers that cannot
    # avoid them: the filtered cell export would drop 8.7% of FAFB's and 23.1% of BANC's
    # soma rows (cytoplasm on unproofread fragments), which is the population the
    # mask-based assignment exists to rescue. So the join is applied here instead.
    # The key is the POSITION, not (group_id, z): one vesicle can have two 2D components
    # on a section, so (group_id, z) is not unique and keying on it deletes real rows.
    if a.no_boundary_merge:
        dup_ix = rmap = None
        print("boundary   : NOT applied (--no-boundary-merge)")
    else:
        lk = pd.read_parquet(a.boundary_merge)
        dup_ix = pd.MultiIndex.from_frame(
            lk[["from_group_id", "global_x_nm", "global_y_nm", "z"]]
            .rename(columns={"from_group_id": "group_id"}).astype("int64"))
        rmap = dict(zip(lk.from_group_id.astype("uint64"),
                        lk.to_group_id.astype("uint64")))
        print(f"boundary   : {a.boundary_merge}  ({len(lk):,} duplicated slices, "
              f"{lk.from_group_id.nunique():,} joined objects)")

    shards = sorted(glob.glob(os.path.join(shard_dir, "*.parquet")))
    writer = None
    kept = seen = dropped = remapped = 0
    t0 = time.time()
    for i, f in enumerate(shards):
        d = pd.read_parquet(f)
        seen += len(d)
        if dup_ix is not None:
            k = pd.MultiIndex.from_frame(
                d[["group_id", "global_x_nm", "global_y_nm", "z"]].astype("int64"))
            keep = ~k.isin(dup_ix)
            dropped += int((~keep).sum())
            d = d[keep]
            hit = d.group_id.astype("uint64").map(rmap)
            remapped += int(hit.notna().sum())
            d["group_id"] = hit.fillna(d.group_id.astype("uint64")).astype("uint64")
        m = d.merge(g, on="group_id", how="inner")       # duplicates a row per extra soma
        if not len(m):
            continue
        m = m.rename(columns={"root_id": rootid})
        for c in order + EXTRA:
            if c not in m.columns:
                m[c] = np.nan
        m = m[order + EXTRA]
        kept += len(m)
        tbl = pa.Table.from_pandas(m.reset_index(drop=True), preserve_index=False)
        if writer is None:
            writer = pq.ParquetWriter(a.out, tbl.schema, compression="zstd")
        writer.write_table(tbl)
        if (i + 1) % 25 == 0 or i + 1 == len(shards):
            el = time.time() - t0
            print(f"  [{i+1}/{len(shards)}] kept {kept:,} of {seen:,} slice-rows  "
                  f"{el/60:.1f} min  eta {el/(i+1)*(len(shards)-i-1)/60:.0f} min", flush=True)
    if writer:
        writer.close()
    print(f"\nwrote {a.out}  ({os.path.getsize(a.out)/1e9:.2f} GB, {kept:,} rows)")
    if dup_ix is not None:
        print(f"  boundary: {dropped:,} duplicate slices dropped, "
              f"{remapped:,} shard rows remapped to the surviving group_id")


if __name__ == "__main__":
    main()
