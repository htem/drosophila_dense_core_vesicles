"""Stream a soma-DCV coordinate export from GCS into one row per 3D vesicle (size/shape features).

Each parquet row group is read, collapsed and discarded, so only the output touches disk.
A 3D vesicle = the per-section detections sharing (nucleus_id, group_id). group_id restarts in
every neuron, so never group on it alone -- that silently merges vesicles across cells.
The export carries only area and eccentricity, so this table separates vesicles by size/shape,
not by staining or intensity.

Output: data/derived/dcv_appearance/<dataset>_dcv_vesicle_features.parquet

    python3 python/process/build_dcv_vesicle_features.py fafb
    python3 python/process/build_dcv_vesicle_features.py banc
"""
import sys, os, time
import numpy as np
import pandas as pd
import gcsfs
import pyarrow.parquet as pq

BUCKET = "brain-and-nerve-cord_exports/dcv"
SRC = {
    "fafb": "fafb_soma_dcv_all_coordinates_08052026.parquet",
    "banc": "banc_soma_dcv_all_coordinates_08052026.parquet",
}
OUT_DIR = "data/derived/dcv_appearance"
# Only the columns needed, to keep each row group small in memory.
COLS = ["area", "eccentricity", "bbox-0", "bbox-1", "bbox-2", "bbox-3", "z",
        "group_id", "global_x_nm", "global_y_nm", "global_z_nm", "nucleus_id", "root_id"]


def collapse(df):
    """One row per 3D vesicle, keyed on (nucleus_id, group_id)."""
    df["bb_h"] = df["bbox-2"] - df["bbox-0"]
    df["bb_w"] = df["bbox-3"] - df["bbox-1"]
    # Sort by area descending so "first" = the widest section. x/y/z are the 3D centroid (mean
    # over sections, may fall between sections); x/y/z_amax locate the widest ("best") section,
    # which is what crops should be cut on (ASB, 2026-08-14).
    df = df.sort_values("area", ascending=False, kind="stable")
    g = df.groupby(["nucleus_id", "group_id"], sort=False)
    out = g.agg(
        root_id=("root_id", "first"),
        n_sections=("z", "size"),
        z_span=("z", lambda s: s.max() - s.min() + 1),
        area_max=("area", "max"),
        area_sum=("area", "sum"),
        area_mean=("area", "mean"),
        ecc_mean=("eccentricity", "mean"),
        ecc_max=("eccentricity", "max"),
        bb_h=("bb_h", "max"),
        bb_w=("bb_w", "max"),
        x=("global_x_nm", "mean"),
        y=("global_y_nm", "mean"),
        z=("global_z_nm", "mean"),
        x_amax=("global_x_nm", "first"),
        y_amax=("global_y_nm", "first"),
        z_amax=("global_z_nm", "first"),
        z_sec_amax=("z", "first"),
    ).reset_index()
    # Derived shape descriptors. equiv_diam is the diameter of a circle with the vesicle's
    # largest cross-sectional area -- the closest thing to "how big is this vesicle" available.
    out["equiv_diam"] = 2.0 * np.sqrt(np.maximum(out["area_max"], 0) / np.pi)
    out["bb_aspect"] = out["bb_h"] / np.maximum(out["bb_w"], 1)
    # Fill fraction: how much of the bounding box the vesicle actually occupies. Separates round
    # compact vesicles from ragged or merged segmentations.
    out["fill_frac"] = out["area_max"] / np.maximum(out["bb_h"] * out["bb_w"], 1)
    return out


def main(ds):
    if ds not in SRC:
        raise SystemExit(f"unknown dataset {ds!r}; expected one of {list(SRC)}")
    os.makedirs(OUT_DIR, exist_ok=True)
    dst = os.path.join(OUT_DIR, f"{ds}_dcv_vesicle_features.parquet")
    if os.path.exists(dst):
        print(f"{dst} exists -- delete it to rebuild", flush=True)
        return

    fs = gcsfs.GCSFileSystem(token="google_default")
    src = f"{BUCKET}/{SRC[ds]}"
    pf = pq.ParquetFile(fs.open(src, "rb"))
    n_rg = pf.metadata.num_row_groups
    print(f"{ds}: {pf.metadata.num_rows:,} detections in {n_rg} row groups", flush=True)

    parts, t0 = [], time.time()
    for i in range(n_rg):
        df = pf.read_row_group(i, columns=COLS).to_pandas()
        parts.append(collapse(df))
        del df
        if (i + 1) % 5 == 0 or i == n_rg - 1:
            print(f"  [{i+1}/{n_rg}] {time.time()-t0:.0f}s", flush=True)

    ves = pd.concat(parts, ignore_index=True)
    del parts
    # Merge vesicles split across a row-group boundary (else counted twice, each half too small).
    dup = ves.duplicated(["nucleus_id", "group_id"], keep=False)
    if dup.any():
        print(f"  merging {int(dup.sum()):,} rows split across row-group boundaries", flush=True)
        keep = ves[~dup]
        # Sort by area_max so "first" keeps the widest half's *_amax coordinates.
        fixed = (ves[dup].sort_values("area_max", ascending=False, kind="stable")
                 .groupby(["nucleus_id", "group_id"], sort=False)
                 .agg(root_id=("root_id", "first"), n_sections=("n_sections", "sum"),
                      z_span=("z_span", "max"), area_max=("area_max", "max"),
                      area_sum=("area_sum", "sum"), area_mean=("area_mean", "mean"),
                      ecc_mean=("ecc_mean", "mean"), ecc_max=("ecc_max", "max"),
                      bb_h=("bb_h", "max"), bb_w=("bb_w", "max"),
                      x=("x", "mean"), y=("y", "mean"), z=("z", "mean"),
                      x_amax=("x_amax", "first"), y_amax=("y_amax", "first"),
                      z_amax=("z_amax", "first"), z_sec_amax=("z_sec_amax", "first"),
                      equiv_diam=("equiv_diam", "max"), bb_aspect=("bb_aspect", "mean"),
                      fill_frac=("fill_frac", "mean")).reset_index())
        ves = pd.concat([keep, fixed], ignore_index=True)

    ves.to_parquet(dst, index=False)
    print(f"wrote {dst}: {len(ves):,} vesicles from {pf.metadata.num_rows:,} detections "
          f"({len(ves)/pf.metadata.num_rows:.2f} vesicles per detection), "
          f"{os.path.getsize(dst)/1e6:.0f} MB", flush=True)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "fafb")
