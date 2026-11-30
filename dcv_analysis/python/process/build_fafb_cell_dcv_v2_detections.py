#!/usr/bin/env python3
"""Reshape the FAFB cell-DCV v2 export (one row per 2D section) to one row per 3D
detection, in v1's shape, so the v1 consumers can read it locally.

The source is the SUB-PIXEL whole-cell export (release prep 2026-11-24: the plain 10-27 export is no longer read;
O2 copy $DCV_SSL_DATA1/pinned_exports_v2_20261027/fafb_783_cell_dcv_reannot_v2_subpixel.parquet, pass it with --src;
--src also takes a folder of parts or the deposit's <stem>_partNN.parquet). A detection is one group_id; the export
carries a boundary merge and an `is_rep_subpixel` flag (one per group_id: the section of largest sub-pixel area), the
detection takes that row's root, position and measurements, and the output row count is checked against the
is_rep_subpixel total. area_px8 / equiv_diam_px8 / eccentricity are the sub-pixel values (8 nm px); the 16 nm
binary-mask values (crop_<name> in the export) are not carried. Every detection is kept -- no NP carve-out (python/process/np_filter_detections.py is not
run on it).

A row is one detection, positioned and measured at its is_rep_subpixel section (as for the other DCV
tables); `z_extent` and `area_sum_px8` carry the other sections. There is deliberately no `size`
column: v1's (3D voxels at 8 nm) has no v2 equivalent, so `n_voxels_16nm` and `area_px8` keep
their own names. v2 has no `neuropil` (see assign_cell_dcv_v2_neuropil.py) or `supervoxel_id`.

Writes: data/fafb/fafb_783_cell_dcv_v2_detections.parquet   (~200M rows; several GB)
Run   : python3 python/process/build_fafb_cell_dcv_v2_detections.py [--limit N] [--src LOCAL]
"""
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import argparse
import os
import sys
import time

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from common import cell_dcv_source as cds  # noqa: E402
REP = cds.REP_SUBPIXEL
OUT = os.path.join(REPO, "data", "fafb", "fafb_783_cell_dcv_v2_detections.parquet")

COLS = ["group_id", "root_id", "z", "z_extent", "area", "equivalent_diameter_area",
        "eccentricity", "mean_intensity", "contrast_mean", "n_voxels_16nm", "purity",
        "low_purity", "global_x_nm", "global_y_nm", "global_z_nm"]

# Two choices forced by the R readers:
#   root_783 is a STRING: R has no uint64, so arrow returns a double and 18-digit ids round
#   silently (joins then miss).
#   Compression is SNAPPY: this project's R arrow lacks zstd, so a zstd parquet is unreadable.
SCHEMA = pa.schema([
    ("group_id", pa.uint64()), ("root_783", pa.string()),
    ("x", pa.int32()), ("y", pa.int32()), ("z", pa.int32()),
    ("z_extent", pa.int16()), ("n_voxels_16nm", pa.int32()),
    ("area_px8", pa.float32()), ("area_sum_px8", pa.float32()),
    ("equiv_diam_px8", pa.float32()), ("eccentricity", pa.float32()),
    ("mean_intensity", pa.float32()), ("contrast_mean", pa.float32()),
    ("purity", pa.float32()), ("low_purity", pa.bool_())])


def reduce_groups(df):
    """One row per group_id (a detection): its is_rep_subpixel section, plus the detection's summed area.

    The export repeats group_id once per section, and its boundary merge leaves a few group_ids with sections under
    TWO roots (BANC: 3,999 of 225,168,143; O2 file oneshots/pin_20261027_cell_audit.json). Exactly one section per group_id
    carries `is_rep_subpixel` (the largest sub-pixel area), so the detection takes THAT row's root, position and
    measurements. A group whose flagged row is not in `df` is dropped here and caught by the row-count check."""
    asum = df.groupby("group_id", sort=False)["area"].sum()
    # root_id stays uint64 throughout (never through float: 18-digit ids lose their low digits)
    big = df[df[REP].to_numpy(bool)].drop_duplicates("group_id")
    out = pd.DataFrame({
        "group_id": big.group_id.to_numpy("uint64"),
        "root_783": big.root_id.to_numpy("uint64").astype(str),
        "x": big.global_x_nm.to_numpy("int64").astype("int32"),
        "y": big.global_y_nm.to_numpy("int64").astype("int32"),
        "z": big.global_z_nm.to_numpy("int64").astype("int32"),
        "z_extent": big.z_extent.to_numpy("int16"),
        "n_voxels_16nm": big.n_voxels_16nm.to_numpy("int32"),
        "area_px8": big.area.to_numpy("float32"),
        "area_sum_px8": asum.reindex(big.group_id).to_numpy("float32"),
        "equiv_diam_px8": big.equivalent_diameter_area.to_numpy("float32"),
        "eccentricity": big.eccentricity.to_numpy("float32"),
        "mean_intensity": big.mean_intensity.to_numpy("float32"),
        "contrast_mean": big.contrast_mean.to_numpy("float32"),
        "purity": big.purity.to_numpy("float32"),
        "low_purity": big.low_purity.to_numpy("bool")})
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=None)
    # On O2 (no gcsfs): `gsutil cp` the export locally and pass it with --src.
    ap.add_argument("--src", default=None, help="a LOCAL copy of the GCS export, read instead of GCS")
    ap.add_argument("--out", default=OUT)
    A = ap.parse_args()
    OUT = A.out

    from build_fafb_cell_dcv_v2 import GCS   # one definition of the source path
    if A.src:
        print(f"reading a LOCAL copy, not GCS: {A.src} (source of record: gs://{GCS})", flush=True)
        fs, files = None, cds.export_files(A.src)
    else:
        import gcsfs
        fs = gcsfs.GCSFileSystem(token="google_default")
        files = cds.export_files(GCS, fs)
    names = pq.ParquetFile(fs.open(files[0], "rb") if fs else files[0]).schema_arrow.names
    if REP not in names:
        sys.exit(f"FATAL: {files[0]} has no {REP} column -- not the sub-pixel export")

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    w = pq.ParquetWriter(OUT, SCHEMA, compression="snappy")
    carry, seen, t0 = None, 0, time.time()
    try:
        for t, i, total in cds.iter_row_groups(files, COLS + [REP], fs):
            n_rg = total if A.limit is None else min(A.limit, total)
            if i >= n_rg:
                break
            # A detection can span row groups: hold back groups touching the last 3 z values
            # and prepend them to the next row group before reducing.
            df = t.to_pandas()
            seen += len(df)
            if carry is not None and len(carry):
                df = pd.concat([carry, df], ignore_index=True)
            if i < n_rg - 1 and len(df):
                zs = np.sort(df.z.unique())
                edge = zs[max(0, len(zs) - 3)]
                hold = df.group_id[df.z >= edge].unique()
                keep = df.group_id.isin(hold)
                carry, df = df[keep], df[~keep]
            else:
                carry = None
            if len(df):
                w.write_table(pa.Table.from_pandas(reduce_groups(df), schema=SCHEMA,
                                                   preserve_index=False))
            if i % 25 == 0 or i == n_rg - 1:
                el = time.time() - t0
                print(f"  row group {i + 1}/{n_rg}  {seen:,} rows  {el:,.0f}s", flush=True)
        if carry is not None and len(carry):
            w.write_table(pa.Table.from_pandas(reduce_groups(carry), schema=SCHEMA,
                                               preserve_index=False))
    finally:
        w.close()
    m = pq.ParquetFile(OUT).metadata
    print(f"\nwrote {os.path.relpath(OUT, REPO)}: {m.num_rows:,} detections, "
          f"{os.path.getsize(OUT) / 1e9:.2f} GB")
    # The export marks one representative section per detection (`is_rep_subpixel`); the reduction must give
    # exactly that many rows, or a detection was split across row groups (the carry) or two were merged.
    if A.limit is None:
        n_rep = sum(int(t.column(0).to_numpy(zero_copy_only=False).sum())
                    for t, _, _ in cds.iter_row_groups(files, [REP], fs))
        print(f"{REP} rows in the source: {n_rep:,}; reduced rows: {m.num_rows:,}", flush=True)
        if n_rep != m.num_rows:
            # A detection whose sections straddle row groups beyond the 3-section carry is reduced twice (the 10-27
            # boundary merge makes this commoner: 30,842 extra rows on 2026-10-28). Re-reduce exactly those
            # group_ids from every source row, and rewrite the output without their partial copies.
            import pyarrow.compute as pc
            import pyarrow.dataset as pads
            g = pq.read_table(OUT, columns=["group_id"]).column(0).to_numpy()
            u, c = np.unique(g, return_counts=True)
            dup = u[c > 1]
            print(f"split detections: {len(dup):,} group_ids written {int((c[c > 1]).sum()):,} times; re-reducing",
                  flush=True)
            src = pads.dataset(files, filesystem=fs).to_table(columns=COLS + [REP],
                                               filter=pads.field("group_id").isin(pa.array(dup, pa.uint64())))
            fixed = pa.Table.from_pandas(reduce_groups(src.to_pandas()), schema=SCHEMA, preserve_index=False)
            tmp = OUT + ".fix.tmp"
            pf_out = pq.ParquetFile(OUT)
            w = pq.ParquetWriter(tmp, SCHEMA, compression="snappy")
            dset = pa.array(dup, pa.uint64())
            for i in range(pf_out.metadata.num_row_groups):
                t = pf_out.read_row_group(i)
                w.write_table(t.filter(pc.invert(pc.is_in(t.column("group_id"), value_set=dset))))
            w.write_table(fixed)
            w.close()
            os.replace(tmp, OUT)
            m = pq.ParquetFile(OUT).metadata
            print(f"after re-reduction: {m.num_rows:,} detections", flush=True)
        # and every output root must be a root of the source (an id corrupted on the way is a NEW root)
        src_roots = set()
        for t, _, _ in cds.iter_row_groups(files, ["root_id"], fs):
            src_roots.update(np.unique(t.column(0).to_numpy()).tolist())
        out_roots = set(int(v) for v in np.unique(pq.read_table(OUT, columns=["root_783"]).column(0).to_numpy().astype(str).astype(np.uint64)))
        print(f"roots: {len(out_roots):,} in the output, {len(src_roots):,} in the source", flush=True)
        if not out_roots <= src_roots:
            sys.exit(f"FATAL: {len(out_roots - src_roots):,} output roots are not in the source -- an id was corrupted")
        if n_rep != m.num_rows:
            sys.exit(f"FATAL: {m.num_rows:,} reduced detections against {n_rep:,} {REP} rows -- the (root_id, "
                     "group_id) reduction does not match the export's own detection count")
