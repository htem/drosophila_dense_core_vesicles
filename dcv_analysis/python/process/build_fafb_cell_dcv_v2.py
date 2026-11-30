#!/usr/bin/env python3
"""FAFB whole-cell DCV v2: per-neuron aggregate streamed from GCS.

The export is the SUB-PIXEL whole-cell export (GCS path in python/common/cell_dcv_source.py; the plain
reannot_v2 export is no longer read). It has one row per 2D SECTION of a detection; the 3D detection
is recovered by grouping on `group_id`, so raw row counts are section counts, not
detection counts. Each detection is measured at its is_rep_subpixel section (largest
sub-pixel area); area, equivalent_diameter_area and eccentricity are the sub-pixel values (the 16 nm
binary-mask values are crop_<name>). --src takes a local file, a folder of parts or the deposit's
<stem>_partNN.parquet parts.
Streamed, not downloaded (~19 GB); the per-detection table is built separately
(build_fafb_cell_dcv_v2_detections.py).

Writes: data/fafb/fafb_783_cell_dcv_v2_per_neuron.parquet
Run   : python3 python/process/build_fafb_cell_dcv_v2.py            [--limit N] [--src LOCAL]
"""
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import argparse
import os
import sys
import time

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from common import cell_dcv_source as cds  # noqa: E402

# Export: KMD's reannot_v2 whole-cell run, sub-pixel re-measure. Also imported by build_fafb_cell_dcv_v2_detections.py.
GCS = cds.whole_cell_gcs("fafb")
OUT = os.path.join(REPO, "data", "fafb", "fafb_783_cell_dcv_v2_per_neuron.parquet")

# Only the columns the aggregate needs.
COLS = ["group_id", "root_id", "z", "z_extent", "area", "equivalent_diameter_area",
        "eccentricity", "mean_intensity", "contrast_mean", "n_voxels_16nm", "purity",
        "low_purity", cds.REP_SUBPIXEL]


def largest_section(df):
    """One row per 3D detection: its is_rep_subpixel section (the section of greatest sub-pixel area)."""
    return df[df[cds.REP_SUBPIXEL].to_numpy(bool)]


def stream_groups(limit=None, log=sys.stderr, src=None):
    """Yield per-3D-detection frames, row group by row group.

    The file is ordered by z, so a detection can straddle a row-group boundary: groups touching
    the row group's last z values are carried into the next one rather than reduced.
    """
    if src:
        fs, files = None, cds.export_files(src)
    else:
        import gcsfs
        fs = gcsfs.GCSFileSystem(token="google_default")
        files = cds.export_files(GCS, fs)
    carry = None
    t0 = time.time()
    seen = 0
    for t, i, total in cds.iter_row_groups(files, COLS, fs):
        n_rg = total if limit is None else min(limit, total)
        if i >= n_rg:
            break
        df = t.to_pandas()
        seen += len(df)
        if carry is not None and len(carry):
            df = pd.concat([carry, df], ignore_index=True)
        if i < n_rg - 1 and len(df):
            # Hold the last three z values (z_extent reaches 5, so a group can span the cut without
            # owning the maximum z). This leaves a measured ~0.003% over-count of 3D detections
            # (the file's z order is not strict across shards); accepted, as it moves no quoted
            # number. An exact count would need a sort-by-group pass on O2.
            zs = np.sort(df.z.unique())
            edge = zs[max(0, len(zs) - 3)]
            hold = df.group_id[df.z >= edge].unique()
            keep = df.group_id.isin(hold)
            carry, df = df[keep], df[~keep]
        else:
            carry = None
        if len(df):
            yield largest_section(df)
        if i % 25 == 0 or i == n_rg - 1:
            el = time.time() - t0
            print(f"  row group {i + 1}/{n_rg}  {seen:,} rows  {el:,.0f}s"
                  f"  ({seen / max(el, 1e-9) / 1e6:.2f}M rows/s)", file=log, flush=True)
    if carry is not None and len(carry):
        yield largest_section(carry)


def aggregate(limit=None, src=None):
    """Per-neuron counts and morphology summaries, one row per root_id (as a string)."""
    parts = []
    for g in stream_groups(limit, src=src):
        g = g.assign(_n=1)
        parts.append(g.groupby("root_id", sort=False).agg(
            dcv_count_v2=("_n", "sum"),
            sections=("z_extent", "sum"),
            multi_section=("z_extent", lambda s: int((s > 1).sum())),
            voxels_16nm=("n_voxels_16nm", "sum"),
            area_sum=("area", "sum"),
            area_med=("area", "median"),
            diam_med=("equivalent_diameter_area", "median"),
            ecc_med=("eccentricity", "median"),
            intensity_med=("mean_intensity", "median"),
            contrast_med=("contrast_mean", "median"),
            purity_mean=("purity", "mean"),
            low_purity_n=("low_purity", "sum")))
    if not parts:
        raise SystemExit("no rows read")
    a = pd.concat(parts)
    # A neuron spans chunks: sums add; "medians" are count-weighted means of per-chunk medians
    # (an approximation).
    out = a.groupby(level=0).apply(lambda d: pd.Series({
        "dcv_count_v2": d.dcv_count_v2.sum(),
        "sections": d.sections.sum(),
        "multi_section": d.multi_section.sum(),
        "voxels_16nm": d.voxels_16nm.sum(),
        "area_sum": d.area_sum.sum(),
        "area_med": np.average(d.area_med, weights=d.dcv_count_v2),
        "diam_med": np.average(d.diam_med, weights=d.dcv_count_v2),
        "ecc_med": np.average(d.ecc_med, weights=d.dcv_count_v2),
        "intensity_med": np.average(d.intensity_med, weights=d.dcv_count_v2),
        "contrast_med": np.average(d.contrast_med, weights=d.dcv_count_v2),
        "purity_mean": np.average(d.purity_mean, weights=d.dcv_count_v2),
        "low_purity_n": d.low_purity_n.sum()}))
    out.index.name = "root_id"
    out = out.reset_index()
    out["root_id"] = out.root_id.astype("uint64").astype(str)   # 18 digits: CHARACTER, always
    for c in ("dcv_count_v2", "sections", "multi_section", "voxels_16nm", "low_purity_n"):
        out[c] = out[c].astype("int64")
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=None, help="row groups to read (a smoke test)")
    ap.add_argument("--src", default=None, help="a LOCAL copy of the export (file, folder or _partNN parts)")
    A = ap.parse_args()

    v2 = aggregate(A.limit, A.src)
    # Check the total against the export's is_rep_subpixel count (one row per DCV in the
    # _subpixel export).
    CATALOGUE_3D = 211_439_033
    tot = int(v2.dcv_count_v2.sum())
    if A.limit is None and tot != CATALOGUE_3D:
        print(f"WARNING 3D detection count {tot:,} disagrees with the catalogue's "
              f"{CATALOGUE_3D:,} by {tot - CATALOGUE_3D:+,} "
              f"({100 * (tot - CATALOGUE_3D) / CATALOGUE_3D:+.4f}%) -- suspect a missing part "
              f"file or a truncated read, not the data.", file=sys.stderr)
    print(f"\nv2: {len(v2):,} neurons, {v2.dcv_count_v2.sum():,} 3D detections, "
          f"{v2.sections.sum():,} 2D sections "
          f"({v2.sections.sum() / max(v2.dcv_count_v2.sum(), 1):.3f} sections per detection)")
    print(f"    low-purity detections: {v2.low_purity_n.sum():,} "
          f"({100 * v2.low_purity_n.sum() / max(v2.dcv_count_v2.sum(), 1):.3f}%)")
    if A.limit is None:
        os.makedirs(os.path.dirname(OUT), exist_ok=True)
        v2.to_parquet(OUT, index=False)
        print("wrote", os.path.relpath(OUT, REPO))
