#!/usr/bin/env python3
"""Per-neuron soma position (median of its own DCV detections' x/y/z) and detection count.

The detection median is used instead of the metadata `pos_*_nm`, which lies >10 um from the soma
for most neurons -- too far for the 15 um z-matching tolerances downstream. Streamed in Python
because R arrow has no exact grouped median; R/process/export_ssl_label_tables.R joins the CSV.

Input:  data/derived/dcv_appearance/<dataset>_dcv_vesicle_features.parquet
Output: data/derived/dcv_appearance/ssl_soma_positions_<dataset>.csv
    nucleus_id, root_id (int64), n_detections, soma_{x,y,z}_nm (medians),
    median_equiv_diam_px16, log10_detections (a crowding proxy that strongly predicts DCV-rich
    vs bottom-decile, so build_matched_type_pairs.py controls for it).

Usage:
    python3 python/process/build_ssl_soma_positions.py banc
    python3 python/process/build_ssl_soma_positions.py fafb
"""

from __future__ import annotations

import argparse
import os
import sys
import time

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

FEATURES = {
    "banc": "data/derived/dcv_appearance/banc_dcv_vesicle_features.parquet",
    "fafb": "data/derived/dcv_appearance/fafb_dcv_vesicle_features.parquet",
}
OUT = "data/derived/dcv_appearance/ssl_soma_positions_{dataset}.csv"

COLS = ["nucleus_id", "root_id", "x", "y", "z", "equiv_diam"]


def build(dataset: str, features_path: str, out_path: str) -> pd.DataFrame:
    """Stream the features parquet, take per-nucleus medians, write and return the table."""
    pf = pq.ParquetFile(features_path)
    n_rows, n_groups = pf.metadata.num_rows, pf.metadata.num_row_groups
    print(f"[soma_pos] {dataset}: {n_rows:,} detections in {n_groups} row groups", flush=True)

    chunks = []
    t0 = time.time()
    for gi in range(n_groups):
        tbl = pf.read_row_group(gi, columns=COLS)
        chunks.append(
            pd.DataFrame(
                {
                    # Ids stay int64: as doubles, 18-digit ids lose precision and joins miss.
                    "nucleus_id": tbl.column("nucleus_id").to_numpy().astype(np.int64),
                    "root_id": tbl.column("root_id").to_numpy().astype(np.int64),
                    "x": tbl.column("x").to_numpy().astype(np.float32),
                    "y": tbl.column("y").to_numpy().astype(np.float32),
                    "z": tbl.column("z").to_numpy().astype(np.float32),
                    "d": tbl.column("equiv_diam").to_numpy().astype(np.float32),
                }
            )
        )
        if (gi + 1) % 10 == 0 or gi + 1 == n_groups:
            print(f"[soma_pos]   row group {gi + 1}/{n_groups} "
                  f"({time.time() - t0:.0f}s)", flush=True)
    det = pd.concat(chunks, ignore_index=True)
    del chunks

    if det["nucleus_id"].dtype != np.int64:
        raise TypeError("nucleus_id is not int64 after load; refusing to write a table whose "
                        "join key has already lost precision")

    grouped = det.groupby("nucleus_id", sort=True)
    out = grouped.agg(
        root_id=("root_id", "first"),
        n_detections=("x", "size"),
        soma_x_nm=("x", "median"),
        soma_y_nm=("y", "median"),
        soma_z_nm=("z", "median"),
        median_equiv_diam_px16=("d", "median"),
    ).reset_index()

    # The crop store assumes one root_id per nucleus; warn if not (we keep the first seen).
    n_multi = int((grouped["root_id"].nunique() > 1).sum())
    if n_multi:
        print(f"[soma_pos] WARNING: {n_multi:,} nuclei carry more than one root_id; "
              "`root_id` in this table is the FIRST seen, not a unique key. Downstream "
              "joins should use nucleus_id.", file=sys.stderr, flush=True)

    out["n_detections"] = out["n_detections"].astype(np.int32)
    out["log10_detections"] = np.log10(out["n_detections"].to_numpy(dtype=np.float64))
    out["dataset"] = dataset

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    out.to_csv(out_path, index=False)
    print(f"[soma_pos] {dataset}: {len(out):,} neurons -> {out_path}", flush=True)
    print(f"[soma_pos]   detections/neuron  median {out['n_detections'].median():,.0f}  "
          f"p10 {out['n_detections'].quantile(0.10):,.0f}  "
          f"p90 {out['n_detections'].quantile(0.90):,.0f}", flush=True)
    print(f"[soma_pos]   soma z span        "
          f"{out['soma_z_nm'].min() / 1000:,.0f} - {out['soma_z_nm'].max() / 1000:,.0f} um",
          flush=True)
    return out


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("dataset", choices=sorted(FEATURES))
    p.add_argument("--features", default=None)
    p.add_argument("--out", default=None)
    args = p.parse_args(argv)

    features = args.features or FEATURES[args.dataset]
    if not os.path.exists(features):
        raise SystemExit(
            f"FATAL: {features} does not exist. It is gitignored (1.3 GB); rebuild with\n"
            f"    python3 python/process/build_dcv_vesicle_features.py {args.dataset}\n"
            "or fetch it from gs://brain-and-nerve-cord_exports/dcv/."
        )
    build(args.dataset, features, args.out or OUT.format(dataset=args.dataset))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
