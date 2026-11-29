#!/usr/bin/env python3
"""Per-neuron FAFB cell-DCV aggregate, the table `fafb_load_meta.R` joins as `dcv_count`.

Sums the one-row-per-3D-detection table per neuron. Reads the as-exported
`..._detections_all.parquet`, never the NP-filtered one: R/startup/np_carveout.R removes the
non-NP kinds, and doing it here too would remove them twice.

`cell_dcv_area_sum_px8_v2` is the sum of each detection's LARGEST-SECTION area (`area_px8`), as
the original was -- not `area_sum_px8`, which sums every section and reads about 6% higher.

Writes: data/fafb/fafb_783_cell_dcv_v2_agg.csv
Run   : python3 python/process/build_fafb_cell_dcv_v2_agg.py
"""
import os
import sys

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC = os.path.join(REPO, "data", "fafb", "fafb_783_cell_dcv_v2_detections_all.parquet")
OUT = os.path.join(REPO, "data", "fafb", "fafb_783_cell_dcv_v2_agg.csv")
NAMES = {"root_783_count": "cell_dcv_n_v2", "area_px8_sum": "cell_dcv_area_sum_px8_v2",
         "n_voxels_16nm_sum": "cell_dcv_voxels_16nm_v2", "low_purity_sum": "cell_dcv_low_purity_n_v2"}

if __name__ == "__main__":
    src, out = (sys.argv[1], sys.argv[2]) if len(sys.argv) == 3 else (SRC, OUT)
    if not os.path.exists(src):
        sys.exit(f"{src} absent -- build it with python3 python/process/build_fafb_cell_dcv_v2_detections.py")
    pf = pq.ParquetFile(src)
    parts = []
    for i in range(pf.metadata.num_row_groups):
        t = pf.read_row_group(i, columns=["root_783", "area_px8", "n_voxels_16nm", "low_purity"])
        parts.append(t.group_by("root_783").aggregate(
            [("root_783", "count"), ("area_px8", "sum"), ("n_voxels_16nm", "sum"), ("low_purity", "sum")]))
    # a neuron spans many row groups, so the per-group partial sums are summed again
    a = pa.concat_tables(parts).to_pandas().groupby("root_783").sum().reset_index()
    a = a.rename(columns=NAMES)[["root_783"] + list(NAMES.values())]
    if a.cell_dcv_n_v2.sum() != pf.metadata.num_rows:
        sys.exit(f"aggregate counts {a.cell_dcv_n_v2.sum():,} detections, the source has "
                 f"{pf.metadata.num_rows:,} rows")
    a.to_csv(out, index=False)
    print(f"wrote {os.path.relpath(out, REPO)}: {len(a):,} neurons, {a.cell_dcv_n_v2.sum():,} detections")
