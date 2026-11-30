#!/usr/bin/env python3
"""How big is a detected DCV? The size distribution, per dataset, over every detection.

Uses every detection: BANC `equiv_diam` from banc_dcv_vesicle_features.parquet, FAFB `diameter`
from fafb_783_soma_dcv_detection.feather (somatic only).

Units: both columns are in segmentation pixels whose size differs by dataset and table. Pixel to nm
conversion is done ONLY by python/common/dcv_units.py; never multiply by an EM resolution here (that gives
a plausible wrong number, not an error).

Two caveats for quoting the result:
  * The low tail is censored: when p1 == p5 it is the segmenter's minimum object size, not a
    biological minimum, so 5-95% is the widest interval worth quoting. Flagged per row.
  * BANC and FAFB medians differ (different detectors and tables); quote BANC for a size range.

    python3 python/dcv_appearance/dcv_diameter_summary.py
Output (tracked, tiny): data/derived/dcv_appearance/dcv_diameter_summary.csv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from common.dcv_units import diam_nm_col  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent.parent
OUT = ROOT / "data/derived/dcv_appearance/dcv_diameter_summary.csv"
PCTS = [1, 5, 25, 50, 75, 95, 99]

SOURCES = {
    "banc": (ROOT / "data/derived/dcv_appearance/banc_dcv_vesicle_features.parquet", "equiv_diam", "soma+cell"),
    "fafb": (ROOT / "data/fafb/fafb_783_soma_dcv_detection.feather", "diameter", "soma"),
}


def _values(path: Path, col: str) -> np.ndarray:
    """Every finite value of `col`, streamed so a 51M-row parquet does not need to fit twice."""
    if path.suffix == ".parquet":
        import pyarrow.parquet as pq

        pf = pq.ParquetFile(path)
        parts = []
        for batch in pf.iter_batches(batch_size=2_000_000, columns=[col]):
            a = np.asarray(batch.column(col), dtype="float32")
            parts.append(a[np.isfinite(a)])
        return np.concatenate(parts)
    import pyarrow.feather as ft

    a = np.asarray(ft.read_table(path, columns=[col], memory_map=True).column(col), dtype="float32")
    return a[np.isfinite(a)]


def main() -> None:
    rows = []
    for dataset, (path, col, scope) in SOURCES.items():
        if not path.exists():
            print(f"SKIPPED {dataset}: {path} absent -- row omitted, NOT estimated.")
            continue
        px = _values(path, col)
        nm = diam_nm_col(px, dataset, col)
        q = dict(zip(PCTS, np.percentile(nm, PCTS)))
        # p1 == p5 means the low tail is a detector floor, not a biological minimum
        censored = bool(np.isclose(q[1], q[5]))
        rows.append(
            dict(
                dataset=dataset,
                scope=scope,
                n=len(px),
                **{f"p{p}_nm": round(float(q[p]), 1) for p in PCTS},
                mean_nm=round(float(nm.mean()), 1),
                low_tail_censored=censored,
                floor_nm=round(float(q[1]), 1) if censored else None,
                seg_res_nm=diam_nm_col(1.0, dataset, col),
            )
        )
        note = (
            f"  low tail CENSORED at {q[1]:.1f} nm (p1 == p5): a detector floor, not a minimum."
            if censored
            else "  low tail not censored."
        )
        print(f"{dataset}: n={len(px):,}  median {q[50]:.1f} nm  IQR {q[25]:.0f}-{q[75]:.0f}  "
              f"5-95% {q[5]:.0f}-{q[95]:.0f}\n{note}")

    if not rows:
        raise SystemExit("dcv_diameter_summary: no source table found -- nothing written.")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(OUT, index=False)
    print(f"\nwrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
