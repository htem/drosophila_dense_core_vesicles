#!/usr/bin/env python3
"""Producer for data/derived/presynapse/channel_arbour_rich.csv, read by cell_dcv_axon_dendrite_channel_fafb (S11).

The committed table (55ca13d6a) had no recorded producer. Its rule is in the panel's own comment
(R/figures/panels_axon_dendrite_channel.R): a type enters if it is DCV+ (above the pooled upper tertile) in its axon OR
its dendrite. Input is python/presynapse/dcv_load_channel_calibration.py's every-type table, so this runs after that script.

    python python/presynapse/channel_arbour_rich.py [--in T] [--out O] [--compare C]
"""
import argparse
import os

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", default=f"{REPO}/data/derived/presynapse/fafb_783_dcv_load_types_all.csv")
    ap.add_argument("--out", default=f"{REPO}/data/derived/presynapse/channel_arbour_rich.csv")
    ap.add_argument("--compare", help="report every difference from this table")
    a = ap.parse_args()
    t = pd.read_csv(a.inp)
    keep = t[(t.band_axon == "DCV+") | (t.band_dend == "DCV+")].copy()
    keep["family"] = np.where(keep.cell_type.astype(str).str.startswith("hDelta"), "hDelta", "other")
    # a zero dendritic load has no fold; the committed table leaves it empty (LPT31, LT51), and inf is not what the panel expects
    keep["fold_axon_over_dend"] = (keep.med_load_axon / keep.med_load_dend).replace(np.inf, np.nan)
    cols = ["cell_type", "n_neurons", "med_load_axon", "med_load_dend", "band_axon", "band_dend", "soma_dcv_density",
            "axon_channel", "family", "fold_axon_over_dend", "lo_band", "hi_band"]
    keep = keep[cols]
    keep.to_csv(a.out, index=False)
    print(f"{len(t)} types -> {len(keep)} DCV+ in axon or dendrite; {a.out}")
    if a.compare:
        c = pd.read_csv(a.compare)
        print(f"committed {len(c)} rows; only here {sorted(set(keep.cell_type) - set(c.cell_type))}; "
              f"only there {sorted(set(c.cell_type) - set(keep.cell_type))}")
        m = keep.merge(c, on="cell_type", suffixes=("", "_c"))
        for k in cols[1:]:
            x, y = m[k], m[k + "_c"]
            if pd.api.types.is_numeric_dtype(x):
                d = int((~np.isclose(x, y, rtol=1e-9, equal_nan=True)).sum())
            else:
                d = int((x.astype(str) != y.astype(str)).sum())
            print(f"  {k}: {d} of {len(m)} differ")


if __name__ == "__main__":
    main()
