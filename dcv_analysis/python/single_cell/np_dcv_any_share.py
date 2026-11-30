"""Share of neurons with at least one (and at least k) neuropeptidergic DCVs, for the manuscript Summary.

The denominator is every row of each dataset's meta table except glia, so a neuron absent from the flags counts as
having none. Glia are reported beside it because their rate bounds what a single detection can mean.
Inputs come from O2 script np_dcv_any_per_neuron.py; pass the directory holding them.
    python3 python/single_cell/np_dcv_any_share.py <dir>
"""
import csv
import os
import sys

import pyarrow as pa
import pyarrow.feather as feather
import pyarrow.parquet as pq

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(REPO, "data", "derived", "single_cell", "np_dcv_any_share.csv")
DATASETS = [("banc", "data/banc/banc_888_meta.feather", "banc_888_id"),
            ("fafb", "data/fafb/fafb_783_meta.feather", "fafb_783_id")]

rows = []
for dataset, meta_file, id_column in DATASETS:
    meta = feather.read_table(os.path.join(REPO, meta_file)).select([id_column, "super_class"]).to_pandas()
    meta[id_column] = meta[id_column].astype(str).str.replace(r"\.0$", "", regex=True)  # ids joined as text
    per_neuron = pq.read_table(os.path.join(sys.argv[1], f"np_any_{dataset}.parquet"))
    per_neuron = per_neuron.set_column(0, "root_id", per_neuron["root_id"].cast(pa.string())).to_pandas()
    joined = meta.merge(per_neuron, left_on=id_column, right_on="root_id", how="left")
    if joined.root_id.notna().mean() < 0.9:
        raise SystemExit(f"{dataset}: only {joined.root_id.notna().mean():.1%} of neurons joined; check the id cast")
    joined["n_np"] = joined.n_np.fillna(0)
    for group, cells in [("neurons", joined[joined.super_class != "glia"]), ("glia", joined[joined.super_class == "glia"])]:
        rows.append({"dataset": dataset, "group": group, "n": len(cells),
                     "n_with_np_dcv": int((cells.n_np >= 1).sum()),
                     "pct_with_np_dcv": round(100 * (cells.n_np >= 1).mean(), 2),
                     "pct_with_10_np_dcvs": round(100 * (cells.n_np >= 10).mean(), 2),
                     # Minimum counts 2-5, so numbers.R can quote the share at the count where detector error alone
                     # becomes unlikely (k from the soma precision rows), beside the glia rate at the same k.
                     **{f"pct_with_{k}_np_dcvs": round(100 * (cells.n_np >= k).mean(), 2) for k in (2, 3, 4, 5)},
                     "median_np_dcvs": float(cells.n_np.median())})
with open(OUT, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
for row in rows:
    print(row)
