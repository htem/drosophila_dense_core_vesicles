"""
count_soma_dcvs.py

How many somata carry a DCV score, and how many DCVs were found in them, per region.

THE UNIT IS THE 3D DETECTION, not the 2D one. The soma coordinate tables are ONE ROW PER
2D SECTION of a vesicle; `group_id` is the 3D object those sections belong to. Counting
rows therefore overcounts by the mean z-extent (roughly 1.5x), which is the mistake this
script exists to avoid. A detection is one distinct (nucleus_id, group_id) pair --
nucleus_id is in the key because group_id is only guaranteed unique within its own
inference shard, so two somata can in principle carry the same id.

REGION COMES FROM THE NEURON METADATA, joined on the dataset's own neuron id. Somata whose
id does not resolve are reported as `unassigned` rather than dropped, so the regional
counts always sum to the total: a quiet drop here would look like a smaller brain.

    python3 scripts/count_soma_dcvs.py                 # both datasets
    python3 scripts/count_soma_dcvs.py --dataset banc
    python3 scripts/count_soma_dcvs.py --out results/soma_dcv_counts.csv

Reads ~64M (FAFB) and ~87M (BANC) rows of two uint64 columns, streamed by row group;
peak memory is a few GB and a full run is a handful of minutes.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # eval/
ROOT = os.path.dirname(HERE)

DATASETS = {
    "fafb": dict(
        label="FAFB",
        coords=f"{ROOT}/outputs/metadata/fafb/fafb_783_soma_dcv_coordinates_enriched_metrics_reannot_v2.parquet",
        scores=f"{ROOT}/outputs/metadata/fafb/fafb_783_soma_dcv_density_scores_reannot_v2.parquet",
        meta=f"{ROOT}/groundtruth/fafb/data_files/fafb_783_meta.feather",
        idc="fafb_783_id"),
    "banc": dict(
        label="BANC",
        coords=f"{ROOT}/outputs/metadata/banc/banc_888_soma_dcv_coordinates_enriched_metrics_v2.parquet",
        scores=f"{ROOT}/outputs/metadata/banc/banc_888_soma_dcv_density_scores_v2.parquet",
        meta=f"{ROOT}/groundtruth/banc/data_files/banc_888_meta.feather",
        idc="banc_888_id"),
}

#: how the metadata's `region` rolls up for reporting. BANC's nerve cord is reported on its
#: own because the paper quotes it separately; the two brain regions are summed into
#: "brain" as well, since "brain" there means central brain + optic lobe.
BRAIN = {"central_brain", "optic_lobe"}


def detections_per_soma(path, chunk_groups=12):
    """-> Series nucleus_id -> number of distinct 3D detections.

    Streams row groups and keeps only the distinct (nucleus, group) pairs seen so far.
    De-duplicating per chunk first keeps the working set near the number of DISTINCT
    detections (tens of millions) rather than the number of rows.
    """
    f = pq.ParquetFile(path)
    seen = []
    n_rows = 0
    for start in range(0, f.metadata.num_row_groups, chunk_groups):
        idx = list(range(start, min(start + chunk_groups, f.metadata.num_row_groups)))
        t = f.read_row_groups(idx, columns=["nucleus_id", "group_id"])
        n_rows += t.num_rows
        d = t.to_pandas()
        seen.append(d.drop_duplicates())
        if len(seen) > 8:                      # periodic compaction
            seen = [pd.concat(seen, ignore_index=True).drop_duplicates()]
        print(f"    {n_rows:,} rows read", end="\r", flush=True)
    d = pd.concat(seen, ignore_index=True).drop_duplicates()
    print(f"    {n_rows:,} rows -> {len(d):,} distinct 3D detections", flush=True)
    return d.groupby("nucleus_id").size()


def run(key, args):
    c = DATASETS[key]
    print(f"\n=== {c['label']}")
    per_soma = detections_per_soma(c["coords"])

    # the scored population: one row per soma in the density-score table
    sc = pd.read_parquet(c["scores"], columns=["nucleus_id", c["idc"], "dcv_density_score"])
    sc["nucleus_id"] = sc.nucleus_id.astype("uint64")

    m = pd.read_feather(c["meta"], columns=[c["idc"], "region"])
    # Cast ids to STRING before joining. These are uint64; pandas merges uint64 against
    # int64 through float64, which silently fans rows out -- it turned 153k BANC somata
    # into 478k "matches" once already.
    m[c["idc"]] = m[c["idc"]].astype("uint64").astype(str)
    sc[c["idc"]] = sc[c["idc"]].astype("uint64").astype(str)
    d = sc.merge(m.drop_duplicates(c["idc"]), on=c["idc"], how="left")
    d["region"] = d.region.fillna("unassigned")
    d["dcvs"] = d.nucleus_id.map(per_soma).fillna(0).astype("int64")

    scored = int(d.dcv_density_score.notna().sum())
    print(f"  somata in the score table : {len(d):,}")
    print(f"  with a density score      : {scored:,}")
    print(f"  with at least one DCV     : {int((d.dcvs > 0).sum()):,}")
    print(f"  3D detections, total      : {int(d.dcvs.sum()):,}")

    g = (d.groupby("region")
           .agg(somata=("nucleus_id", "size"), dcvs=("dcvs", "sum"))
           .sort_values("dcvs", ascending=False))
    print("\n  by region:")
    for r, row in g.iterrows():
        print(f"    {r:20s} {int(row.somata):>9,} somata   {int(row.dcvs):>14,} DCVs")
    brain = int(g.dcvs[g.index.isin(BRAIN)].sum())
    print(f"    {'-> brain (cb + ol)':20s} {'':>9s}   {brain:>14,} DCVs")

    out = g.reset_index()
    out.insert(0, "dataset", c["label"])
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dataset", choices=sorted(DATASETS), action="append",
                   help="default: both")
    p.add_argument("--out", default=None, help="write the per-region table to this CSV")
    a = p.parse_args()
    for k in (a.dataset or sorted(DATASETS)):
        if not os.path.exists(DATASETS[k]["coords"]):
            sys.exit(f"missing {DATASETS[k]['coords']}")
    rows = [run(k, a) for k in (a.dataset or sorted(DATASETS))]
    if a.out:
        pd.concat(rows, ignore_index=True).to_csv(a.out, index=False)
        print(f"\nwrote {a.out}")


if __name__ == "__main__":
    main()
