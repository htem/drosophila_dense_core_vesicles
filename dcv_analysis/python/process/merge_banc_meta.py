#!/usr/bin/env python3
"""Build data/banc/banc_888_meta.feather from the Dataverse and GCS copies of the BANC v888 meta.

The Dataverse copy is the base, because it fills `side` for every neuron. The GCS copy (2026-08-21)
leaves `side` blank for 14,901 neurons, but it labels 18 ENXXX226 motor neurons as spiracle motor
neurons, which the Dataverse copy does not. Those labels are taken from GCS.

This script stops if the two copies differ in any other way, so a change at either source cannot
pass unnoticed. It can be retired once bancpipeline publishes one copy that has both.

    python3 python/process/merge_banc_meta.py
"""
import os
import sys

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.feather as feather

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from fetch import fetch_data

ID_COLUMN = "banc_888_id"
# Columns taken from GCS wherever the two copies differ, with the number of neurons expected to change.
FROM_GCS = {"cell_class": 18, "body_part_effector": 18, "peripheral_target_type": 18, "cell_function": 18}
# Columns kept from Dataverse wherever the two copies differ, with the expected number of differences.
# `hemilineage`: one neuron, LB7__prim on Dataverse and the less specific putative_primary on GCS.
FROM_DATAVERSE = {"side": 14901, "hemilineage": 1}
OUTPUT = os.path.join(fetch_data.REPO, "data", "banc", "banc_888_meta.feather")


def differing(left, right):
    """Return a boolean array, true where two columns differ; nulls count as equal to nulls."""
    left = pc.fill_null(left.cast(pa.string()), "")
    right = pc.fill_null(right.cast(pa.string()), "")
    return pc.not_equal(left, right)


def is_current():
    """Return true if the merged file exists and has both what Dataverse and what GCS contribute."""
    if not os.path.exists(OUTPUT):
        return False
    table = feather.read_table(OUTPUT, columns=["side", "cell_class"])
    spiracle = pc.sum(pc.equal(table["cell_class"], "spiracle_motor_neuron")).as_py() or 0
    return table["side"].null_count == 0 and spiracle == FROM_GCS["cell_class"]


def main():
    """Fetch both copies, check that they differ only as expected, and write the merged table."""
    if is_current():
        print(f"ok       {os.path.basename(OUTPUT)}")
        return
    rows = fetch_data.read_table()
    paths = {}
    for name in ("banc_888_meta_dataverse.feather", "banc_888_meta_gcs.feather"):
        paths[name] = fetch_data.fetch(rows[name])  # the copy actually found, which may be under data_root
    dataverse = feather.read_table(paths["banc_888_meta_dataverse.feather"])
    gcs = feather.read_table(paths["banc_888_meta_gcs.feather"])

    if sorted(dataverse.column_names) != sorted(gcs.column_names) or dataverse.num_rows != gcs.num_rows:
        sys.exit("merge_banc_meta: the two copies no longer share their columns and rows.")
    # Put GCS in Dataverse's row order.
    order = pc.index_in(dataverse[ID_COLUMN].combine_chunks(), value_set=gcs[ID_COLUMN].combine_chunks())
    if order.null_count:
        sys.exit("merge_banc_meta: the two copies no longer hold the same neurons.")
    gcs = gcs.take(order)

    merged = dataverse
    for name in dataverse.column_names:
        changed = differing(dataverse[name].combine_chunks(), gcs[name].combine_chunks())
        count = pc.sum(changed).as_py() or 0
        expected = FROM_GCS.get(name, FROM_DATAVERSE.get(name, 0))
        if count != expected:
            sys.exit(f"merge_banc_meta: {name} differs on {count} neurons, expected {expected}. "
                     "Check what changed at the source before updating this script.")
        if name in FROM_GCS:
            column = pc.if_else(changed, gcs[name].combine_chunks(), dataverse[name].combine_chunks())
            merged = merged.set_column(merged.column_names.index(name), name, column)
    os.makedirs(os.path.dirname(OUTPUT), exist_ok=True)
    feather.write_feather(merged, OUTPUT + ".partial", compression="lz4")
    os.replace(OUTPUT + ".partial", OUTPUT)
    print(f"wrote {OUTPUT}: {merged.num_rows} neurons, {sum(FROM_GCS.values()) // len(FROM_GCS)} labels from GCS")


if __name__ == "__main__":
    main()
