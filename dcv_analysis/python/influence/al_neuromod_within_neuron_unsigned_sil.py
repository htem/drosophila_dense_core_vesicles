#!/usr/bin/env python3
"""Lateral horn vs Kenyon cell departure, computed within each readout neuron, unsigned operator only.

Every sensory channel outside the one stimulated is silenced in the sweeps this reads, so these values
carry the `_sil` suffix and must not be compared with an unsilenced number.

For each antennal-lobe modulator (receptor-side `_rcp` forms excluded, because under silencing they act
only in their own channel) three statistics are taken per readout neuron and averaged over the neurons of
each readout class:
  gain x1.3416, rank departure  = 1 - Spearman(channel ranks of |influence| before, after)
  gain x1.3416, share moved     = 1/2 sum |change in that neuron's share of |influence| across channels|
  tau x3, rank departure        = 1 - Spearman(channel ranks of half-maximum latency before, after)

The combined table data/derived/influence/al_neuromod_lhon_vs_kc_within_neuron_sil.csv (python/influence/al_neuromod_within_neuron_sil.py)
holds these rows and the signed ones. This table is its unsigned part, computed independently.

Input:  handoff/f6_sweeps22_unsigned_sil.npz (python/influence/al_neuromod_sweeps_sil.py)
Output: data/derived/influence/al_neuromod_lhon_vs_kc_within_neuron_unsigned_sil.csv

Run from anywhere; compares with the committed table and writes only with --write:
  python3 python/influence/al_neuromod_within_neuron_unsigned_sil.py [--repo <checkout holding the data>] [--write]
"""
import argparse
import os

import numpy as np
import pandas as pd

GAIN_LEVEL = 1.3416
TAU_LEVEL = 3.0
TABLE = "data/derived/influence/al_neuromod_lhon_vs_kc_within_neuron_unsigned_sil.csv"
SWEEPS = "handoff/f6_sweeps22_unsigned_sil.npz"


def rank_departure_within_neuron(before, after):
    """1 - Spearman between channel ranks, per neuron (row), averaged over neurons with any variation."""
    usable = ((before.std(1) > 0) & (after.std(1) > 0)
              & np.isfinite(before).all(1) & np.isfinite(after).all(1))
    ranks_before = before[usable].argsort(1).argsort(1)
    ranks_after = after[usable].argsort(1).argsort(1)
    n_channels = before.shape[1]
    spearman = 1 - 6 * ((ranks_before - ranks_after) ** 2).sum(1) / (n_channels * (n_channels ** 2 - 1))
    return float(1 - spearman.mean())


def share_moved_within_neuron(before, after):
    """Half the summed absolute change in each neuron's share of influence across channels, averaged."""
    share_before = before / np.maximum(before.sum(1, keepdims=True), 1e-300)
    share_after = after / np.maximum(after.sum(1, keepdims=True), 1e-300)
    return float(0.5 * np.abs(share_before - share_after).sum(1).mean())


def build_table(sweeps):
    """One row per knob, statistic and modulator, in the column order the combined table uses."""
    is_kenyon_cell = sweeps["is_kc"].astype(bool)
    readouts = {"kc": is_kenyon_cell, "lhon": ~is_kenyon_cell}
    all_modulators = [str(m) for m in sweeps["mods"]]
    # n_set is the number of neurons the manipulation acts on.
    set_size = dict(zip(all_modulators, [int(x) for x in sweeps["n_set"]]))
    base_influence, base_latency = np.abs(sweeps["XB"]), sweeps["LB"]

    rows = []
    for modulator in [m for m in all_modulators if not m.endswith("_rcp")]:
        gained = np.abs(sweeps[f"amp_{modulator}_{GAIN_LEVEL}"])
        slowed = sweeps[f"lat_{modulator}_{TAU_LEVEL}"]
        measures = [
            ("gain", "rank departure", GAIN_LEVEL, rank_departure_within_neuron, base_influence, gained),
            ("gain", "share moved", GAIN_LEVEL, share_moved_within_neuron, base_influence, gained),
            ("time constant", "rank departure", TAU_LEVEL, rank_departure_within_neuron, base_latency, slowed),
        ]
        for knob, statistic, level, measure, before, after in measures:
            value = {name: measure(before[mask], after[mask]) for name, mask in readouts.items()}
            rows.append(dict(knob=knob, statistic=statistic, modulator=modulator, kc=value["kc"],
                             lhon=value["lhon"], n_set=set_size[modulator],
                             kc_over_lhon=value["kc"] / value["lhon"], level=level, basis="unsigned",
                             silenced=True, aggregation="within neuron, mean over readout neurons"))
    return pd.DataFrame(rows)


def compare_with_committed(new_table, committed_path):
    """Print row counts per group first, then the largest difference in each numeric column."""
    committed = pd.read_csv(committed_path)
    keys = ["knob", "statistic", "modulator"]
    print("rows: committed %d, regenerated %d" % (len(committed), len(new_table)))
    print("rows per knob and statistic, committed vs regenerated:")
    print(pd.concat([committed.groupby(keys[:2]).size().rename("committed"),
                     new_table.groupby(keys[:2]).size().rename("regenerated")], axis=1).to_string())
    merged = committed.merge(new_table, on=keys, how="outer", suffixes=("_committed", "_new"), indicator=True)
    print("key match:", merged["_merge"].value_counts().to_dict())
    for column in ["kc", "lhon", "kc_over_lhon", "level", "n_set"]:
        difference = (merged[column + "_committed"] - merged[column + "_new"]).abs()
        print("  %-14s max |difference| %.3g, rows differing by > 1e-12: %d of %d"
              % (column, difference.max(), (difference > 1e-12).sum(), len(merged)))


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--repo", default=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
                        help="checkout that holds handoff/ and data/derived/")
    parser.add_argument("--write", action="store_true", help="overwrite the committed table")
    arguments = parser.parse_args()

    sweeps = np.load(os.path.join(arguments.repo, SWEEPS), allow_pickle=True)
    table = build_table(sweeps)
    output_path = os.path.join(arguments.repo, TABLE)
    if os.path.exists(output_path):
        compare_with_committed(table, output_path)
    if arguments.write:
        table.to_csv(output_path, index=False)
        print("wrote", output_path)


if __name__ == "__main__":
    main()
