#!/usr/bin/env python3
"""Cell types in the two figure 2 network populations (2026-11-29, NP-DCV definition audit). Runs on O2 (the inputs are the final
run's training tables, too large for the laptop).
  contrastive  the label-free network's population: fig2_final3/redirect/<ds>/rows.parquet, column ctype (the set behind rd_types_<ds>)
  supervised   the supervised network's population: fig2_final3/pop/<ds>/rows.parquet, column ctype (the set behind
               sup_population_types_<ds>)
Writes one row per cell type in either population: dataset, cell_type, n_neurons_contrastive, n_neurons_supervised,
in_contrastive, in_supervised. numbers.R joins it to data/derived/dcv_rich_call_changes_np_vs_all.csv (the DCV-rich calls on NP-DCV
and on all-DCV soma density, written by R/process/compute_threshold.R).
Usage (O2): python network_population_types.py <out.csv> [<fig2_final3 root>]"""
import sys
import pandas as pd

OUT = sys.argv[1]
ROOT = sys.argv[2] if len(sys.argv) > 2 else "/n/data1/hms/neurobio/wilson/dcv_ssl/fig2_final3"
rows = []
for ds in ("banc", "fafb"):
    per = {}
    for pop, sub in (("contrastive", "redirect"), ("supervised", "pop")):
        r = pd.read_parquet(f"{ROOT}/{sub}/{ds}/rows.parquet", columns=["root_id", "ctype"]).dropna(subset=["ctype"])
        r["root_id"] = r.root_id.astype(str)
        per[pop] = r.drop_duplicates(["root_id", "ctype"]).groupby("ctype").size().rename(f"n_neurons_{pop}")
        print(f"{ds} {pop}: {r.root_id.nunique():,} neurons, {r.ctype.nunique():,} cell types", flush=True)
    t = pd.concat(per.values(), axis=1).fillna(0).astype(int).rename_axis("cell_type").reset_index()
    t.insert(0, "dataset", ds)
    t["in_contrastive"] = t.n_neurons_contrastive > 0
    t["in_supervised"] = t.n_neurons_supervised > 0
    rows.append(t)
out = pd.concat(rows, ignore_index=True).sort_values(["dataset", "cell_type"])
out.to_csv(OUT, index=False)
print(out.groupby("dataset")[["in_contrastive", "in_supervised"]].sum())
