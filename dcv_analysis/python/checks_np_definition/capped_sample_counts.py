#!/usr/bin/env python3
"""Per-neuron counts of the capped triage sample on the f3r cohort (2026-11-29, NP-DCV definition audit). Runs on O2 after
check1_prep_det.py (an O2 cluster job), which writes work/<ds>_det3.parquet: one row per detection of the capped triage sample (up to 256
DCVs per neuron) on the DCV-rich-type neurons of data/derived/f3r_pools_cohort.csv, with flags tri_np (the triage network calls it
NP) and core3_np (outside the metric classes enriched in DCV-poor neurons).
Writes one row per neuron: dataset, id, n_capped, n_tri_np, n_core3_np. Every cohort neuron with a capped sample is kept (not only
those whose band geometry could be measured, which is the narrower set in check1_per_neuron.csv.gz).
Usage (O2, from the checks dir): python capped_sample_counts.py <out.csv.gz> [<work dir>]"""
import sys
import pandas as pd

OUT = sys.argv[1]
WORK = sys.argv[2] if len(sys.argv) > 2 else "work"
rows = []
for ds in ("banc", "fafb"):
    d = pd.read_parquet(f"{WORK}/{ds}_det3.parquet", columns=["root", "tri_np", "core3_np"])
    g = d.groupby(d.root.astype(str)).agg(n_capped=("tri_np", "size"), n_tri_np=("tri_np", "sum"), n_core3_np=("core3_np", "sum"))
    g = g.rename_axis("id").reset_index(); g.insert(0, "dataset", ds)
    print(f"{ds}: {len(g):,} neurons, {g.n_capped.sum():,} capped DCVs, triage-NP share {g.n_tri_np.sum() / g.n_capped.sum():.4f}", flush=True)
    rows.append(g)
pd.concat(rows, ignore_index=True).to_csv(OUT, index=False)
