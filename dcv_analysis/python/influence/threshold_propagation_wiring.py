#!/usr/bin/env python3
"""Threshold propagation (a), step 2 of 3: does DCV-rich -> DCV-rich wiring enrichment survive a threshold shift?

Review 2026-10-19. Figure 6a bins BANC intrinsic neurons by soma-DCV percentile, so the panel itself has no
threshold. The claim a threshold could move is the DCV-rich -> DCV-rich enrichment. This collapses the same
synapses into DCV-rich / not and recomputes observed over expected at each threshold scenario
(data/derived/influence/threshold_propagation_scenarios.csv), with Figure 6a's region-controlled expectation, unchanged:

    p_k[j] = share of synapses in neuropil k whose POST is in group j
    c[i,k] = synapses from a group-i PRE that land in neuropil k
    E[i,j] = sum_k c[i,k] p_k[j]                 (python/connectivity/dcv_percentile_connectivity.py)

computed for the whole CNS and within each region (both partners that region's intrinsic neurons).

Two labellings, because Figure 6a is per neuron and DCV-rich is per cell type:
  type    the paper's DCV-rich call: the neuron's cell-type MEDIAN above the cut. Untyped neurons (about a quarter
          of intrinsic neurons) cannot be called and are dropped from O and E alike.
  neuron  the neuron's own density above the cut, every neuron in Figure 6a's set.
Also a sweep over cuts (for the supplementary panel) and the bracket edges (75th/95th/99th percentile) as a
check against the published bracket matrix.

SYNAPSE SET: the Dataverse v888 v2 table (doi:10.7910/DVN/7WTH1N), extracted by
python/connectivity/dcv_assortativity_extract_synapses.py -- 17.7M synapses, against 19.2M in the GCS copy the published
matrix was streamed from (unreachable from this machine; see data/derived/A4_track_assortativity.json).

    python python/influence/threshold_propagation_wiring.py <DIR with banc_intrinsic_synapses.parquet + bracket_index.csv>
-> data/derived/influence/threshold_propagation_wiring.csv, data/derived/threshold_propagation_wiring_sweep.csv
"""
import os, sys
import numpy as np, pandas as pd, pyarrow.parquet as pq

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
work = sys.argv[1]
syn = pq.read_table(os.path.join(work, "banc_intrinsic_synapses.parquet"), columns=["pre", "post", "neuropil"])
pre = syn["pre"].to_numpy(); post = syn["post"].to_numpy(); npl = syn["neuropil"].to_numpy().astype(np.int64)
K = int(npl.max()) + 1
idx = pd.read_csv(os.path.join(work, "bracket_index.csv"), dtype={"root_id": str})
lab = pd.read_csv(os.path.join(REPO, "data/derived", "influence/threshold_propagation_wiring_labels.csv"), dtype={"root_id": str})
lab = idx[["idx", "root_id"]].merge(lab, on="root_id", how="left").sort_values("idx")
assert (lab["idx"].to_numpy() == np.arange(len(lab))).all() and lab["density"].notna().mean() > 0.99
dens = lab["density"].to_numpy(); tmed = lab["type_median"].to_numpy(); region = lab["region"].fillna("").to_numpy()
sc = pd.read_csv(os.path.join(REPO, "data/derived", "influence/threshold_propagation_scenarios.csv"))
print(f"{len(pre):,} synapses, {len(lab):,} neurons, {K} neuropil codes", flush=True)

groups = {"whole CNS": np.ones(len(pre), bool)}
for r in ["optic lobe", "central brain", "ventral nerve cord"]:
    groups[r] = (region[pre] == r) & (region[post] == r)


gsyn = {g: (pre[gm], post[gm], npl[gm]) for g, gm in groups.items()}   # per-group synapse arrays, cut once


def oe(rich, valid, g):
    """O and E for the 2x2 (rich / not) among synapses whose pre and post are both valid, within group g."""
    p_, q_, k_ = gsyn[g]
    m = valid[p_] & valid[q_]
    a = rich[p_[m]].astype(np.int64); b = rich[q_[m]].astype(np.int64); k = k_[m]
    c = np.bincount(a * K + k, minlength=2 * K).reshape(2, K).astype(float)    # synapses from group-i pre in neuropil k
    pk = np.bincount(k * 2 + b, minlength=2 * K).reshape(K, 2).astype(float)   # synapses in k by post group
    tot = pk.sum(1, keepdims=True); tot[tot == 0] = 1; pk = pk / tot
    E = c @ pk
    O = np.bincount(a * 2 + b, minlength=4).reshape(2, 2).astype(float)
    return O, E, int(m.sum()), 0


rows = []
def record(kind, scenario, cut, rich, valid):
    """Append one row per group: observed/expected for each rich/not pair under labelling `rich`."""
    for g in groups:
        O, E, n, nr = oe(rich, valid, g)
        rows.append(dict(labelling=kind, scenario=scenario, cut=cut, group=g, n_synapses=n,
                         n_neurons_valid=int(valid.sum()), n_neurons_rich=int((rich & valid).sum()),
                         frac_neurons_rich=float((rich & valid).sum() / valid.sum()),
                         O_rr=O[1, 1], E_rr=E[1, 1], oe_rr=O[1, 1] / E[1, 1],
                         oe_rp=O[1, 0] / E[1, 0], oe_pr=O[0, 1] / E[0, 1], oe_pp=O[0, 0] / E[0, 0],
                         share_syn_rr=O[1, 1] / n))

typed = ~np.isnan(tmed); allv = np.ones(len(lab), bool)
for _, s in sc.iterrows():
    record("type", s.scenario, s.banc_cut, typed & (np.nan_to_num(tmed) > s.banc_cut), typed)
    record("neuron", s.scenario, s.banc_cut, dens > s.banc_cut, allv)
for p in [75, 95, 99]:
    q = np.quantile(dens, p / 100)
    record("neuron_bracket_edge", f">={p}th pctile", q, dens > q, allv)
out = pd.DataFrame(rows)
out.to_csv(os.path.join(REPO, "data/derived", "influence/threshold_propagation_wiring.csv"), index=False)
print(out[out.group == "whole CNS"][["labelling", "scenario", "cut", "frac_neurons_rich", "O_rr", "oe_rr", "oe_pp"]].to_string())

rows = []
for cut in np.geomspace(0.003, 0.02, 25):
    record("type", "sweep", cut, typed & (np.nan_to_num(tmed) > cut), typed)
    record("neuron", "sweep", cut, dens > cut, allv)
pd.DataFrame(rows).to_csv(os.path.join(REPO, "data/derived", "threshold_propagation_wiring_sweep.csv"), index=False)
print("done")
