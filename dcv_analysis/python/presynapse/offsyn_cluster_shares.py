#!/usr/bin/env python3
"""Figure 3 extrasynaptic-cluster shares, per neuron and per cell type, from the a5 cluster detector.

The input of cell_dcv_cluster_share_by_type_fafb and cell_dcv_cargo_location_exemplars_fafb
(R/figures/panels_within_neuron_placement.R). The geodesic 5 um perisomatic cut alone misses a big soma, whose dense
DCVs would then count as clustered arbour cargo, so the a5 detector also drops DCVs and cable within SOMA_EUC_UM of the
soma centre.

Rules, unchanged from the old tables (checked 2026-11-01: the old type table is exactly the per-neuron median over
cell types with >= 3 neurons in the 4,111-neuron detector cohort, for n, hot_index and ext_frac):
  hot_index = clustered DCVs / arbour DCVs           (a5 `hot_index`)
  frac_extra = DCVs > 1 um from every own presynapse / arbour DCVs   (a5 n_pool / n_arbour)
  excess = hot_share - hot_share_cal_elig: the clustered share of the OFF-SYNAPSE pool minus the same share when that
    pool is re-placed on the neuron's own eligible cable at its observed calibre dependence (a5 `cal_elig` null);
    the per-neuron effect size behind "clustered beyond chance" (ASB 2026-11-01: lead with excess over null).
  per type: median over neurons, types with >= 3 neurons; `pos` = share of the type's neurons with excess > 0.
truncation_risk and known_peptidergic are TYPE annotations, independent of the soma rule.
known_peptidergic = the type, or its cell type with a connectivity suffix `_x` stripped, carries any known_peptides in
data/fafb/fafb_783_peptide_map.csv. It is read from that map for every type, so the panel follows the current ground
truth (ASB 2026-11-05: cM09, Treese et al. 2026, is the only type that differs from fig4_type_phenotypes.csv).
truncation_risk is DERIVED for every type from data/fafb/fafb_783_meta.feather: True when the type's majority FAFB
super_class is one whose cable leaves the brain volume (AXON_LEAVES: motor, visceral_circulatory,
endocrine; sensory, which is axon-only; and, because FAFB is brain-only, descending and ascending). 3 of 844 types
are flagged.

    python3 python/presynapse/offsyn_cluster_shares.py [--suffix _somafix] [--out-dir data/derived]
"""
import argparse
import os
import re
import sys

import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RV = os.path.join(REPO, "data/derived")
MIN_N = 3
META = os.path.join(REPO, "data", "fafb", "fafb_783_meta.feather")
PEPMAP = os.path.join(REPO, "data", "fafb", "fafb_783_peptide_map.csv")
# ASB 2026-11-19: cable leaves the volume for motor, visceral_circulatory and endocrine types in both datasets; sensory
# neurons are axon-only in both; descending and ascending leave only the FAFB brain volume. FAFB has no "endocrine"
# super_class (kept for the rule's sake) but does have sensory_ascending / sensory_descending.
AXON_LEAVES = {"motor", "visceral_circulatory", "endocrine", "sensory", "sensory_ascending", "sensory_descending",
               "descending", "ascending"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--suffix", default="_somafix")
    ap.add_argument("--out-dir", default=RV, help="where the two output tables are written")
    a = ap.parse_args()
    src = os.path.join(RV, f"presynapse/offsyn_cluster_null_per_neuron{a.suffix}.csv")
    c = pd.read_csv(src, dtype={"root_783": str})
    c = c[c.hot_index.notna() & (c.n_arbour > 0)].copy()
    c["frac_extra"] = c.n_pool / c.n_arbour
    c["excess"] = c.hot_share - c.hot_share_cal_elig
    per = c[["root_783", "cell_type", "n_arbour", "n_pool", "n_hot", "frac_extra", "hot_index",
             "hot_share", "hot_share_cal_elig", "excess"]]
    g = per.groupby("cell_type").agg(n_neurons=("hot_index", "size"), ext_frac=("frac_extra", "median"),
                                     hot_index=("hot_index", "median"), hot_share=("hot_share", "median"),
                                     null_share=("hot_share_cal_elig", "median"), excess=("excess", "median"),
                                     pos=("excess", lambda x: float((x > 0).mean()))).reset_index()
    g = g[g.n_neurons >= MIN_N]
    # truncation_risk: the type's majority super_class has an axon that leaves the brain volume
    sc = pd.read_feather(META, columns=["cell_type", "super_class"]).dropna()
    sc = sc.groupby("cell_type").super_class.agg(lambda x: x.mode().iloc[0])
    no_meta = ~g.cell_type.isin(sc.index)
    if no_meta.any():
        print(f"WARNING: {int(no_meta.sum())} types have no super_class in {os.path.basename(META)}; "
              f"truncation_risk set False for them: {', '.join(g.cell_type[no_meta].head(10))}", file=sys.stderr)
    g["truncation_risk"] = g.cell_type.map(lambda t: sc.get(t, "") in AXON_LEAVES).astype(object)
    print(f"truncation_risk True for {int(g.truncation_risk.sum())} of {len(g)} types "
          f"(majority super_class in {sorted(AXON_LEAVES)})")
    pm = pd.read_csv(PEPMAP)
    pep = set(pm.cell_type[pm.known_peptides.notna()])
    base = lambda t: re.sub(r"_[a-z]$", "", t)
    g["known_peptidergic"] = g.cell_type.map(
        lambda t: any(x.strip() in pep or base(x.strip()) in pep for x in t.split(",")))
    per.to_csv(os.path.join(a.out_dir, "offsyn_cluster_shares_per_neuron.csv"), index=False)
    g.to_csv(os.path.join(a.out_dir, "presynapse/offsyn_cluster_shares_by_type.csv"), index=False)
    print(f"{len(per)} neurons, {len(g)} types (>= {MIN_N} neurons) from {os.path.basename(src)}")
    for t in ["l_NSC_CRZ", "l-LNv", "SMP588", "EPG", "FS4A"]:
        r = g[g.cell_type == t]
        if len(r):
            print(f"  {t:10s} n={int(r.n_neurons.iloc[0])} away={r.ext_frac.iloc[0]:.3f} "
                  f"clustered={r.hot_index.iloc[0]:.3f} excess over null={r.excess.iloc[0]:+.3f}")
    print(f"neurons with excess > 0: {(per.excess > 0).mean():.3f}; median neuron excess {per.excess.median():.3f}; "
          f"median type excess {g.excess.median():.3f}")


if __name__ == "__main__":
    main()
