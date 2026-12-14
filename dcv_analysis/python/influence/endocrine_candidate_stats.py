#!/usr/bin/env python3
"""Per-cell-type BANC soma DCV density x CNS output: the points of the endocrine-candidate scatter.

Writes the measurements only; the thresholds that call a candidate are not chosen here. Mean and median
are both written for both axes because which one the cut uses is an open decision. The console prints
spot-checks against values read off the mock-up.

The DCV axis follows the paper's soma-density rules (log space, cell-type call, soma exclusions): afferent neurons (flow == "afferent",
SLP444 excepted as in banc_load_meta.R) have their soma score set to NA before grouping, because their somata
are outside the volume; the type value dcv_median is the median of the type's POSITIVE soma densities, the exact
statistic R/process/compute_threshold.R fits banc_threshold on (`med`), so it can be compared with that cut;
dcv_mean is the GEOMETRIC mean (log space) of the same positive densities. n_neurons counts those neurons.
Out: data/derived/influence/endocrine_candidate_stats.csv.   Run from the repo root: python3 python/influence/endocrine_candidate_stats.py
"""
import os
import numpy as np
import pandas as pd
import pyarrow.feather as fe
import pyarrow.parquet as pq
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

MIN_SYN = 5
ANN = "data/banc/banc_888_annotations_cache.feather"
EL = "data/banc/banc_888_edgelist_simple_v3.feather"
# THE PAPER'S SOMA SCORE: the v2 file, which is what compute_threshold.R fits on, so densities and cuts come from
# the same export.
PARQ = "data/banc/banc_888_soma_dcv_density_scores_v2.parquet"
OUT = "data/derived/influence/endocrine_candidate_stats.csv"
# NP share per neuron: the DCV-rich cut is on soma NP-DCV density = soma density x NP share
NP_SHARE = "data/derived/dcv_calls/np_dcv_soma_density_banc.csv.gz"


def main():
    for p in (ANN, EL, PARQ, NP_SHARE):
        if not os.path.exists(p):
            raise SystemExit(f"{p} absent -- BANC cache; nothing is substituted for it.")
    ann = fe.read_table(ANN).to_pandas()
    ann["root_id"] = ann["root_id"].astype(str)
    ann["nucleus_id"] = ann["nucleus_id"].astype(str)

    dcv = pq.read_table(PARQ, columns=["nucleus_id", "dcv_density_score"]).to_pandas()
    dcv["nucleus_id"] = dcv["nucleus_id"].astype(str)   # uint64 -> text directly, never through float
    # v2 lists a nucleus shared by two roots twice; keep the max, as banc_load_meta.R does
    dcv = dcv.sort_values("dcv_density_score", ascending=False).drop_duplicates("nucleus_id")
    npd = pd.read_csv(NP_SHARE, usecols=["nucleus_id", "np_share"], dtype={"nucleus_id": str})
    npd = npd.drop_duplicates("nucleus_id")
    dcv = dcv.merge(npd, on="nucleus_id", how="left")
    miss = dcv["np_share"].isna() & dcv["dcv_density_score"].gt(0)
    if miss.any():
        print(f"WARNING: {int(miss.sum()):,} of {int(dcv['dcv_density_score'].gt(0).sum()):,} scored somata have no NP share "
              f"in {NP_SHARE} -> NP-DCV density NA")
    dcv["np_dcv_density"] = dcv["dcv_density_score"] * dcv["np_share"]

    el = fe.read_table(pinned_input(EL), columns=["pre", "post", "count"]).to_pandas()
    el["pre"] = el["pre"].astype(str)
    # The output axis is the UNTHRESHOLDED edgelist partner count (the annotation's output_connections is
    # wrong; e.g. cL21 has 0 there but 4,126 edgelist partners). It best matches the
    # mock-up scatter; the >= 5-synapse count is right only for the synapse-level tables, and at
    # >= 5 the endocrine cells have ~0 partners.
    out_all = el.groupby("pre")["count"].agg(out_connections="size", out_synapses="sum")
    el5 = el[el["count"] >= MIN_SYN]
    out5 = el5.groupby("pre")["count"].agg(edge_connections="size", edge_synapses="sum")
    out = out_all.join(out5, how="outer")

    d = ann.merge(dcv, on="nucleus_id", how="left").set_index("root_id").join(out)
    # An afferent neuron's soma is outside the volume, so its soma score is NA-ed (as banc_load_meta.R
    # does); SLP444 is a BANC annotation error (central-brain neuron with an in-volume soma).
    aff = d["flow"].eq("afferent") & ~d["cell_type"].eq("SLP444")
    print(f"afferent neurons with a soma score NA-ed: {int((aff & d['dcv_density_score'].notna()).sum()):,}")
    d.loc[aff, "dcv_density_score"] = np.nan
    # Rule 16: compute_threshold.R takes the median over positive densities only; zeros have no log.
    d.loc[d["dcv_density_score"] <= 0, "dcv_density_score"] = np.nan
    d.loc[d["dcv_density_score"].isna() | (d["np_dcv_density"] <= 0), "np_dcv_density"] = np.nan
    d["log_np_dcv"] = np.log(d["np_dcv_density"])
    d["log_dcv"] = np.log(d["dcv_density_score"])
    d["output_connections"] = d["output_connections"].fillna(0)  # BANC's column; unreliable
    for c in ("out_connections", "out_synapses", "edge_connections", "edge_synapses"):
        d[c] = d[c].fillna(0)
    d = d[d["cell_type"].notna() & d["dcv_density_score"].notna()]
    d["ganglion"] = np.where(d["region"].eq("ventral_nerve_cord"), "cord", "brain")

    g = d.groupby(["cell_type", "ganglion", "super_class"]).agg(
        n_neurons=("dcv_density_score", "size"),
        dcv_median=("dcv_density_score", "median"), log_dcv_mean=("log_dcv", "mean"),
        # the DCV-rich call's metric (soma NP-DCV density): compare THESE with the threshold, never dcv_*
        np_dcv_median=("np_dcv_density", "median"), log_np_dcv_mean=("log_np_dcv", "mean"),
        # THE AXIS: unthresholded edgelist partner count.
        out_conn_mean=("out_connections", "mean"), out_conn_median=("out_connections", "median"),
        out_syn_mean=("out_synapses", "mean"), out_syn_median=("out_synapses", "median"),
        # the >= 5-synapse readings, used by the synapse-level tables
        edge_conn_mean=("edge_connections", "mean"), edge_conn_median=("edge_connections", "median"),
        edge_syn_mean=("edge_synapses", "mean"), edge_syn_median=("edge_synapses", "median"),
        # BANC's own column, kept only so the discrepancy stays visible. Do not plot it.
        annotation_output_connections=("output_connections", "mean"),
    ).reset_index()
    g.insert(g.columns.get_loc("dcv_median"), "dcv_mean", np.exp(g.pop("log_dcv_mean")))   # geometric mean
    g.insert(g.columns.get_loc("np_dcv_median"), "np_dcv_mean", np.exp(g.pop("log_np_dcv_mean")))
    g["is_visceral_circulatory"] = g["super_class"].isin(
        ["visceral_circulatory", "ascending_visceral_circulatory"])
    g = g.sort_values("dcv_mean", ascending=False)

    print(f"cell types with a soma DCV score: {len(g):,} "
          f"({(g.ganglion=='brain').sum()} brain, {(g.ganglion=='cord').sum()} cord)")
    print("\nx-axis check against positions read off the mock's brain scatter:")
    for ct, mx in [("CB2748", 3), ("m_NSC_DMS", 7), ("m_NSC_DILP", 8), ("SEZ_NSC_Hugin", 5),
                   ("m_NSC_DH44", 21), ("l_NSC_CRZ", 33)]:
        r = g[g.cell_type.eq(ct)]
        if r.empty:
            continue
        print(f"   {ct:<16} ours {float(r.iloc[0]['out_conn_mean']):6.1f}  mock ~{mx:<4} "
              f"(annotation column would say {float(r.iloc[0]['annotation_output_connections']):.0f})")
    print("\nspot-check of the geometric-mean dcv_density_score against the mock-up's (arithmetic) y axis:")
    for ct, mock in [("CB2748", 0.175), ("m_NSC_DMS", 0.154), ("m_NSC_DILP", 0.140),
                     ("SEZ_NSC_Hugin", 0.132), ("CB0878", 0.131), ("l_NSC_CRZ", 0.095),
                     ("m_NSC_DH44", 0.067), ("EN27X010", 0.096)]:
        r = g[g.cell_type.eq(ct)]
        if r.empty:
            print(f"   {ct:<16} NOT FOUND"); continue
        v = float(r.iloc[0]["dcv_mean"])
        print(f"   {ct:<16} ours {v:.4f}  mock {mock:.3f}  "
              f"{'MATCH' if abs(v - mock) < 0.001 else 'differs'}")

    g.to_csv(OUT, index=False)
    print(f"\nwrote {OUT} ({len(g)} rows)")


if __name__ == "__main__":
    main()
