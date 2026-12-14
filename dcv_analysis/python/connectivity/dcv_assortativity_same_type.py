#!/usr/bin/env python3
"""Figure 6a sensitivity: is the excess of connections among DCV-rich neurons carried by pairs of the SAME cell type?

Neurons of one cell type share a DCV bracket and often interconnect, so they could stand in for wiring between
DCV-rich cell types; this control measures how much of the excess they carry.

The 8 x 8 DCV-percentile wiring matrix (BANC intrinsic neurons, brackets from
data/derived/dcv_appearance/banc_intrinsic_dcv_brackets.csv) is rebuilt from the local neuron-to-neuron edge list, and observed /
expected is computed twice: over all ordered pairs, and with pairs of the same annotated cell type removed from both
the observed and the expected counts. Expectation here is the ANALYTIC DEGREE NULL (the `global` row of
data/derived/connectivity/assortativity_matrix_nulls.csv): E[i, j] = out-synapses of bracket i x in-synapses of bracket j / N,
minus, for the second arm, the same product summed within each cell type. The edge list has no neuropil, so this is
not the published neuropil-preserving null (python/connectivity/dcv_assortativity_nulls.py, which needs the full connection table);
it measures how much of the diagonal same-type pairs carry, which does not depend on the null's stratification.
The script checks that its all-pairs diagonal agrees with the stored `global` null to within 10%.

    python python/connectivity/dcv_assortativity_same_type.py
Writes: data/derived/connectivity/assortativity_same_type.csv (one row per bracket pair)
"""
import os, sys
import numpy as np, pandas as pd, pyarrow.ipc as ipc
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ORDER = ["<1st", "1-5", "5-25", "25-50", "50-75", "75-95", "95-99", ">99"]
EDGES = os.path.join(REPO, "data", "banc", "banc_888_edgelist_simple_v3.feather")
BRACKETS = os.path.join(REPO, "data", "derived", "dcv_appearance", "banc_intrinsic_dcv_brackets.csv")
ANN = os.path.join(REPO, "data", "banc", "banc_888_annotations_cache.feather")
NULLS = os.path.join(REPO, "data", "derived", "connectivity", "assortativity_matrix_nulls.csv")
OUT = os.path.join(REPO, "data", "derived", "connectivity", "assortativity_same_type.csv")


def main():
    for p in (EDGES, BRACKETS, ANN, NULLS):
        if not os.path.exists(p): sys.exit(f"missing {p}")
    br = pd.read_csv(BRACKETS, dtype={"root_id": str}).set_index("root_id").bracket
    bi = {b: i for i, b in enumerate(ORDER)}
    ann = pd.read_feather(ANN, columns=["root_id", "cell_type"]); ann["root_id"] = ann.root_id.astype(str)
    ct = ann.drop_duplicates("root_id").set_index("root_id").cell_type.astype("string")
    ct = ct.where(ct.notna() & (ct.str.len() > 0))
    e = ipc.open_file(pinned_input(EDGES)).read_all().select(["pre", "post", "count"]).to_pandas()
    e["pre"] = e.pre.astype(str); e["post"] = e.post.astype(str)
    e = e[e.pre.isin(br.index) & e.post.isin(br.index) & (e.pre != e.post)]
    e = e.assign(bp=e.pre.map(br).map(bi), bq=e.post.map(br).map(bi), tp=e.pre.map(ct), tq=e.post.map(ct))
    same = (e.tp == e.tq).fillna(False).to_numpy(bool)
    N = e["count"].sum()
    nodes = pd.DataFrame({"b": br.map(bi), "t": ct.reindex(br.index).values}, index=br.index)
    nodes["out"] = e.groupby("pre")["count"].sum().reindex(nodes.index).fillna(0)
    nodes["inn"] = e.groupby("post")["count"].sum().reindex(nodes.index).fillna(0)
    ob = nodes.groupby("b").out.sum().reindex(range(8)).to_numpy(); ib = nodes.groupby("b").inn.sum().reindex(range(8)).to_numpy()
    O_all = np.zeros((8, 8)); np.add.at(O_all, (e.bp.to_numpy(), e.bq.to_numpy()), e["count"].to_numpy())
    O_diff = np.zeros((8, 8)); d = e[~same]; np.add.at(O_diff, (d.bp.to_numpy(), d.bq.to_numpy()), d["count"].to_numpy())
    E_all = np.outer(ob, ib) / N
    nt = nodes[nodes.t.notna()]
    A = nt.pivot_table(index="t", columns="b", values="out", aggfunc="sum", fill_value=0).reindex(columns=range(8), fill_value=0)
    B = nt.pivot_table(index="t", columns="b", values="inn", aggfunc="sum", fill_value=0).reindex(columns=range(8), fill_value=0)
    E_diff = E_all - (A.to_numpy().T @ B.to_numpy()) / N
    ref = pd.read_csv(NULLS); ref = ref[ref.null == "global"].set_index(["pre_bracket", "post_bracket"]).oe
    rows = []
    for i, a in enumerate(ORDER):
        for j, b in enumerate(ORDER):
            rows.append(dict(pre_bracket=a, post_bracket=b, observed_all=O_all[i, j], expected_all=E_all[i, j], oe_all=O_all[i, j] / E_all[i, j],
                             observed_diff_type=O_diff[i, j], expected_diff_type=E_diff[i, j], oe_diff_type=O_diff[i, j] / E_diff[i, j],
                             same_type_share_observed=1 - O_diff[i, j] / O_all[i, j], oe_global_stored=ref.get((a, b), np.nan)))
    t = pd.DataFrame(rows)
    dg = t[t.pre_bracket == t.post_bracket]
    dev = (dg.oe_all / dg.oe_global_stored - 1).abs().max()
    if not dev < 0.10: sys.exit(f"all-pairs diagonal departs from the stored global null by {dev:.1%} -- refusing to write {OUT}")
    t.to_csv(OUT, index=False)
    print(dg[["pre_bracket", "oe_all", "oe_diff_type", "same_type_share_observed", "oe_global_stored"]].round(3).to_string(index=False))
    print(f"neurons {len(br):,}; connections {len(e):,}; synapses {int(N):,}; same-type share of synapses {e.loc[same, 'count'].sum() / N:.3f}; max diagonal departure from stored null {dev:.1%}")


if __name__ == "__main__":
    main()
