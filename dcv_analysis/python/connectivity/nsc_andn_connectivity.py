#!/usr/bin/env python3
"""Direct ascending/descending (AN/DN) -> neuroendocrine connectivity in BANC, by cell type.

Behind the "shared axis of neuroendocrine control" claim and its bar charts
(mock-up panels 3.4/3.5). One long table with the synapse count and both
denominators: share of the target type's total input, and share of the source type's total output.
Edges below MIN_SYN (the mock-up's threshold) are dropped; prints a spot-check of target
totals against the mock-up chart.

Input  data/banc/banc_888_annotations_cache.feather, data/banc/banc_888_edgelist_simple_v3.feather
Output data/derived/connectivity/nsc_andn_connectivity.csv
Run    python3 python/connectivity/nsc_andn_connectivity.py
"""
import os
import numpy as np
import pyarrow.feather as fe
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

MIN_SYN = 5
ANN = "data/banc/banc_888_annotations_cache.feather"
EL = "data/banc/banc_888_edgelist_simple_v3.feather"
OUT = "data/derived/connectivity/nsc_andn_connectivity.csv"
SOURCE = {"ascending", "descending"}


def main():
    for p in (ANN, EL):
        if not os.path.exists(p):
            raise SystemExit(f"{p} absent -- BANC cache; nothing is substituted for it.")
    ann = fe.read_table(ANN).to_pandas()
    ann["root_id"] = ann["root_id"].astype(str)
    el = fe.read_table(pinned_input(EL), columns=["pre", "post", "count"]).to_pandas()
    el["pre"] = el["pre"].astype(str)
    el["post"] = el["post"].astype(str)
    el = el[el["count"] >= MIN_SYN]

    meta = ann.set_index("root_id")[["cell_type", "super_class", "region"]]
    e = el.join(meta.add_prefix("pre_"), on="pre").join(meta.add_prefix("post_"), on="post")

    # target denominator = ALL its input, so take the total BEFORE filtering to AN/DN sources
    tgt = e[e["post_super_class"].eq("visceral_circulatory") & e["post_cell_type"].notna()]
    total_in = tgt.groupby("post_cell_type")["count"].sum().rename("target_total_input_syn")

    sl = tgt[tgt["pre_super_class"].isin(SOURCE) & tgt["pre_cell_type"].notna()]
    # source denominator = its whole CNS output
    src_out = e[e["pre_cell_type"].notna()].groupby("pre_cell_type")["count"].sum() \
               .rename("source_total_output_syn")

    d = (sl.groupby(["pre_cell_type", "pre_super_class", "post_cell_type", "post_region"])["count"]
           .sum().reset_index().rename(columns={"count": "syn"}))
    d = d.join(total_in, on="post_cell_type").join(src_out, on="pre_cell_type")
    d["share_of_target_input"] = d["syn"] / d["target_total_input_syn"]
    d["share_of_source_output"] = d["syn"] / d["source_total_output_syn"]
    d["target_ganglion"] = np.where(d["post_region"].eq("ventral_nerve_cord"), "cord", "brain")
    d = d.sort_values("syn", ascending=False)

    print(f"AN/DN -> neuroendocrine edges (>= {MIN_SYN} syn): {len(d):,} type pairs")
    print(f"  source types: {d['pre_cell_type'].nunique()}  "
          f"({d[d.pre_super_class=='ascending']['pre_cell_type'].nunique()} ascending, "
          f"{d[d.pre_super_class=='descending']['pre_cell_type'].nunique()} descending)")
    print(f"  target types: {d['post_cell_type'].nunique()} "
          f"({d[d.target_ganglion=='brain']['post_cell_type'].nunique()} brain, "
          f"{d[d.target_ganglion=='cord']['post_cell_type'].nunique()} cord)")

    print("\nspot-check against the collaborator's printed bar totals:")
    for ct, mock in [("SEZ_NSC_Hugin", 223), ("SEZ_NSC_CAPA", 943), ("l_NSC_ITP", 67),
                     ("m_NSC_DMS", 1488), ("CB2748", 91), ("EN27X010", 1306),
                     ("l_NSC_CRZ", 1187), ("m_NSC_DILP", 7233)]:
        got = total_in.get(ct)
        if got is None:
            print(f"   {ct:<16} NOT FOUND"); continue
        print(f"   {ct:<16} ours {int(got):>6}  mock {mock:>6}  "
              f"{'MATCH' if int(got) == mock else 'differs'}")

    d.to_csv(OUT, index=False)
    print(f"\nwrote {OUT} ({len(d)} rows)")


if __name__ == "__main__":
    main()
