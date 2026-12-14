#!/usr/bin/env python3
"""Which BANC efferent (motor, visceral/circulatory) neurons make outputs inside the CNS?

An efferent's normal targets (muscle, gut, corpora) lie outside the volume, so every output edge in
the edgelist is a CNS output; no location filter is needed. Connections need >= 5 synapses, as
elsewhere in figure 5. Soma DCV density is attached from the BANC soma parquet.

Inputs: data/banc/banc_888_annotations_cache.feather, banc_888_edgelist_simple_v3.feather,
banc_888_soma_dcv_density_scores_v2.parquet. Output: data/derived/influence/efferent_cns_output.csv.

    python3 python/influence/efferent_cns_output.py
"""
import os
import pyarrow.feather as fe
import pandas as pd
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

MIN_SYN = 5
ANN = "data/banc/banc_888_annotations_cache.feather"
EL = "data/banc/banc_888_edgelist_simple_v3.feather"
PARQ = "data/banc/banc_888_soma_dcv_density_scores_v2.parquet"   # uint64 ids, read as text
OUT = "data/derived/influence/efferent_cns_output.csv"
# BANC's ascending_visceral_circulatory folds into visceral_circulatory (project convention).
EFFERENT = {"motor", "visceral_circulatory", "ascending_visceral_circulatory"}


def main():
    for p in (ANN, EL):
        if not os.path.exists(p):
            raise SystemExit(f"{p} absent -- BANC cache; nothing is substituted for it.")
    ann = fe.read_table(ANN).to_pandas()
    ann["root_id"] = ann["root_id"].astype(str)
    eff = ann[ann["super_class"].isin(EFFERENT)].copy()
    eff["class_folded"] = eff["super_class"].replace(
        {"ascending_visceral_circulatory": "visceral_circulatory"})

    el = fe.read_table(pinned_input(EL), columns=["pre", "post", "count"]).to_pandas()
    el["pre"] = el["pre"].astype(str)
    el = el[el["count"] >= MIN_SYN]
    out = el.groupby("pre")["count"].agg(cns_output_syn="sum", cns_partners="size")

    d = eff.set_index("root_id").join(out).fillna({"cns_output_syn": 0, "cns_partners": 0})
    d["cns_output_syn"] = d["cns_output_syn"].astype(int)
    d["cns_partners"] = d["cns_partners"].astype(int)

    # soma DCV, joined on nucleus_id -- the loaders drop some efferents, so read the parquet directly
    if os.path.exists(PARQ):
        import pyarrow.parquet as pq
        p = pq.read_table(PARQ, columns=["nucleus_id", "dcv_density_score"]).to_pandas()
        p["nucleus_id"] = p["nucleus_id"].astype(str)
        d = d.reset_index().assign(nucleus_id=lambda x: x["nucleus_id"].astype(str)) \
             .merge(p, on="nucleus_id", how="left").set_index("root_id")
    else:
        d["dcv_density_score"] = pd.NA
        print("NOTE: soma DCV parquet absent -- the DCV column is empty, not imputed.")

    n = len(d)
    print(f"BANC efferents: {n:,}  ({d['class_folded'].value_counts().to_dict()})")
    for thr in (1, 10, 50, 100):
        k = int((d["cns_output_syn"] >= thr).sum())
        print(f"  >= {thr:>3} CNS output synapses (connections >= {MIN_SYN}): {k:>4}  ({100*k/n:.1f}%)")
    print(f"  median efferent CNS output synapses: {d['cns_output_syn'].median():.0f}")

    top = d.sort_values("cns_output_syn", ascending=False).head(12)
    print("\ntop efferents by CNS output:")
    for _, r in top.iterrows():
        print(f"   {str(r['cell_type'])[:26]:<26} {r['class_folded'][:20]:<20} "
              f"{r['cns_output_syn']:>5} syn  {r['cns_partners']:>3} partners")

    d.reset_index()[["root_id", "nucleus_id", "cell_type", "class_folded", "region",
                     "cns_output_syn", "cns_partners", "dcv_density_score"]].to_csv(OUT, index=False)
    print(f"\nwrote {OUT} ({n} rows)")


if __name__ == "__main__":
    main()
