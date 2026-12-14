#!/usr/bin/env python3
"""How many sensor -> intrinsic -> effector paths does BANC hold, and how many pass through a
DCV-rich intrinsic cell type? (the Results' "XXX paths ... of which XXX%".)

Unit = the CELL-TYPE triple (the text's examples are types, and neuron counts are dominated by a
few large sensory populations); the neuron-level count is printed for scale.
Edges >= MIN_SYN synapses (at >= 1 nearly every interneuron is one hop from a sensor).
SENSOR = sensory super_class or afferent flow; EFFECTOR = motor or visceral_circulatory (incl.
ascending_visceral_circulatory); INTRINSIC = everything else.
DCV-rich = type median soma NP-DCV density (soma DCV score x the neuron's NP share) >= the BANC NP cut
(data/thresholds/peptidergic_threshold.json `banc`, fitted on soma_np_dcv_density; >= 2 scored neurons), with the
background rate over intrinsic types reported beside it as an enrichment.
Writes data/derived/influence/sensor_intrinsic_effector_{paths,summary}.csv.

    python3 python/influence/sensor_intrinsic_effector_paths.py
"""
import os
import numpy as np
import pandas as pd
import pyarrow.feather as fe
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

MIN_SYN = 5
ANN = "data/banc/banc_888_annotations_cache.feather"
EL = "data/banc/banc_888_edgelist_simple_v3.feather"
OUT = "data/derived/influence/sensor_intrinsic_effector_paths.csv"
THR_JSON = "data/thresholds/peptidergic_threshold.json"
NP_SHARE = "data/derived/dcv_calls/np_dcv_soma_density_banc.csv.gz"   # per-nucleus NP share (O2 script fig2_final/triage/np_soma_density.py)

SENSORY = ("sensory", "sensory_ascending")
EFFECTOR = ("motor", "visceral_circulatory", "ascending_visceral_circulatory")


def main():
    for p in (ANN, EL):
        if not os.path.exists(p):
            raise SystemExit(f"{p} absent -- BANC cache; nothing is substituted for it.")
    ann = fe.read_table(ANN, columns=["root_id", "cell_type", "super_class", "flow"]).to_pandas()
    ann["root_id"] = ann["root_id"].astype(str)
    ann = ann[ann["cell_type"].notna() & (ann["cell_type"] != "")]

    role = np.where(ann["super_class"].isin(SENSORY) | (ann["flow"] == "afferent"), "sensor",
            np.where(ann["super_class"].isin(EFFECTOR), "effector", "intrinsic"))
    ann["role"] = role

    el = fe.read_table(pinned_input(EL), columns=["pre", "post", "count"]).to_pandas()
    el["pre"] = el["pre"].astype(str); el["post"] = el["post"].astype(str)
    el = el[el["count"] >= MIN_SYN]

    r = dict(zip(ann.root_id, ann.role)); t = dict(zip(ann.root_id, ann.cell_type))
    el["pre_role"] = el.pre.map(r); el["post_role"] = el.post.map(r)
    el["pre_ct"] = el.pre.map(t); el["post_ct"] = el.post.map(t)
    el = el.dropna(subset=["pre_role", "post_role"])

    se = el[(el.pre_role == "sensor") & (el.post_role == "intrinsic")]
    ie = el[(el.pre_role == "intrinsic") & (el.post_role == "effector")]
    print(f"edges >= {MIN_SYN} syn: sensor->intrinsic {len(se):,}, intrinsic->effector {len(ie):,}")

    # neuron-level triples, for scale only (join on the intrinsic neuron)
    n_neuron = se.merge(ie, left_on="post", right_on="pre", suffixes=("_s", "_e"))
    print(f"neuron-level sensor->intrinsic->effector triples: {len(n_neuron):,}")

    # TYPE-level triples: distinct (sensor type, intrinsic type, effector type)
    a = se[["pre_ct", "post_ct"]].drop_duplicates().rename(columns={"pre_ct": "sensor", "post_ct": "intrinsic"})
    b = ie[["pre_ct", "post_ct"]].drop_duplicates().rename(columns={"pre_ct": "intrinsic", "post_ct": "effector"})
    tri = a.merge(b, on="intrinsic")
    tri = tri.drop_duplicates(["sensor", "intrinsic", "effector"])
    print(f"TYPE-level triples: {len(tri):,} over {tri.intrinsic.nunique():,} intrinsic cell types")

    # DCV-rich is computed from the threshold, NOT read from the curated census: the census is
    # mostly DCV-rich types, so scoring against it measures its own composition.
    # The paper's DCV-rich rule: type median of soma NP-DCV density vs the NP cut, both from one fit.
    import json
    import pyarrow as pa
    import pyarrow.parquet as pq
    tj = json.load(open(THR_JSON))
    if tj.get("density_metric") != "soma_np_dcv_density":
        raise SystemExit(f"{THR_JSON} density_metric={tj.get('density_metric')!r}; this script compares soma NP-DCV density, "
                         "so the cut must be fitted on it.")
    THR = float(tj["banc"])
    t = pq.read_table("data/banc/banc_888_soma_dcv_density_scores_v2.parquet", columns=["nucleus_id", "dcv_density_score"])
    sc = pd.DataFrame({"nucleus_id": t.column("nucleus_id").cast(pa.string()).to_pandas(),   # uint64 -> text in arrow
                       "dcv_density_score": t.column("dcv_density_score").to_pandas()})
    npd = pd.read_csv(NP_SHARE, usecols=["nucleus_id", "np_share"], dtype={"nucleus_id": str}).drop_duplicates("nucleus_id")
    sc = sc.merge(npd, on="nucleus_id", how="left")
    miss = sc["np_share"].isna() & sc["dcv_density_score"].gt(0)
    if miss.any():
        print(f"WARNING: {int(miss.sum()):,} of {int(sc['dcv_density_score'].gt(0).sum()):,} somata with detections have no "
              f"NP share in {NP_SHARE}; their NP-DCV density is NA and they leave the type medians")
    # a soma with no detections has NP-DCV density 0 whatever its share
    sc["np_dcv_density"] = sc["dcv_density_score"] * sc["np_share"].where(sc["dcv_density_score"].gt(0), 1.0)
    nuc = fe.read_table(ANN, columns=["root_id", "nucleus_id", "cell_type"]).to_pandas()
    nuc["nucleus_id"] = nuc["nucleus_id"].astype(str)
    m = nuc.merge(sc.dropna(subset=["np_dcv_density"]), on="nucleus_id", how="inner")
    med = m.groupby("cell_type")["np_dcv_density"].agg(["median", "size"])
    med = med[med["size"] >= 2]                      # the census recipe's floor
    rich = set(med.index[med["median"] >= THR])
    has_call = set(med.index)
    print(f"threshold {THR:.5g}: {len(has_call):,} cell types with >= 2 scored neurons, "
          f"{len(rich):,} DCV-rich ({100*len(rich)/len(has_call):.1f}%)")

    tri["called"] = tri.intrinsic.isin(has_call)
    tri["rich"] = tri.intrinsic.isin(rich)
    scored = tri[tri.called]
    n, k = len(scored), int(scored.rich.sum())
    print(f"\nTYPE-level paths whose intrinsic node HAS a DCV call: {n:,} of {len(tri):,} "
          f"({100*n/len(tri):.1f}%; the other {len(tri)-n:,} run through unmeasured types)")
    print(f"  of those, through a DCV-RICH intrinsic node: {k:,} = {100*k/n:.1f}%")
    ri = scored.loc[scored.rich, "intrinsic"].nunique(); ai = scored.intrinsic.nunique()
    print(f"  intrinsic types carrying any scored path: {ai:,}, of which DCV-rich: {ri:,} ({100*ri/ai:.1f}%)")
    pool = set(ann.loc[ann.role == "intrinsic", "cell_type"]) & has_call
    bg = len(pool & rich) / len(pool)
    print(f"  background: {100*bg:.1f}% of the {len(pool):,} intrinsic types WITH a call are "
          f"DCV-rich -> enrichment {(k/n)/bg:.2f}x")

    for nm in ("IN17A085", "IN09A092", "IN09A057", "INXXX390"):
        sub = tri[tri.intrinsic == nm]
        print(f"  {nm:10s} paths {len(sub):4d}  called {nm in has_call}  DCV-rich {nm in rich}")

    tri.to_csv(OUT, index=False)
    print(f"\nwrote {OUT} ({len(tri):,} rows)")

    # summary for numbers.R; the enrichment sits beside the percentage because the % alone
    # means nothing without its background
    summ = pd.DataFrame([{
        "min_syn": MIN_SYN,
        "paths_type_level": len(tri),
        "paths_neuron_level": len(n_neuron),
        "intrinsic_types_in_motif": int(tri.intrinsic.nunique()),
        "paths_with_dcv_call": n,
        "paths_through_dcv_rich": k,
        "pct_through_dcv_rich": round(100 * k / n, 1),
        "background_pct_dcv_rich": round(100 * bg, 1),
        "enrichment": round((k / n) / bg, 2),
        "dcv_rich_threshold": THR,
        "density_metric": "soma_np_dcv_density",
    }])
    out2 = "data/derived/influence/sensor_intrinsic_effector_summary.csv"
    summ.to_csv(out2, index=False)
    print(f"wrote {out2}")


if __name__ == "__main__":
    main()
