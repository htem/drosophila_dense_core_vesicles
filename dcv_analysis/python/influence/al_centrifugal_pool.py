"""Candidate DCV-rich antennal-lobe centrifugal cell types, the pool the figure 7 AL sweeps draw on.

Writes:  data/derived/influence/al_neuromod_centrifugal_pool.csv  (one row per candidate cell type; 48 rows at the committed vintage)
         columns: cell_type, frac_output_into_AL, out_synapses, cell_class, dcv_rich, in_AL_classes, in_subnetwork
Reader:  python/influence/al_neuromod_sweeps_sil.py (POOL9 = frac_output_into_AL >= 0.40, out_synapses >= 200, dcv_rich; asserts 9 types)
Inputs:  data/fafb/fafb_783_meta_np.csv            (FAFB v783 meta; data/sources/data_sources.csv marks it deposit_only)
         data/fafb/fafb_783_simple_edgelist.feather (GCS, data/sources/data_sources.csv)
         data/derived/dcv_appearance/fafb_celltype_rich.csv        (per-type DCV-rich call; its own PROVENANCE row says hand-derived)
         python/influence_common.build_al_network()  (the AL subnetwork, no extra types; gives in_subnetwork)
Rule:    edges with >= 3 synapses; for each presynaptic cell type, the fraction of its output synapses onto neurons of the
         six AL cell classes. A candidate is DCV-rich, not itself of an AL class, sends >= 10% of its output to the AL and
         has >= 200 output synapses. Sorted by that fraction, descending.
Run:     python3 python/influence/al_centrifugal_pool.py            (compares with the committed file; writes it only if absent)
         python3 python/influence/al_centrifugal_pool.py --write    (overwrites the committed file)
Vintage: logic from the session cell that wrote the committed file (claude-science frame 3679e900, idx 10131, then
         review/al_neuromod_centrifugal_pool.csv). Re-run 2026-11-19: output BYTE-IDENTICAL to the committed file (exact),
         both with the laptop's full annotation snapshot and with BOTH meta reads (here and in build_al_network)
         pointed at the then deposit subset. Re-run 2026-11-27 on the deposited table (DCV columns refreshed by
         R/process/refresh_fafb_meta_dcv.R; md5 in data/sources/data_sources.csv): BYTE-IDENTICAL, so it is exact from the
         declared public input.
FOR ASB: the DCV-rich call read here, data/derived/dcv_appearance/fafb_celltype_rich.csv (10 Aug, hand-derived), predates the v2
         re-export. With the v2-based call data/derived/dcv_appearance/fafb_celltype_rich_current.csv
         (R/analysis/celltype_rich_current.R) the pool is 73 types, not 48 (adds 27, incl. OA-VUMa5, DNp32,
         LHPV4b1/b2, LHPV5b1; drops CB1664, CB1943) and POOL9 becomes 13 types (adds OA-VUMa5, CB2729, CB1509,
         CB2770), which breaks al_neuromod_sweeps_sil.py's assert of 9. This producer keeps the old call so it
         reproduces the committed figure 7 pool; switching is ASB's decision (re-runs the figure 7 AL sweeps).
"""
import os, sys, filecmp, tempfile
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from influence import influence_common as ic

B = ic.B
OUT = B + "data/derived/influence/al_neuromod_centrifugal_pool.csv"
AL_CLASSES = {"olfactory_receptor_neuron", "hygrosensory_receptor_neuron", "thermosensory_receptor_neuron",
              "antennal_lobe_local_neuron", "antennal_lobe_projection_neuron", "antennal_lobe_output_neuron"}
MIN_EDGE_SYNAPSES, MIN_FRAC_INTO_AL, MIN_OUT_SYNAPSES = 3, 0.10, 200


def build_pool():
    # cell types already inside the AL subnetwork the sweeps solve on
    network = ic.build_al_network()
    subnetwork_types = set(str(x) for x in network["ctype"])

    # the paper's per-type DCV-rich call
    rich_table = pd.read_csv(B + "data/derived/dcv_appearance/fafb_celltype_rich.csv")
    rich_types = set(rich_table[rich_table.rich.astype(str).str.lower().isin(["true", "1", "yes"])].cell_type.astype(str))

    edges = pd.read_feather(B + "data/fafb/fafb_783_simple_edgelist.feather", columns=["pre", "post", "count"])
    edges = edges[edges["count"] >= MIN_EDGE_SYNAPSES]
    meta = pd.read_csv(B + "data/fafb/fafb_783_meta_np.csv", low_memory=False,
                       usecols=["fafb_id", "cell_type", "cell_class"])
    # ids as text (18-digit ids lose digits as doubles)
    meta["fafb_id"] = meta.fafb_id.astype(str)
    edges["pre"] = edges.pre.astype(str)
    edges["post"] = edges.post.astype(str)
    type_of = dict(zip(meta.fafb_id, meta.cell_type.astype(str)))
    class_of = dict(zip(meta.fafb_id, meta.cell_class.astype(str)))

    # fraction of each presynaptic type's output synapses that land on AL-class neurons
    edges["pre_type"] = edges.pre.map(type_of)
    edges["post_class"] = edges.post.map(class_of)
    total_out = edges.groupby("pre_type")["count"].sum()
    into_al = edges[edges.post_class.isin(AL_CLASSES)].groupby("pre_type")["count"].sum()
    frac = (into_al / total_out).fillna(0)

    cand = pd.DataFrame({"cell_type": frac.index, "frac_output_into_AL": frac.values,
                         "out_synapses": total_out.reindex(frac.index).values})
    first_of_type = meta.drop_duplicates("cell_type")
    cand["cell_class"] = cand.cell_type.map(first_of_type.set_index(first_of_type.cell_type.astype(str)).cell_class.astype(str))
    cand["dcv_rich"] = cand.cell_type.isin(rich_types)
    cand["in_AL_classes"] = cand.cell_class.isin(AL_CLASSES)
    pool = cand[cand.dcv_rich & ~cand.in_AL_classes & (cand.frac_output_into_AL >= MIN_FRAC_INTO_AL)
                & (cand.out_synapses >= MIN_OUT_SYNAPSES)].sort_values("frac_output_into_AL", ascending=False)
    pool["in_subnetwork"] = pool.cell_type.isin(subnetwork_types)
    return pool


def main():
    pool = build_pool()
    with tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False) as tmp:
        tmp_path = tmp.name
    pool.to_csv(tmp_path, index=False)
    print("rows %d; POOL9 %s" % (len(pool), pool[(pool.frac_output_into_AL >= 0.40) & (pool.out_synapses >= 200)
                                                 & pool.dcv_rich].cell_type.tolist()))
    if not os.path.exists(OUT):
        os.replace(tmp_path, OUT); print("wrote", OUT); return
    if filecmp.cmp(tmp_path, OUT, shallow=False):
        os.remove(tmp_path); print("BYTE-IDENTICAL to the committed", OUT); return
    committed = pd.read_csv(OUT)
    print("WARNING: differs from the committed file (committed %d rows, rebuilt %d rows); types only in one: %s"
          % (len(committed), len(pool), sorted(set(committed.cell_type) ^ set(pool.cell_type))))
    if "--write" in sys.argv:
        os.replace(tmp_path, OUT); print("overwrote", OUT)
    else:
        print("not written (pass --write); rebuilt copy at", tmp_path)


if __name__ == "__main__":
    main()
