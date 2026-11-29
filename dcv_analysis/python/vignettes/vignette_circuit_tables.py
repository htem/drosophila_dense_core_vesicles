#!/usr/bin/env python3
"""Node and edge tables for the figure-6 (and figure-5 endocrine) circuit vignettes.

Drawn by R/figures/panels_vignette_circuits.R in the style of the connectome primer's hygrostat
diagram, with node fill = the cell type's soma DCV percentile. Uses the cached FAFB v783 / BANC
v888 metas and edgelists, as scan_vignette_candidates.py does.
  nodes  label (a cell type, or a GROUP with member types in `members`), layer and role from SPEC,
         presence, n cells, flow, region, transmitter (+ `nt_source`), type soma DCV percentile,
         DCV-rich (census).
  edges  type -> type synapses among the vignette's nodes, summed over neurons and sides;
         norm = synapses / total input of the POST node; floor MIN_SYN (see MIN_SYN_OF).
Afferents have no soma score (NA percentile, drawn white).
`dcv_pct_meta_crosscheck` is a CROSS-CHECK only: the R drawer recomputes the percentile from the
loaders and writes the drawn values to data/derived/vignettes/vignette_circuit_nodes_drawn.csv. The FAFB
meta feather's soma_dcv_density is an older export; do not use it as the current value.
A spec name absent from a connectome is reported, never silently dropped.

Outputs: data/derived/vignettes/vignette_circuit_nodes.csv, data/derived/vignettes/vignette_circuit_edges.csv
Run (repo root):
  <connectome-agents>/.venv/bin/python python/vignettes/vignette_circuit_tables.py
"""
from __future__ import annotations

import pathlib
import sys

import re

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from scan_vignette_candidates import EFFECTOR_SUPER_CLASSES, REPO, SENSORY_SUPER_CLASSES, load_dataset  # noqa: E402

OUT_DIR = REPO / "data" / "derived" / "vignettes"


def _cluster_of(types: list[str]) -> str:
    """The one BANC cluster all of `types` sit in (data/derived/clusters/banc_neuron_clusters.csv); stops if they split."""
    cl = pd.read_csv(REPO / "data" / "derived" / "clusters" / "banc_neuron_clusters.csv", usecols=["cell_type", "cluster"], dtype=str)
    found = set(cl.loc[cl.cell_type.isin(types), "cluster"].dropna())
    if len(found) != 1:
        raise SystemExit(f"_cluster_of: {types} sit in clusters {sorted(found)}, not one; relabel the node by hand")
    return found.pop()
MIN_SYN = 5
# Per-vignette synapse floor (ASB, 2026-09-28): the figure-5 endocrine vignettes drop to 1 so weak
# motor outputs can be drawn (the drawer uses log edge widths). Only those vignettes: the others'
# committed pages must not change. The lower floor applies only to edges touching the focus node.
MIN_SYN_OF = {"EN1_AN05B096": 1, "EN2_ANXXX202": 1, "EN3_DNp58": 1}

# (cell_type, layer, role). Layer 0 = top row (sensors), larger = lower; the R script spaces
# nodes evenly within a layer in the order given. Chains follow manuscript/vignette_candidates.md.
SPEC: dict[str, dict] = {
    # A node is (cell_type, layer, role) or (label, [member cell types], layer, role). A GROUP
    # collapses several types of one class into one symbol (ASB 2026-08-22); its edges are summed
    # and its percentile is the members' median. `draw` = the connectome the panel draws (BANC
    # except the optic lobe, where FAFB has the lamina and eyelet); both are tabulated.
    "OL1_aMe4": dict(title="OL-1 aMe4: retina to the PDF clock", datasets=["fafb", "banc"], draw="fafb", nodes=[
        ("R8", 0, "sensor"), ("HBeyelet", 0, "sensor"),
        ("Mi15", 1, "relay"), ("aMe10", 2, "relay"),
        ("aMe4", 3, "focus"),
        ("l-LNv", 4, "relay"), ("s-LNv / LNd", ["s-LNv", "LNd"], 4, "relay"),
        ("l_NSC_DH31", 5, "effector")]),
    "OL2_MTe10": dict(title="OL-2 MTe10: a visual sensor to neck-motor arc", datasets=["fafb", "banc"], draw="fafb", nodes=[
        ("R8", 0, "sensor"), ("ocellar_retinula_cell", 0, "sensor"), ("BM_InOm", 0, "sensor"),
        ("Dm2", 1, "relay"), ("CB0619", 1, "relay"),
        ("MTe10", 2, "focus"),
        ("CB0962", 3, "relay"), ("CB0213", 3, "relay"), ("CB0901", 3, "relay"),
        ("DNb06", 4, "relay"), ("DNge070", 4, "relay"),
        ("neck MNs", ["CvN4", "CvN6", "CvN7"], 5, "effector")]),
    # OL-3 ends on the medulla columns it writes to (ASB: a centrifugal neuron's output can be the
    # optic-lobe columns; no effector needed). FAFB names the thermo/hygro afferents TRN_VP3a/b.
    "OL3_cM08b": dict(title="OL-3 cM08b: a cold-sensitive centrifugal neuron writing into the medulla", datasets=["fafb", "banc"], draw="fafb", nodes=[
        ("thermosensory\nafferents", ["TRN_VP3a", "TRN_VP3b", "TRN_VP3"], 0, "sensor"), ("photoreceptors\nR7 / R8", ["R7", "R8"], 0, "sensor"),
        ("VP3+_vPN", 1, "relay"), ("Dm11", 1, "relay"), ("Tm5c", 1, "relay"),
        ("DN1a", 2, "relay"),
        ("cM08b", 3, "focus"), ("cM08c", 3, "relay"),
        ("medulla columnar\ncells", ["Sm20", "Sm26", "Sm19", "Sm21", "pDm8", "Dm2"], 4, "relay")]),
    "CB1_CB0823_CB0809": dict(title="CB-1 CB0823 / CB0809: pharyngeal taste and touch onto the pump", datasets=["fafb", "banc"], draw="banc", nodes=[
        ("pharyngeal\nmechanosensors", ["aPhM4", "aPhM5"], 0, "sensor"), ("ENS1/2\nafferents", ["ENS1", "ENS2"], 0, "sensor"),
        ("CB0823", 2, "focus"), ("CB0809", 2, "focus"), ("DNg28", 3, "relay"),
        ("MN12D", 4, "effector"), ("pump MNs", ["MN11V", "MNx03"], 4, "effector"),
        ("proboscis /\nsalivary MNs", ["MN4a", "MN4b", "MN13"], 4, "effector")]),
    "CB2_CB2506_CB1022": dict(title="CB-2 CB2506 / CB1022: the gut onto DH44", datasets=["fafb", "banc"], draw="banc", nodes=[
        ("ENS3/4\nafferents", ["ENS3", "ENS4"], 0, "sensor"), ("SAabg01", 0, "sensor"),
        ("CB2506", 2, "focus"), ("CB1022", 2, "focus"),
        # these relays share the focus types' cluster; the label reads its NUMBER from the cluster
        # table, because a typed number went stale when the embedding was rebuilt (C20 -> C27; Doc audit E-03)
        (f"other {_cluster_of(['CB3658', 'CB1096', 'CB1814', 'CB2573'])}\ntypes", ["CB3658", "CB1096", "CB1814", "CB2573"], 3, "relay"),
        ("m_NSC_DH44", 5, "effector")]),
    "CB3_DNg26": dict(title="CB-3 DNg26: a descending neuron (AstC/hugin reported) between abdomen and wing", datasets=["fafb", "banc"], draw="banc", nodes=[
        ("abdominal\nafferents", ["SNabg21", "SNabg24", "SNabg22"], 0, "sensor"),
        ("SAabg01", 0, "sensor"),
        ("ANXXX169", 1, "relay"), ("CB4210", 1, "relay"),
        # hugin NSCs are SEZ cells: brain side of the neck connective, beside DNg26
        ("DNg26", 2, "focus"), ("hugin NSCs", ["SEZ_NSC_Hugin", "CB2748"], 2, "effector"),
        ("IN07B090", 3, "relay"), ("AN06A030", 3, "relay"),
        ("wing steering\nMNs", ["PS1", "tp2"], 4, "effector"), ("EFFabg10", 4, "effector"),
        ("haltere MNs", ["MNhl87", "MNhl88"], 4, "effector")]),
    "VNC1_IN17A085": dict(title="VNC-1 IN17A085: wing proprioception to the steering muscles", datasets=["banc"], draw="banc", nodes=[
        ("SNpp16", 0, "sensor"),
        ("IN17A085", 2, "focus"), ("IN17A063", 2, "relay"), ("IN17A097", 2, "relay"),
        ("tpn", 4, "effector")]),
    "VNC2_IN09A092_IN09A057": dict(title="VNC-2 IN09A092 / IN09A057: an unstudied DCV-rich leg premotor module", datasets=["banc"], draw="banc", nodes=[
        ("leg\nproprioceptors", ["SNpp48", "SNta44", "SNpp49", "SNpp50", "SNta28", "SNta45"], 0, "sensor"),
        ("IN09A092", 2, "focus"), ("IN09A057", 2, "focus"), ("IN09A079", 2, "relay"),
        ("IN19A005", 3, "relay"), ("IN21A022", 3, "relay"),
        ("tibia flexor\nMNs", ["tibia_flexor", "accessory_tibia_flexor_A"], 4, "effector")]),
    # EN-1 (figure 5; BANC only): AN05B096 reaches brain (l_NSC_CRZ) and cord
    # (EN27X010) endocrine cells, directly and via DNg22 (its largest input recipient, itself FMRFa,
    # like EN27X010). Without DNg22 the cord arm is only a weak direct edge.
    "EN1_AN05B096": dict(title="EN-1 AN05B096 / AN05B097: two ascending neurons onto endocrine output in both ganglia", datasets=["banc"], draw="banc", nodes=[
        ("afferents\n(leg)", ["SNta18", "SNta14", "SNta04", "SNta11", "SNpp32"], 0, "sensor"),
        # AN05B097: a second both-ganglia neuron of the same hemilineage with a similar split, so
        # the page shows a motif. (Two neurons also centre the layer; a lone node is offset and
        # its label clipped.)
        ("AN05B096", 2, "focus"), ("AN05B097", 2, "focus"),
        ("DNg22", 3, "relay"),
        # single-member GROUPs only to put the ganglion in the label (nothing else shows it)
        ("l_NSC_CRZ\n(brain)", ["l_NSC_CRZ"], 5, "effector"),
        ("EN27X010\n(cord)", ["EN27X010"], 5, "effector")]),
    # EN-2 (figure 5 supplement; BANC only): ANXXX202 reaches more brain and cord
    # endocrine neurons than EN-1's AN05B096. Legend caveat: its largest input is
    # unannotated, so the drawn drive is the largest NAMED input.
    "EN2_ANXXX202": dict(title="EN-2 ANXXX202: a descending-driven ascending cell type onto endocrine output in both ganglia", datasets=["banc"], draw="banc", nodes=[
        # Sensory layer added 2026-09-28: on the refreshed annotation ~30% of its input is sensory
        # (enteric ENS3-5, aorta CB0991), which also makes EN-2 and EN-3 the same shape.
        # Layer span 0..4 like EN-1's wide span, so two-line effector labels clear their glyphs.
        ("sensory\n(enteric)", ["ENS5", "ENS4", "ENS3"], 0, "sensor"),
        ("sensory\n(aorta)", ["CB0991"], 0, "sensor"),
        ("ANXXX202", 2, "focus"),
        ("m_NSC_DMS\n(brain)", ["m_NSC_DMS"], 4, "effector"),
        ("ABLK\n(cord)", ["EFFabg36", "EFFabg37", "EFFabg38"], 4, "effector"),
        # Motor group drawn BECAUSE it is small (~1% of output; hairline at log width), showing the
        # asymmetry. Not reproducible across the focus neurons or sides; the legend says so.
        ("motor neurons\n(cord)", ["ENXXX226", "MN13", "MNxm03", "EFFabg11", "EFFabg12", "EFFabg27",
                            "EFFabg33", "EFFabg34", "MNad53", "hi1 MN"], 4, "effector")]),
    # EN-3 is DNp58 (not DNp48, changed 2026-09-28): DNp58 shares EN-2's aorta-sensory input and
    # brain target (m_NSC_DMS), which the Results' "parallel routes" claim needs; DNp48 shares
    # neither. Caveat for the legend: only the LEFT DNp58 is in the edgelist, so no within-type or
    # between-hemisphere check is possible. Relays were cut after viewing the panel: their bypass
    # edges to the effectors out-weighed the focus neuron's own.
    "EN3_DNp58": dict(title="EN-3 DNp58: a descending neuron onto endocrine output in both ganglia", datasets=["banc"], draw="banc", nodes=[
        ("sensory\n(enteric)", ["ENS4", "ENS5"], 0, "sensor"),
        ("sensory\n(aorta)", ["CB0991"], 0, "sensor"),
        ("DNp58", 2, "focus"),
        ("m_NSC_DMS\n(brain)", ["m_NSC_DMS"], 4, "effector"),
        ("ABLK\n(cord)", ["EFFabg44", "EFFabg49", "EFFabg48", "EFFabg45", "EFFabg36"], 4, "effector"),
        # both motor partners are abdominal; one synapse each, versus a large abdominal endocrine
        # output -- the node shows that contrast
        ("motor neurons\n(cord)", ["EFFabg11", "MNad53"], 4, "effector")]),
    "VNC3_INXXX390": dict(title="VNC-3 INXXX390: abdominal touch and taste onto the abdominal motor pool", datasets=["banc"], draw="banc", nodes=[
        ("abdominal\nafferents", ["SNabg30", "SNabg24", "SNabg22"], 0, "sensor"),
        ("IN02A054", 1, "relay"),
        ("INXXX390", 2, "focus"),
        ("abdominal MNs", ["EFFabg29", "EFFabg30", "EFFabg31"], 4, "effector")]),
}


PALETTE_NT = ["acetylcholine", "gaba", "glutamate", "dopamine", "serotonin", "octopamine", "histamine"]


def expand_cell_types(names, types_all):
    """Expand each CELL type to itself plus its connectivity members (`name_a`, `name_b`, ...).

    A connectivity type is a name ending in `_` plus a single LOWER-case letter. An upper-case
    suffix (`_T1`, `_DMS`) is a segment or a subclass and is never expanded, and a trailing letter
    with no underscore (`SMP361b`, `cM08b`) is part of the name.

    Idempotent: given `ANXXX202_b` it returns every `ANXXX202` member.
    """
    out = []
    for n in names:
        base = re.sub(r"_[a-z]$", "", n)
        members = sorted(t for t in types_all
                         if t == base or re.fullmatch(re.escape(base) + r"_[a-z]", t))
        if not members:
            members = [n]            # absent from this connectome; the caller already warns
        for t in members:
            if t not in out:
                out.append(t)
    return out


def type_transmitter(m, lit, types, flow, super_class, other_pred=None):
    """Transmitter for the edge colour. Precedence:
    1. LITERATURE: FAFB's `neurotransmitter_verified`, joined by cell-type NAME so BANC uses it
       too (BANC's own column mostly mirrors its prediction). First positive palette token wins;
       a string naming NO fast transmitter is a literature negative: grey, with a warning.
    2. CLASS RULES where the biology is settled: sensory afferents are cholinergic (unless the
       literature says otherwise, e.g. histaminergic photoreceptors); motor neurons are
       glutamatergic; neurosecretory cells (endocrine / *_NSC_*) have no established fast
       transmitter here and draw grey.
    3. Otherwise the modal classifier prediction -- but it draws grey if a GROUP node's member
       types disagree, or if the OTHER connectome predicts something else for the same type.
    Returns (transmitter or None, source)."""
    v = lit.loc[lit["cell_type"].isin(types), "neurotransmitter_verified"].dropna().astype(str)
    if len(v):
        votes = {}
        for s in v:
            for tok in [x.strip().lower() for x in s.replace(";", ",").split(",")]:
                if tok in PALETTE_NT:
                    votes[tok] = votes.get(tok, 0) + 1
                    break            # first positive token per neuron
        if votes:
            return max(votes, key=votes.get), "literature"
        print(f"  WARNING {types}: literature string names no fast transmitter ({v.iloc[0][:50]!r}) -> drawn grey")
        return None, "literature: no fast transmitter named"
    if flow == "afferent":
        return "acetylcholine", "class rule: sensory afferents are cholinergic"
    if super_class == "motor":
        return "glutamate", "class rule: motor neurons are glutamatergic"
    if super_class in ("endocrine",) or any(("NSC" in t) for t in types):
        return None, "neurosecretory: fast transmitter not established"
    modes = {}
    for t in types:
        mt = m.loc[m["cell_type"] == t, "neurotransmitter_predicted"].dropna()
        if len(mt):
            modes[t] = mt.mode().iat[0]
    if not modes:
        return None, None
    if len(set(modes.values())) > 1:
        print(f"  WARNING {types}: member predictions disagree {modes} -> drawn grey")
        return None, "predicted: members disagree"
    call = next(iter(modes.values()))
    # cross-connectome check: a prediction that differs in the other connectome draws grey
    if other_pred is not None:
        oth = {other_pred[t] for t in types if t in other_pred}
        if oth and oth != {call}:
            print(f"  WARNING {types}: predicted {call} here but {sorted(oth)} in the other connectome -> drawn grey")
            return None, "predicted: connectomes disagree"
    return call, "predicted"


def flow_of(super_class, flow):
    """afferent / efferent / intrinsic from super_class and flow."""
    if super_class in SENSORY_SUPER_CLASSES or flow == "afferent":
        return "afferent"
    if super_class in EFFECTOR_SUPER_CLASSES or flow == "efferent":
        return "efferent"
    return "intrinsic"


def type_percentiles(name: str, meta_full: pd.DataFrame) -> pd.DataFrame:
    """Soma DCV percentile per cell type: median over scored neurons, ranked among types with
    >= 2 scored neurons (ties -> mean rank). Sensory / afferent neurons carry no soma score."""
    if name == "fafb":
        d = meta_full[["cell_type", "soma_dcv_density"]].dropna()
    else:
        sc = pd.read_parquet(REPO / "data/banc/banc_888_soma_dcv_density_scores_v2.parquet",
                             columns=["nucleus_id", "dcv_density_score"])
        sc["nucleus_id"] = sc["nucleus_id"].astype(str)
        a = meta_full[["cell_type", "nucleus_id", "super_class", "flow"]].copy()
        a["nucleus_id"] = a["nucleus_id"].astype(str)
        d = a.merge(sc, on="nucleus_id", how="inner").rename(columns={"dcv_density_score": "soma_dcv_density"})
        # the loaders NA-out afferents (no soma in volume); do the same here
        aff = d["super_class"].isin(SENSORY_SUPER_CLASSES) | (d["flow"] == "afferent")
        d = d.loc[~aff, ["cell_type", "soma_dcv_density"]].dropna()
    d = d[d["cell_type"].notna() & (d["cell_type"] != "")]
    g = d.groupby("cell_type")["soma_dcv_density"].agg(["median", "size"]).reset_index()
    g = g[g["size"] >= 2].copy()
    g["dcv_pct"] = g["median"].rank(pct=True) * 100
    return g.rename(columns={"median": "type_median_density", "size": "n_scored"})


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    census = pd.read_csv(REPO / "data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv")
    # Literature transmitter by cell-type name, for both connectomes (see type_transmitter). The
    # published feather dropped `neurotransmitter_verified`; it is read from
    # data/fafb/fafb_783_verified_annotations.csv (rescued by R/startup/fafb_load_meta.R), the same
    # file the R side uses.
    _lit_csv = REPO / "data/fafb/fafb_783_verified_annotations.csv"
    _fm = pd.read_feather(REPO / "data/fafb/fafb_783_meta.feather")
    if "neurotransmitter_verified" in _fm.columns:
        lit = _fm[["cell_type", "neurotransmitter_verified"]]
    elif _lit_csv.exists():
        _va = pd.read_csv(_lit_csv, usecols=["fafb_783_id", "neurotransmitter_verified"], dtype=str)
        _id = "fafb_783_id" if "fafb_783_id" in _fm.columns else "root_783"
        lit = (_fm[[_id, "cell_type"]].astype({_id: str})
               .merge(_va, left_on=_id, right_on="fafb_783_id", how="left")[["cell_type", "neurotransmitter_verified"]])
        print(f"  literature transmitter taken from {_lit_csv.name} (the feather no longer carries "
              f"the column): {lit['neurotransmitter_verified'].notna().sum()} neurons, "
              f"{lit.dropna()['cell_type'].nunique()} cell types")
    else:
        raise SystemExit(
            "no literature transmitter source: fafb_783_meta.feather has no "
            "neurotransmitter_verified column and %s is absent. It cannot be re-fetched from GCS "
            "-- recover the CSV from git history (see R/startup/fafb_load_meta.R)." % _lit_csv)
    del _fm
    # modal predicted transmitter per cell type in EACH connectome, for the cross-connectome check
    pred_by_ds = {}
    for _n, _p in [("fafb", "data/fafb/fafb_783_meta.feather"), ("banc", "data/banc/banc_888_annotations_cache.feather")]:
        _m = pd.read_feather(REPO / _p, columns=["cell_type", "neurotransmitter_predicted"]).dropna()
        pred_by_ds[_n] = _m.groupby("cell_type")["neurotransmitter_predicted"].agg(lambda s: s.mode().iat[0]).to_dict()
    node_rows, edge_rows = [], []
    for name in ["fafb", "banc"]:
        meta, edges = load_dataset(name)
        full = (pd.read_feather(REPO / "data/fafb/fafb_783_meta.feather") if name == "fafb"
                else pd.read_feather(REPO / "data/banc/banc_888_annotations_cache.feather"))
        pct = type_percentiles(name, full)
        pct_of = dict(zip(pct["cell_type"], pct["dcv_pct"]))
        ncol = "fafb_pct" if name == "fafb" else "banc_pct"
        rcol = "fafb_rich" if name == "fafb" else "banc_rich"
        rich_of = dict(zip(census["cell_type"], census[rcol]))
        cens_pct = dict(zip(census["cell_type"], census[ncol]))
        types_all = set(meta["cell_type"].dropna())
        for vid, sp in SPEC.items():
            if name not in sp["datasets"]:
                continue
            spec_nodes = [(e[0], e[1], e[2], e[3]) if len(e) == 4 else (e[0], [e[0]], e[1], e[2]) for e in sp["nodes"]]
            # Specs name CELL types (a cell type is the unit, not a connectivity type); expand each to
            # its connectivity members here. Done at resolution time because e.g. FAFB has no
            # bare `LNd`, only `LNd_a`/`LNd_b`. Pooling changes synapse counts, so it is not cosmetic.
            spec_nodes = [(lab, expand_cell_types(mem, types_all), layer, role)
                          for lab, mem, layer, role in spec_nodes]
            want = [t for _, mem, _, _ in spec_nodes for t in mem]
            absent = [t for t in want if t not in types_all]
            if absent:
                print(f"[{vid} / {name}] ABSENT from this connectome: {absent}")
            sub = meta[meta["cell_type"].isin(want)]
            node_of_type = {t: lab for lab, mem, _, _ in spec_nodes for t in mem}
            node_of_id = {i: node_of_type[t] for i, t in zip(sub["id"], sub["cell_type"])}
            for lab, mem, layer, role in spec_nodes:
                present_mem = [t for t in mem if t in types_all]
                m = sub[sub["cell_type"].isin(present_mem)]
                if len(m):
                    sc = m["super_class"].mode().iat[0] if m["super_class"].notna().any() else None
                    fl = m["flow"].mode().iat[0] if m["flow"].notna().any() else None
                    nt, nt_source = type_transmitter(m, lit, present_mem, flow_of(sc, fl), sc,
                                                    other_pred=pred_by_ds["banc" if name == "fafb" else "fafb"])
                    reg = None
                    if "region" in full.columns:
                        r = full.loc[full["cell_type"].isin(present_mem), "region"]
                        reg = r.mode().iat[0] if r.notna().any() else None
                    ps = [pct_of[t] for t in present_mem if t in pct_of]
                    p = float(np.median(ps)) if ps else np.nan
                    cps = [cens_pct[t] for t in present_mem if t in cens_pct and pd.notna(cens_pct[t])]
                    cp = float(np.median(cps)) if cps else np.nan
                    if len(mem) == 1 and pd.notna(p) and pd.notna(cp) and abs(p - cp) > 3:
                        print(f"[{vid} / {name}] {lab}: percentile here {p:.1f} vs census {cp:.1f} -- check the definition")
                    node_rows.append(dict(vignette=vid, dataset=name, draw=sp["draw"], cell_type=lab, members=";".join(present_mem),
                                          n_types=len(present_mem), layer=layer, role=role,
                                          present=True, n=len(m), flow=flow_of(sc, fl), super_class=sc,
                                          region=reg, nt=nt, nt_source=nt_source, dcv_pct_meta_crosscheck=p,
                                          dcv_rich=bool(any(rich_of.get(t, False) for t in present_mem)),
                                          census_pct=cp))
                else:
                    node_rows.append(dict(vignette=vid, dataset=name, draw=sp["draw"], cell_type=lab, members="", n_types=0,
                                          layer=layer, role=role, present=False, n=0, flow=None, super_class=None, region=None,
                                          nt=None, nt_source=None, dcv_pct_meta_crosscheck=np.nan, dcv_rich=False, census_pct=np.nan))
            ids = set(node_of_id)
            e = edges[edges["pre"].isin(ids) & edges["post"].isin(ids)].copy()
            e["pre_t"] = e["pre"].map(node_of_id)
            e["post_t"] = e["post"].map(node_of_id)
            # total input of the POST NODE (all member neurons) over all sources, pooled across sides
            post_node_total = (edges[edges["post"].isin(ids)].assign(t=lambda x: x["post"].map(node_of_id))
                               .groupby("t")["count"].sum())
            te = e.groupby(["pre_t", "post_t"], as_index=False)["count"].sum()
            # The lowered floor applies ONLY to edges touching the focus node; otherwise strong
            # sensor -> effector bypass edges appear and bury the focus cell's own output.
            lo = MIN_SYN_OF.get(vid, MIN_SYN)
            focus = {r["cell_type"] for r in node_rows
                     if r["vignette"] == vid and r["dataset"] == name and r["role"] == "focus"}
            touches = te["pre_t"].isin(focus) | te["post_t"].isin(focus)
            keep = np.where(touches, te["count"] >= lo, te["count"] >= MIN_SYN)
            te = te[(te["pre_t"] != te["post_t"]) & keep]
            te["norm"] = te["count"] / te["post_t"].map(post_node_total)
            nt_of = {r["cell_type"]: r["nt"] for r in node_rows if r["vignette"] == vid and r["dataset"] == name}
            for _, r in te.iterrows():
                edge_rows.append(dict(vignette=vid, dataset=name, pre=r["pre_t"], post=r["post_t"],
                                      syn=int(r["count"]), norm=round(float(r["norm"]), 5), pre_nt=nt_of.get(r["pre_t"])))
    nodes = pd.DataFrame(node_rows)
    edges_out = pd.DataFrame(edge_rows)
    nodes.to_csv(OUT_DIR / "vignette_circuit_nodes.csv", index=False, float_format="%.3f")
    edges_out.to_csv(OUT_DIR / "vignette_circuit_edges.csv", index=False)
    print(f"wrote {len(nodes)} node rows, {len(edges_out)} edges")
    print(nodes[nodes.role == "focus"][["vignette", "dataset", "cell_type", "n", "nt", "nt_source", "dcv_pct_meta_crosscheck", "census_pct", "dcv_rich"]].to_string(index=False))
    print(nodes[nodes.n_types > 1][["vignette", "dataset", "cell_type", "members", "nt", "nt_source", "dcv_pct_meta_crosscheck"]].drop_duplicates().to_string(index=False))


if __name__ == "__main__":
    main()
