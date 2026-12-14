#!/usr/bin/env python3
"""Scan every DCV-rich cell type for an interpretable sensor -> type -> effector story.

WHY. Figure 5 shows the DCV-rich population as 28 connectivity clusters with influence
heatmaps; three circuit VIGNETTES (optic lobe, central brain, nerve cord)
unwind one cluster each into named sensors, a DCV-rich focus type and named effectors. This
script ranks focus candidates by how much of their input comes from one sensory population
and how much of their output reaches one effector population within two hops, per
hemisphere, so the shortlist is data-led rather than anecdotal.

WHAT IT COMPUTES, per DCV-rich cell type and per dataset (BANC v888; FAFB v783 where the
type exists):
  * in1[g]  = share of the type's total input synapses that come DIRECTLY from sensory
              group g (group = body_part_sensory x cell_function of afferent neurons).
  * in2[g]  = share reaching the type through ONE intermediary: sum over inputs k of
              norm(k -> type) * in1_neuron(k, g). Intermediaries that are themselves sensory
              are excluded from in2 so a disynaptic path is never double counted.
  * out1[g] = share of the type's total output synapses that land DIRECTLY on effector
              group g (group = body_part_effector of efferent / neurosecretory neurons).
  * out2[g] = share reaching effector group g through one intermediary.
  All four are averaged over the type's member neurons, separately for side L and R, so the
  table carries a left/right reproducibility check for free.

INPUTS (tracked, local):
  data/banc/banc_888_annotations_cache.feather    BANC meta (labels, sides, body parts)
  data/banc/banc_888_edgelist_simple_v3.feather   BANC edgelist (pre, post, count, norm)
  data/fafb/fafb_783_meta.feather                 FAFB meta
  data/fafb/fafb_783_simple_edgelist.feather      FAFB edgelist
  data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv   DCV-rich types, both connectomes
  data/derived/supplemental_data/supplemental_data_2_cluster_membership.csv figure-6 cluster per type
OUTPUTS:
  data/derived/vignettes/dcvrich_type_sensor_effector_scan_banc.csv
  data/derived/vignettes/dcvrich_type_sensor_effector_scan_fafb.csv
    one row per (cell_type, side): the top three sensory groups at 1 and 2 hops, the top
    three effector groups at 1 and 2 hops, their shares, plus cluster / tier / n.

Run from the repo root:
  <connectome-agents>/.venv/bin/python \
      python/vignettes/scan_vignette_candidates.py
"""
from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import scipy.sparse as sp
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

REPO = pathlib.Path(__file__).resolve().parents[2]
OUT_DIR = REPO / "data" / "derived" / "vignettes"
OUT_DIR.mkdir(exist_ok=True)

EFFECTOR_SUPER_CLASSES = {
    "motor",
    "visceral_circulatory",
    "ascending_visceral_circulatory",
}
SENSORY_SUPER_CLASSES = {"sensory", "sensory_ascending", "sensory_descending"}


def load_dataset(name: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return (meta, edges) with harmonised column names for one connectome.

    meta has columns id, cell_type, side, super_class, flow, body_part_sensory,
    body_part_effector, cell_function, hemilineage, neurotransmitter_predicted.
    edges has pre, post, count, norm (count / post total input) and out_frac
    (count / pre total output).
    """
    if name == "banc":
        meta = pd.read_feather(REPO / "data/banc/banc_888_annotations_cache.feather")
        meta = meta.rename(columns={"root_id": "id"})
        edges = pd.read_feather(pinned_input(REPO / "data/banc/banc_888_edgelist_simple_v3.feather"))
        edges["out_frac"] = edges["count"] / edges["pre_count"]
    elif name == "fafb":
        meta = pd.read_feather(REPO / "data/fafb/fafb_783_meta.feather")
        meta = meta.rename(columns={"fafb_783_id": "id"})
        edges = pd.read_feather(pinned_input(REPO / "data/fafb/fafb_783_simple_edgelist.feather"))
        # FAFB edgelist carries only the post-side total; build the pre-side total here.
        pre_total = edges.groupby("pre")["count"].transform("sum")
        edges["out_frac"] = edges["count"] / pre_total
    else:
        raise ValueError(name)
    # Root ids are 18-digit integers: keep them as strings throughout, or joins miss.
    meta["id"] = meta["id"].astype(str)
    edges["pre"] = edges["pre"].astype(str)
    edges["post"] = edges["post"].astype(str)
    keep = [
        "id", "cell_type", "side", "super_class", "flow", "body_part_sensory",
        "body_part_effector", "cell_function", "hemilineage", "neurotransmitter_predicted",
    ]
    for col in keep:
        if col not in meta.columns:
            meta[col] = None
    return meta[keep].copy(), edges[["pre", "post", "count", "norm", "out_frac"]]


def group_indicator(meta: pd.DataFrame, labels: pd.Series) -> tuple[sp.csr_matrix, list[str]]:
    """Node x group indicator matrix for the non-null entries of `labels` (aligned to meta)."""
    groups = sorted(labels.dropna().unique().tolist())
    col = {g: i for i, g in enumerate(groups)}
    rows = np.flatnonzero(labels.notna().to_numpy())
    cols = [col[g] for g in labels.iloc[rows]]
    mat = sp.csr_matrix(
        (np.ones(len(rows)), (rows, cols)), shape=(len(meta), len(groups))
    )
    return mat, groups


def top_k_string(values: np.ndarray, names: list[str], k: int = 3) -> str:
    """'group=0.123; group2=0.045' for the k largest non-zero entries."""
    order = np.argsort(values)[::-1][:k]
    parts = [f"{names[i]}={values[i]:.4f}" for i in order if values[i] > 0]
    return "; ".join(parts)


def scan(name: str) -> pd.DataFrame:
    """One row per (DCV-rich cell type, side): top sensory groups (1, 2 hops) in, top effector groups out."""
    meta, edges = load_dataset(name)
    node_index = {nid: i for i, nid in enumerate(meta["id"])}
    edges = edges[edges["pre"].isin(node_index) & edges["post"].isin(node_index)]
    n = len(meta)
    pre_i = edges["pre"].map(node_index).to_numpy()
    post_i = edges["post"].map(node_index).to_numpy()
    # A_in[post, pre] = fraction of post's input from pre; A_out[pre, post] = fraction of pre's output to post.
    A_in = sp.csr_matrix((edges["norm"].to_numpy(), (post_i, pre_i)), shape=(n, n))
    A_out = sp.csr_matrix((edges["out_frac"].to_numpy(), (pre_i, post_i)), shape=(n, n))

    # Sensory groups: afferent neurons, labelled body part x modality.
    is_sensory = meta["super_class"].isin(SENSORY_SUPER_CLASSES) | (meta["flow"] == "afferent")
    sens_label = pd.Series(
        np.where(
            is_sensory,
            meta["body_part_sensory"].fillna("unknown_part").astype(str)
            + "|"
            + meta["cell_function"].fillna("unknown_function").astype(str),
            None,
        ),
        index=meta.index,
    )
    S, sens_groups = group_indicator(meta, sens_label)
    # Effector groups: efferent neurons (motor / neurosecretory / visceral), labelled body part.
    is_effector = meta["super_class"].isin(EFFECTOR_SUPER_CLASSES) | (meta["flow"] == "efferent")
    eff_label = pd.Series(
        np.where(
            is_effector,
            meta["super_class"].astype(str)
            + "|"
            + meta["body_part_effector"].fillna("unknown_part").astype(str),
            None,
        ),
        index=meta.index,
    )
    E, eff_groups = group_indicator(meta, eff_label)

    in1 = A_in @ S                      # neuron x sensory group, direct share of input
    nonsens = sp.diags((~is_sensory).to_numpy().astype(float))
    in2 = A_in @ nonsens @ in1          # via one non-sensory intermediary
    out1 = A_out @ E
    noneff = sp.diags((~is_effector).to_numpy().astype(float))
    out2 = A_out @ noneff @ out1

    census = pd.read_csv(REPO / "data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv")
    rich_col = "banc_rich" if name == "banc" else "fafb_rich"
    rich_types = set(census.loc[census[rich_col] == True, "cell_type"])
    clusters = pd.read_csv(REPO / "data/derived/supplemental_data/supplemental_data_2_cluster_membership.csv")
    cluster_of = (
        clusters[clusters["dataset"] == name.upper()]
        .drop_duplicates("cell_type")
        .set_index("cell_type")["cluster"]
    )
    census_idx = census.set_index("cell_type")

    rows = []
    members = meta[meta["cell_type"].isin(rich_types)]
    for (ctype, side), grp in members.groupby(["cell_type", "side"], dropna=False):
        idx = grp.index.to_numpy()
        if len(idx) == 0:
            continue
        v_in1 = np.asarray(in1[idx].mean(axis=0)).ravel()
        v_in2 = np.asarray(in2[idx].mean(axis=0)).ravel()
        v_out1 = np.asarray(out1[idx].mean(axis=0)).ravel()
        v_out2 = np.asarray(out2[idx].mean(axis=0)).ravel()
        c = census_idx.loc[ctype] if ctype in census_idx.index else None
        rows.append(
            {
                "dataset": name,
                "cell_type": ctype,
                "side": side,
                "n_neurons": len(idx),
                "cluster": cluster_of.get(ctype, None),
                "tier": None if c is None else c["tier"],
                "super_class": grp["super_class"].mode().iat[0] if grp["super_class"].notna().any() else None,
                "hemilineage": grp["hemilineage"].mode().iat[0] if grp["hemilineage"].notna().any() else None,
                "nt_predicted": grp["neurotransmitter_predicted"].mode().iat[0]
                if grp["neurotransmitter_predicted"].notna().any() else None,
                "known_peptides": None if c is None else c["known_peptides"],
                "fafb_pct": None if c is None else c["fafb_pct"],
                "banc_pct": None if c is None else c["banc_pct"],
                "sensory_in1_total": float(v_in1.sum()),
                "sensory_in2_total": float(v_in2.sum()),
                "top_sensory_in1": top_k_string(v_in1, sens_groups),
                "top_sensory_in2": top_k_string(v_in2, sens_groups),
                "effector_out1_total": float(v_out1.sum()),
                "effector_out2_total": float(v_out2.sum()),
                "top_effector_out1": top_k_string(v_out1, eff_groups),
                "top_effector_out2": top_k_string(v_out2, eff_groups),
            }
        )
    out = pd.DataFrame(rows)
    out.to_csv(OUT_DIR / f"dcvrich_type_sensor_effector_scan_{name}.csv", index=False)
    print(f"{name}: {len(out)} (type, side) rows over {out.cell_type.nunique()} DCV-rich types")
    return out


if __name__ == "__main__":
    for ds in ("banc", "fafb"):
        scan(ds)
