#!/usr/bin/env python3
"""Partner profile and strongest sensor -> focus -> effector paths for candidate vignette types.

WHY. scan_vignette_candidates.py ranks DCV-rich types by how much sensory input and effector
output they carry within two hops. This script opens up the shortlist: for each candidate
focus type it lists the partner CELL TYPES behind those numbers and finds the strongest
polysynaptic path from a named sensory population into the focus type and from the focus
type out to a named effector population, per hemisphere, so each vignette can be drawn as a
chain of named neurons with synapse counts on every hop.

HOW. The connectome is collapsed to a (cell_type, side) graph: edge weight between two
type-side nodes is the summed synapse count, normalised by the POST node's total input
(`norm`, the share of the target's input that the source supplies). The strongest path is
the max-product-of-norm path, found by Dijkstra on -log(norm) (the graph-pathway skill's
recipe). Sensory populations are defined by body_part_sensory x cell_function, effector
populations by super_class x body_part_effector, exactly as in the scan. Paths are limited
to `max_hops` edges each side of the focus. Sensory neurons may not be intermediaries and
effector neurons may not be intermediaries, so a path is sensor -> interneurons -> focus and
focus -> interneurons -> effector.

INPUTS: the same meta / edgelist files as scan_vignette_candidates.py, via its load_dataset.
OUTPUTS (data/derived/vignettes/):
  focus_partner_profile_<dataset>.csv   top input / output partner types per focus type & side
  focus_paths_<dataset>.csv             strongest sensor->focus and focus->effector paths

Usage (repo root):
  <connectome-agents>/.venv/bin/python \
      python/vignettes/focus_type_profile.py banc aMe4 cM08a MTe10 ...
"""
from __future__ import annotations

import heapq
import math
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from scan_vignette_candidates import (  # noqa: E402
    EFFECTOR_SUPER_CLASSES,
    SENSORY_SUPER_CLASSES,
    REPO,
    load_dataset,
)

OUT_DIR = REPO / "data" / "derived" / "vignettes"
TOP_N_PARTNERS = 12
MIN_SYNAPSES = 5          # ignore type-level edges weaker than this (noise floor)
MAX_HOPS = 3              # each side of the focus type


def build_type_graph(name: str):
    """Collapse the neuron graph to (cell_type, side) nodes. Returns node table + edge table."""
    meta, edges = load_dataset(name)
    meta = meta[meta["cell_type"].notna()].copy()
    meta["node"] = meta["cell_type"].astype(str) + "|" + meta["side"].fillna("na").astype(str)
    node_of = dict(zip(meta["id"], meta["node"]))
    edges = edges[edges["pre"].isin(node_of) & edges["post"].isin(node_of)].copy()
    edges["pre_node"] = edges["pre"].map(node_of)
    edges["post_node"] = edges["post"].map(node_of)
    te = edges.groupby(["pre_node", "post_node"], as_index=False)["count"].sum()
    post_total = edges.groupby("post_node")["count"].sum()
    pre_total = edges.groupby("pre_node")["count"].sum()
    te["norm"] = te["count"] / te["post_node"].map(post_total)
    te["out_frac"] = te["count"] / te["pre_node"].map(pre_total)
    te = te[te["count"] >= MIN_SYNAPSES]

    is_sensory = meta["super_class"].isin(SENSORY_SUPER_CLASSES) | (meta["flow"] == "afferent")
    is_effector = meta["super_class"].isin(EFFECTOR_SUPER_CLASSES) | (meta["flow"] == "efferent")
    nodes = (
        meta.assign(is_sensory=is_sensory, is_effector=is_effector)
        .groupby("node")
        .agg(
            cell_type=("cell_type", "first"),
            side=("side", "first"),
            n=("id", "size"),
            super_class=("super_class", lambda s: s.mode().iat[0] if s.notna().any() else None),
            cell_class=("cell_type", "first"),
            hemilineage=("hemilineage", lambda s: s.mode().iat[0] if s.notna().any() else None),
            nt=("neurotransmitter_predicted", lambda s: s.mode().iat[0] if s.notna().any() else None),
            body_part_sensory=("body_part_sensory", lambda s: s.mode().iat[0] if s.notna().any() else None),
            body_part_effector=("body_part_effector", lambda s: s.mode().iat[0] if s.notna().any() else None),
            cell_function=("cell_function", lambda s: s.mode().iat[0] if s.notna().any() else None),
            is_sensory=("is_sensory", "max"),
            is_effector=("is_effector", "max"),
        )
    )
    nodes["sensory_group"] = np.where(
        nodes["is_sensory"],
        nodes["body_part_sensory"].fillna("unknown_part").astype(str)
        + "|"
        + nodes["cell_function"].fillna("unknown_function").astype(str),
        None,
    )
    nodes["effector_group"] = np.where(
        nodes["is_effector"],
        nodes["super_class"].astype(str) + "|" + nodes["body_part_effector"].fillna("unknown_part").astype(str),
        None,
    )
    return nodes, te


def partner_profile(nodes: pd.DataFrame, te: pd.DataFrame, focus_nodes: list[str]) -> pd.DataFrame:
    """Top TOP_N_PARTNERS input and output partner nodes per focus node, with shares and labels."""
    rows = []
    for fn in focus_nodes:
        ins = te[te["post_node"] == fn].nlargest(TOP_N_PARTNERS, "count")
        for _, r in ins.iterrows():
            p = nodes.loc[r["pre_node"]]
            rows.append(dict(focus=fn, direction="input", partner=r["pre_node"], synapses=int(r["count"]),
                             share_of_focus_input=round(r["norm"], 4), partner_super_class=p["super_class"],
                             partner_nt=p["nt"], partner_sensory_group=p["sensory_group"],
                             partner_effector_group=p["effector_group"]))
        outs = te[te["pre_node"] == fn].nlargest(TOP_N_PARTNERS, "count")
        for _, r in outs.iterrows():
            p = nodes.loc[r["post_node"]]
            rows.append(dict(focus=fn, direction="output", partner=r["post_node"], synapses=int(r["count"]),
                             share_of_focus_output=round(r["out_frac"], 4), share_of_partner_input=round(r["norm"], 4),
                             partner_super_class=p["super_class"], partner_nt=p["nt"],
                             partner_sensory_group=p["sensory_group"], partner_effector_group=p["effector_group"]))
    return pd.DataFrame(rows)


def dijkstra_paths(adj: dict, sources: list[str], blocked: set[str], max_hops: int):
    """Max-product-of-norm paths from any source within max_hops; blocked nodes can't be intermediaries.

    adj maps node -> list of (next_node, norm, count). Returns dict target -> (product, path list).
    """
    best: dict[str, tuple[float, list]] = {}
    heap = [(0.0, s, [s]) for s in sources]
    seen_cost: dict[tuple[str, int], float] = {}
    while heap:
        cost, node, path = heapq.heappop(heap)
        hops = len(path) - 1
        key = (node, hops)
        if seen_cost.get(key, math.inf) < cost:
            continue
        if node not in best or best[node][0] < math.exp(-cost):
            best[node] = (math.exp(-cost), path)
        if hops >= max_hops:
            continue
        if hops > 0 and node in blocked:
            continue  # sensory / effector nodes may be endpoints, not intermediaries
        for nxt, norm, cnt in adj.get(node, []):
            if nxt in path:
                continue
            c2 = cost - math.log(norm)
            k2 = (nxt, hops + 1)
            if c2 < seen_cost.get(k2, math.inf):
                seen_cost[k2] = c2
                heapq.heappush(heap, (c2, nxt, path + [nxt]))
    return best


def strongest_paths(nodes: pd.DataFrame, te: pd.DataFrame, focus_nodes: list[str], top_groups: int = 5) -> pd.DataFrame:
    """Strongest sensor -> focus and focus -> effector paths (<= MAX_HOPS) per focus node, top groups each."""
    fwd: dict[str, list] = {}
    rev: dict[str, list] = {}
    for pre, post, cnt, norm in te[["pre_node", "post_node", "count", "norm"]].itertuples(index=False):
        fwd.setdefault(pre, []).append((post, norm, cnt))
        rev.setdefault(post, []).append((pre, norm, cnt))
    edge_lookup = {(a, b): (c, n) for a, b, c, n in te[["pre_node", "post_node", "count", "norm"]].itertuples(index=False)}
    sens_nodes = set(nodes.index[nodes["is_sensory"]])
    eff_nodes = set(nodes.index[nodes["is_effector"]])
    rows = []
    for fn in focus_nodes:
        side = nodes.loc[fn, "side"]
        # Upstream: search backwards from the focus; targets are sensory nodes.
        up = dijkstra_paths(rev, [fn], sens_nodes | eff_nodes, MAX_HOPS)
        per_group: dict[str, list] = {}
        for node, (prod, path) in up.items():
            if node in sens_nodes and node != fn:
                per_group.setdefault(nodes.loc[node, "sensory_group"], []).append((prod, path[::-1]))
        ranked = sorted(((max(v)[0], g) for g, v in per_group.items()), reverse=True)[:top_groups]
        for prod, g in ranked:
            best = max(per_group[g])
            path = best[1]
            hops = " -> ".join(f"{a}--[{edge_lookup[(a, b)][0]} syn, {edge_lookup[(a, b)][1]:.3f}]-->" for a, b in zip(path[:-1], path[1:])) + " " + path[-1]
            rows.append(dict(focus=fn, focus_side=side, direction="sensor->focus", group=g, n_hops=len(path) - 1,
                             product_of_norm=round(prod, 5), path=hops))
        # Downstream: forwards from the focus; targets are effector nodes.
        down = dijkstra_paths(fwd, [fn], sens_nodes | eff_nodes, MAX_HOPS)
        per_group = {}
        for node, (prod, path) in down.items():
            if node in eff_nodes and node != fn:
                per_group.setdefault(nodes.loc[node, "effector_group"], []).append((prod, path))
        ranked = sorted(((max(v)[0], g) for g, v in per_group.items()), reverse=True)[:top_groups]
        for prod, g in ranked:
            best = max(per_group[g])
            path = best[1]
            hops = " -> ".join(f"{a}--[{edge_lookup[(a, b)][0]} syn, {edge_lookup[(a, b)][1]:.3f}]-->" for a, b in zip(path[:-1], path[1:])) + " " + path[-1]
            rows.append(dict(focus=fn, focus_side=side, direction="focus->effector", group=g, n_hops=len(path) - 1,
                             product_of_norm=round(prod, 5), path=hops))
    return pd.DataFrame(rows)


def main(dataset: str, focus_types: list[str]) -> None:
    nodes, te = build_type_graph(dataset)
    focus_nodes = [n for n in nodes.index if nodes.loc[n, "cell_type"] in focus_types and nodes.loc[n, "side"] in ("left", "right")]
    missing = set(focus_types) - set(nodes.loc[focus_nodes, "cell_type"])
    if missing:
        print(f"WARNING {dataset}: focus types not found as left/right nodes: {sorted(missing)}")
    prof = partner_profile(nodes, te, focus_nodes)
    paths = strongest_paths(nodes, te, focus_nodes)
    tag = "_".join(sorted(focus_types))[:60]
    prof.to_csv(OUT_DIR / f"focus_partner_profile_{dataset}.csv", mode="a", header=not (OUT_DIR / f"focus_partner_profile_{dataset}.csv").exists(), index=False)
    paths.to_csv(OUT_DIR / f"focus_paths_{dataset}.csv", mode="a", header=not (OUT_DIR / f"focus_paths_{dataset}.csv").exists(), index=False)
    pd.set_option("display.width", 300)
    pd.set_option("display.max_colwidth", 400)
    pd.set_option("display.max_rows", 2000)
    print(prof.to_string(index=False))
    print(paths.to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
