"""Paper-wide rule (ASB 2026-11-19): "efferent neurons should not be used in analyses that focus on presynapses, since
their axons are missing from the dataset." Python twin of R/startup/presyn_flow_rule.R (same constant, same raw metadata
files). flow == "efferent" in data/banc/banc_888_meta.feather (banc_888_id, root_id) / data/fafb/fafb_783_meta.feather (fafb_783_id).

    from common.presyn_flow_rule import efferent_ids, drop_efferent, rule_line
    d, ex = drop_efferent(d, "banc")          # d has an `id` column; ex = dict(n_neurons, n_types, types)
"""
import os

import pandas as pd

EXCLUDE_FLOW = "efferent"
LEGEND = ("Efferent neurons (motor, neurosecretory, other efferent) are excluded: their axons leave the dataset, "
          "so their own presynapses are incomplete.")
_REPO = os.environ.get("DCV_REPO") or os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
_CACHE = {}


def efferent_ids(ds):
    if ds not in _CACHE:
        if ds == "banc":
            # banc_888_id = the v888 id the analysis tables carry; root_id = the current root (union)
            m = pd.read_feather(os.path.join(_REPO, "data/banc/banc_888_meta.feather"), columns=["banc_888_id", "root_id", "flow"])
            ids = pd.concat([m.loc[m.flow == EXCLUDE_FLOW, "banc_888_id"], m.loc[m.flow == EXCLUDE_FLOW, "root_id"]])
        else:
            m = pd.read_feather(os.path.join(_REPO, "data/fafb/fafb_783_meta.feather"), columns=["fafb_783_id", "flow"])
            ids = m.loc[m.flow == EXCLUDE_FLOW, "fafb_783_id"]
        _CACHE[ds] = set(ids.astype(str))
        assert len(_CACHE[ds]) > 100, (ds, len(_CACHE[ds]))
    return _CACHE[ds]


def drop_efferent(d, ds, id_col="id", type_col="cell_type"):
    ef = d[id_col].astype(str).isin(efferent_ids(ds))
    types = sorted(d.loc[ef, type_col].dropna().astype(str).unique()) if type_col in d.columns else []
    ex = dict(dataset=ds, n_neurons=int(d.loc[ef, id_col].nunique()), n_types=len(types), types=types)
    return d.loc[~ef].copy(), ex


def rule_line(exs, max_types=40):
    part = []
    for e in exs:
        ty = e["types"]
        tl = (" (" + ", ".join(ty[:max_types]) + (f", +{len(ty) - max_types} more" if len(ty) > max_types else "") + ")") if ty else ""
        part.append(f"{e['dataset'].upper()} {e['n_neurons']} neurons, {e['n_types']} types{tl}")
    return ("Efferent rule (ASB 2026-11-19; python/common/presyn_flow_rule.py, flow == \"efferent\" in raw dataset metadata): excluded "
            + "; ".join(part) + ". Legend: " + LEGEND)
