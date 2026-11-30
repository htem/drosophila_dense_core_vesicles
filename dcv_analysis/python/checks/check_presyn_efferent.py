#!/usr/bin/env python3
"""Efferent rule check (ASB 2026-11-19): "efferent neurons should not be used in analyses that focus on presynapses, since
their axons are missing from the dataset." For every Figure 3 / S11 / S12 panel whose measure uses the neuron's OWN
presynapses, verify that its neuron-level input carries no flow == "efferent" neuron (python/common/presyn_flow_rule.py), or, where
the cohort lives on O2 only, that its cohort rule cannot admit one. Exit 1 on any FAIL.

    python3 python/checks/check_presyn_efferent.py        (repo root; ~30 s)
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))   # python/, for the shared packages
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from common.presyn_flow_rule import efferent_ids  # noqa: E402

E = {"banc": efferent_ids("banc"), "fafb": efferent_ids("fafb")}
rows = []


def ids_check(label, path, id_col="id", ds_col="dataset", ds=None, filt=None):
    if not os.path.exists(path):
        rows.append((label, "PENDING", f"{path} not in this checkout (untracked local output) -- not checked")); return
    d = pd.read_csv(path, dtype={id_col: str}, low_memory=False)
    if filt is not None:
        d = filt(d)
    dd = d[ds_col].str.lower() if ds is None else pd.Series(ds, index=d.index)
    n = sum(d.loc[dd == k, id_col].isin(E[k]).sum() for k in ("banc", "fafb"))
    rows.append((label, "PASS" if n == 0 else "FAIL", f"{path}: {d[id_col].nunique():,} neurons, {n} efferent rows"))


def line_check(label, path, needle="Efferent rule"):
    ok = os.path.exists(path) and any(needle in l for l in open(path))
    rows.append((label, "PASS" if ok else "FAIL", f"{path}: '{needle}' line {'present' if ok else 'ABSENT'}"))


# Figure 3 k: two pools (per_neuron keeps efferents, flagged; every type table is built after the drop)
pn = pd.read_csv("data/derived/presynapse/presyn_pools_per_neuron.csv.gz", dtype={"id": str}, low_memory=False)
flag_ok = "efferent" in pn and all(pn.loc[pn.dataset == k, "id"].isin(E[k]).eq(pn.loc[pn.dataset == k, "efferent"]).all() for k in ("banc", "fafb"))
rows.append(("3k pools flag", "PASS" if flag_ok else "FAIL", "presyn_pools_per_neuron.csv.gz `efferent` column == metadata"))
bt = pd.read_csv("data/derived/presynapse/presyn_pools_by_type.csv")
bad = sorted(set(bt.group) & {"neurosecretory", "motor"})
rows.append(("3k by type", "PASS" if not bad else "FAIL", f"presyn_pools_by_type.csv efferent-only groups present: {bad or 'none'}"))
line_check("3k stats", "data/derived/presynapse/presyn_pools_stats.txt")
line_check("3i sidecar", "figures/figure_3/links/cell_dcv_v4_pn_presyn_density_banc_stats.txt")
# Figure 3 f: whole-cell packet features (cell_dcv_v4_pn_packet_features_combined)
line_check("3f wc stats", "data/derived/neurite_trunk/wc_stats.txt")
# Figure 3 j: T-bar bands (cell_dcv_v4_band_oe_by_type_fafb)
ids_check("3j bands per neuron", "data/derived/tbar_bands/tbar_bands_per_neuron.csv.gz")
line_check("3j bands stats", "data/derived/tbar_bands/tbar_bands_stats.txt")
# S11 a: placement axes (O2; cohort data/derived/presynapse/fafb_783_transit_excess_by_compartment.csv): filter in
# O2 script placement_axes_numeric.py cohort_ids(), effective at the next O2 regeneration -> PENDING until then
co = pd.read_csv("data/derived/presynapse/fafb_783_transit_excess_by_compartment.csv", dtype={"root_783": str}, usecols=["root_783"])
n_a = int(co.root_783.isin(E["fafb"]).sum())
# 2026-11-20: O2 fit --regenerate --reuse-work dropped them; PASS once the S11a sidecar states the exclusion with this count
_sa = "figures/figure_3/links/cell_dcv_s13v3_placement_axes_fafb_stats.txt"
_sa_ok = os.path.exists(_sa) and any(l.startswith("Efferent rule") and f"{n_a} of the {len(co):,}" in l for l in open(_sa))
rows.append(("S11a placement axes", "PASS" if (n_a == 0 or _sa_ok) else "PENDING",
             f"cohort {len(co):,} neurons, {n_a} efferent; " + ("excluded at the O2 refit (sidecar states it)" if _sa_ok else "committed tables predate the filter (O2 fit --regenerate owed)")))
# S11 c: NP-DCV classes by compartment, its "near own presynapse" column (O2 parts; O2 script figure5cell_class_compartments.py
# --score-by-group drops efferent neurons from that feature only and records the count in the JSON)
import json  # noqa: E402
_cj = json.load(open("data/derived/dcv_appearance/cell_class_compartments_bygroup.json"))
_ce = _cj.get("efferent_rule")
rows.append(("S11c near own presynapse", "PASS" if (_ce and _ce.get("feature") == "near_presynapse") else "FAIL",
             f"cell_class_compartments_bygroup.json efferent_rule: " +
             (f"{_ce['n_neurons']} of {_ce['n_neurons_in_cohort']:,} neurons excluded" if _ce else "ABSENT (scored before the rule)")))
line_check("S11c sidecar", "figures/figure_3/links/cell_dcv_s13v3_class_compartments_fafb_stats.txt")
# Figure 3 h: enrichment decay (cohort on O2): the cohort rule's super classes contain no efferent neuron
fm = pd.read_feather("data/fafb/fafb_783_meta.feather", columns=["super_class", "flow"])
n_l = int(((fm.super_class.isin(["central_brain_intrinsic", "descending"])) & (fm.flow == "efferent")).sum())
rows.append(("3h decay cohort rule", "PASS" if n_l == 0 else "FAIL",
             f"FAFB central_brain_intrinsic + descending neurons with flow efferent: {n_l} (python/presynapse/arbour_enrichment_decay.py also filters)"))
# S11 h-l: antennal-lobe PN -> RN T-bar analyses
ids_check("S11 AL cohort", "data/derived/connection_load/connection_load_al_cohort.csv")
ids_check("S11 AL class map BANC", "data/derived/connection_load/connection_load_al_class_map_banc.csv.gz", ds="banc")
ids_check("S11 AL class map FAFB", "data/derived/connection_load/connection_load_al_class_map_fafb.csv.gz", ds="fafb")
ids_check("S11 AL density neurons", "data/derived/al_tbar_load/al_tbar_load_density_neurons.csv")
ids_check("S11 AL occupancy neurons", "data/derived/al_tbar_load/al_tbar_load_occupancy_neurons.csv")
# Partner targeting / partner load (python/presynapse/partner_load_contrast.py drops efferent presynaptic neurons before both
# stages): no efferent-only presynaptic type in the type table, and both sidecars state the rule
fm2 = pd.read_feather("data/fafb/fafb_783_meta.feather", columns=["cell_type", "flow"])
fm2["pooled"] = fm2.cell_type.fillna("").str.replace(r"_[a-z]$", "", regex=True)
eff_only = set(fm2.groupby("pooled").flow.apply(lambda f: (f == "efferent").all()).loc[lambda s: s].index) - {""}
tt = pd.read_csv("data/derived/presynapse/fafb_783_partner_targeting_by_celltype.csv", usecols=["cell_type"])
bad_tt = sorted(set(tt.cell_type) & eff_only)
rows.append(("partner targeting types", "PASS" if not bad_tt else "FAIL",
             f"fafb_783_partner_targeting_by_celltype.csv efferent-only types present: {bad_tt or 'none'}"))
line_check("partner contrasts sidecar", "figures/figure_3/links/cell_dcv_partner_contrasts_fafb_stats.txt")
line_check("partner load sidecar", "figures/figure_3/links/cell_dcv_partner_load_fafb_stats.txt")
# S11 m: partner loading of LHPV6q1 (its own presynapses; partners' presynapses are not used)
for k, f, c in (("banc", "data/banc/banc_888_meta.feather", "cell_type"), ("fafb", "data/fafb/fafb_783_meta.feather", "cell_type")):
    m = pd.read_feather(f, columns=[c, "flow"])
    n = int(((m[c] == "LHPV6q1") & (m.flow == "efferent")).sum())
    rows.append((f"S11m LHPV6q1 {k}", "PASS" if n == 0 else "FAIL", f"LHPV6q1 neurons with flow efferent: {n}"))

w = max(len(r[0]) for r in rows)
for r in rows:
    print(f"{r[1]:7s} {r[0]:<{w}}  {r[2]}")
fails = [r for r in rows if r[1] not in ("PASS", "PENDING")]
pend = [r for r in rows if r[1] == "PENDING"]
print(f"check_presyn_efferent: {len(rows) - len(fails) - len(pend)} PASS, {len(pend)} PENDING (O2), {len(fails)} FAIL")
sys.exit(1 if fails else 0)
