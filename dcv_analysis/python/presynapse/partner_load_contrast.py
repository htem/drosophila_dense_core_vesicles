#!/usr/bin/env python3
"""Does a neuron load some partner cell types more heavily with DCVs than others? (FAFB)

No spatial or positional null: ASB (2026-09-21) ruled position is not independent of partner
identity, so nothing is permuted and no position enters any statistic.
Unit = a CONNECTION: one presynaptic neuron, one partner cell type, one compartment, >= MIN_SYN
synapses; its value is the MEAN DCV load over those synapses (load_250).

Stage 1 (main): per neuron x compartment, is the variance of connection means bigger than
synapse-count sampling alone predicts (mean of var_i / n_i)? Also partner types loaded
systematically high/low, and axon vs dendrite load for partners reached in both compartments.

Stage 2 (type_targeting; figure 3(h), S11(e)): per DCV-RICH
presynaptic cell type (type median soma NP-DCV density -- canonical soma DCV score x the neuron's NP
share -- above the FAFB NP cut, somata in the volume). Cell and partner names are pooled
from connectivity types (`_` + lower-case letter).

EFFERENT RULE (CLAUDE.md rule 17b, ASB 2026-11-19): both stages score a neuron's OWN presynapses, so
flow == "efferent" presynaptic neurons are dropped before either stage (python/common/presyn_flow_rule.py);
the count and types excluded are printed and written to the summary JSON (`efferent_excluded`).
  * value: log2(connection mean load / the neuron's own median connection load), so members of a
    type can be pooled; a neuron needs >= MIN_PARTNERS connections.
  * targeting: Kruskal-Wallis across partner types reached by >= 2 member neurons (so a hit must
    reproduce across copies of the type); BH per arm: pooled, axon-only, dendrite-only.
  * compartment route: Mann-Whitney axon vs dendrite values, only where the type has >= 50
    synapses per compartment and >= half its partners are compartment-exclusive (>= 95%).
  * class: within_compartment_only / both / compartment_only / neither.
  * contrast: 2^(p90 - p10) of partner medians.
Centring makes connections of one neuron slightly negatively correlated, so the KW is conservative.

Outputs
  data/fafb/fafb_783_partner_load_connections.csv  one row per connection
  data/fafb/fafb_783_partner_load_bytype.csv       one row per partner type
  data/fafb/fafb_783_partner_load_summary.json     the numbers the text quotes
  data/derived/presynapse/fafb_783_partner_targeting_by_celltype.csv  one row per DCV-rich presynaptic type

Run from the repo root:
  /opt/miniconda3/bin/python3 python/presynapse/partner_load_contrast.py
"""
import json
import os
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.ipc as ipc
from scipy import stats

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from common.presyn_flow_rule import drop_efferent, rule_line  # noqa: E402

PER_SYNAPSE = "data/fafb/fafb_783_presyn_dcv_load.parquet"
META = "data/fafb/fafb_783_meta.feather"
THRESHOLD = "data/thresholds/peptidergic_threshold.json"
SOMA_SCORE = "data/fafb/fafb_783_soma_dcv_density_scores_reannot_v2.parquet"
NP_SHARE = "data/derived/dcv_calls/np_dcv_soma_density_fafb.csv.gz"   # per-root NP share (O2 script fig2_final/triage/np_soma_density.py)
OUT_CONN = "data/fafb/fafb_783_partner_load_connections.csv"
OUT_TYPE = "data/fafb/fafb_783_partner_load_bytype.csv"
OUT_JSON = "data/fafb/fafb_783_partner_load_summary.json"
OUT_CELLTYPE = "data/derived/presynapse/fafb_783_partner_targeting_by_celltype.csv"

MIN_SYN = 10      # ASB's floor: connections with >= 10 synapses to the cell type
MIN_PARTNERS = 3  # a neuron needs >= 3 partner types before "spread" means anything
MIN_CONN = 20     # a partner type needs >= 20 connections before it is named
# type stage (S12f). ASB relaxed two floors on 2026-11-03 so more DCV-rich types are tested:
# connection size 10 -> 5 synapses and partner types 3 -> 2. The copy floor stays (reproducibility).
# Stage 1 (S11b, the summary JSON) keeps MIN_SYN = 10, ASB's original spec for that panel.
MIN_SYN_TYPE = 5              # a connection in the type stage needs >= 5 synapses
MIN_NEURONS_PER_PARTNER = 2   # a partner type is tested only if >= 2 member neurons reach it
MIN_PARTNER_TYPES = 2         # ... and a presynaptic type needs >= 2 such partner types
MIN_SYN_PER_COMPARTMENT = 50  # compartment route available only with >= 50 synapses in each
EXCLUSIVE_FRAC = 0.95         # a partner is compartment-exclusive at >= 95% of synapses in one
MIN_EXCLUSIVE_PARTNERS = 0.5  # route available when >= half the tested partners are exclusive
ALPHA = 0.05


def pool_cell_type(s):
    """Connectivity type -> cell type: strip a trailing `_` + one lower-case letter."""
    return s.str.replace(r"_[a-z]$", "", regex=True)


def bh(p):
    """Benjamini-Hochberg q values; NaN p values stay NaN and do not count towards m."""
    p = pd.Series(p, dtype=float)
    ok = p.notna()
    q = pd.Series(np.nan, index=p.index)
    if ok.sum():
        pv = p[ok].values
        o = np.argsort(pv)
        m = len(pv)
        r = pv[o] * m / np.arange(1, m + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]
        qq = np.empty(m)
        qq[o] = np.minimum(r, 1)
        q[ok] = qq
    return q.values


def centred(conn, key):
    """log2(mean load / the neuron's own median over `key`), neurons with >= MIN_PARTNERS rows."""
    c = conn.copy()
    c["k"] = c.groupby(key, observed=True)["mean_load"].transform("size")
    c = c[c.k >= MIN_PARTNERS].copy()
    c["y"] = np.log2(c["mean_load"] /
                     c.groupby(key, observed=True)["mean_load"].transform("median"))
    return c


def kw_by_type(c):
    """Kruskal-Wallis across partner types within each presynaptic type."""
    out = {}
    for t, g in c.groupby("pre_type", observed=True):
        nn = g.groupby("partner", observed=True)["pre"].nunique()
        keep = nn.index[nn >= MIN_NEURONS_PER_PARTNER]
        g = g[g.partner.isin(keep)]
        if len(keep) < MIN_PARTNER_TYPES or g.pre.nunique() < 2:
            continue
        groups = [v.values for _, v in g.groupby("partner", observed=True)["y"]]
        try:
            h, p = stats.kruskal(*groups)
        except ValueError:          # all values identical
            h, p = 0.0, 1.0
        n, k = len(g), len(groups)
        out[t] = dict(H=h, p=p, k=k, n_conn=n, eps2=(h - k + 1) / (n - k) if n > k else np.nan,
                      n_neurons=g.pre.nunique(), g=g)
    return out


def type_targeting(ps, meta):
    """Per DCV-rich presynaptic cell type: partner contrast and a targeting test, no position."""
    tj = json.load(open(THRESHOLD))
    if tj.get("density_metric") != "soma_np_dcv_density":
        sys.exit(f"{THRESHOLD} density_metric={tj.get('density_metric')!r}; the DCV-rich call here compares soma NP-DCV "
                 "density, so the cut must be fitted on it.")
    thr = float(tj["fafb"])   # the NP cut, compared with type medians of soma NP-DCV density
    meta = meta.copy()
    # use the CANONICAL score the threshold was fitted on, NOT the meta feather's legacy
    # `soma_dcv_density` (different scale, -1 = missing), times the neuron's NP share
    sc = (pd.read_parquet(SOMA_SCORE, columns=["fafb_783_id", "dcv_density_score"])
          .groupby("fafb_783_id")["dcv_density_score"].max())
    sc.index = sc.index.astype(str)
    share = (pd.read_csv(NP_SHARE, usecols=["root_id", "np_share"], dtype={"root_id": str})
             .drop_duplicates("root_id").set_index("root_id")["np_share"])
    dens = meta["fafb_783_id"].map(sc)
    sh = meta["fafb_783_id"].map(share)
    miss = dens.gt(0) & sh.isna()
    if miss.any():
        print(f"WARNING: {int(miss.sum()):,} of {int(dens.gt(0).sum()):,} FAFB somata with detections have no NP share in "
              f"{NP_SHARE}; their NP-DCV density is NA and they leave the type medians")
    meta["soma_np_dcv_density"] = dens * sh.where(dens.gt(0), 1.0)
    meta["pooled"] = pool_cell_type(meta["cell_type"].fillna(""))
    # afferent or ascending = soma outside the brain; sensory alone is not (ASB 2026-10-19)
    has_soma = ~((meta.super_class == "ascending") | (meta.flow == "afferent"))
    med = (meta[has_soma & (meta.pooled != "")]
           .groupby("pooled")["soma_np_dcv_density"].median())
    rich = set(med.index[med > thr])
    print(f"DCV-rich pooled cell types in FAFB: {len(rich):,} (NP cut {thr:.6f} on type-median soma NP-DCV density)")

    by_id = meta.set_index("fafb_783_id")
    s = ps.copy()
    s["pre_type"] = s["pre"].map(by_id["pooled"])
    s["side"] = s["pre"].map(by_id["side"])
    s["partner"] = pool_cell_type(s["partner_cell_type"])
    s = s[s.pre_type.isin(rich)]
    print(f"synapses from DCV-rich types: {len(s):,} over {s.pre.nunique():,} neurons, "
          f"{s.pre_type.nunique():,} types")

    g = s.groupby(["pre_type", "pre", "side", "pre_label", "partner"], observed=True)["load_250"]
    conn = pd.DataFrame({"n": g.size(), "mean_load": g.mean()}).reset_index()
    conn = conn.rename(columns={"pre_label": "compartment"})
    conn = conn[conn.n >= MIN_SYN_TYPE]
    zero = int((conn.mean_load <= 0).sum())
    if zero:
        print(f"WARNING: dropping {zero} connections with zero mean load (log undefined)")
    conn = conn[conn.mean_load > 0]

    pooled = centred(conn, ["pre"])
    arms = {"pooled": kw_by_type(pooled),
            "axon": kw_by_type(centred(conn[conn.compartment == "axon"], ["pre", "compartment"])),
            "dend": kw_by_type(centred(conn[conn.compartment == "dendrite"], ["pre", "compartment"]))}

    # synapse-level compartment exclusivity of each (type, partner)
    sc = s.groupby(["pre_type", "partner", "pre_label"], observed=True).size().unstack(fill_value=0)
    for c in ("axon", "dendrite"):
        if c not in sc:
            sc[c] = 0
    sc["excl"] = sc[["axon", "dendrite"]].max(axis=1) / sc[["axon", "dendrite"]].sum(axis=1) >= EXCLUSIVE_FRAC
    syn_comp = s.groupby(["pre_type", "pre_label"], observed=True).size().unstack(fill_value=0)

    rows = []
    for t, r in arms["pooled"].items():
        gg = r["g"]
        pm = gg.groupby("partner", observed=True)["y"].median().sort_values()
        q10, q90 = pm.quantile(.1), pm.quantile(.9)
        # cross-hemisphere: the same partner ranking from left and right members
        lr = gg[gg.side.isin(["left", "right"])].groupby(["side", "partner"], observed=True)["y"].median().unstack(0)
        lr = lr.dropna() if {"left", "right"} <= set(lr.columns) else lr.iloc[0:0]
        rho = stats.spearmanr(lr["left"], lr["right"])[0] if len(lr) >= 3 else np.nan
        # compartment route
        n_ax = int(syn_comp.loc[t].get("axon", 0)) if t in syn_comp.index else 0
        n_de = int(syn_comp.loc[t].get("dendrite", 0)) if t in syn_comp.index else 0
        ex = sc.loc[t].reindex(pm.index)["excl"].astype(bool) if t in sc.index.get_level_values(0) else pd.Series(dtype=bool)
        frac_ex = float(ex.mean()) if len(ex) else np.nan
        ya, yd = gg.y[gg.compartment == "axon"], gg.y[gg.compartment == "dendrite"]
        avail = (n_ax >= MIN_SYN_PER_COMPARTMENT and n_de >= MIN_SYN_PER_COMPARTMENT and
                 frac_ex >= MIN_EXCLUSIVE_PARTNERS and len(ya) >= 3 and len(yd) >= 3)
        p_comp = stats.mannwhitneyu(ya, yd, alternative="two-sided").pvalue if avail else np.nan
        rows.append(dict(
            cell_type=t, n_neurons=r["n_neurons"],
            n_neurons_left=int(gg[gg.side == "left"].pre.nunique()),
            n_neurons_right=int(gg[gg.side == "right"].pre.nunique()),
            n_connections=r["n_conn"], n_partner_types_tested=r["k"],
            fold_p10_p90=float(2 ** (q90 - q10)),
            top_partner_type=pm.index[-1], bottom_partner_type=pm.index[0],
            targeting_kw_H=r["H"], targeting_epsilon2=r["eps2"], targeting_p=r["p"],
            axon_kw_H=arms["axon"].get(t, {}).get("H", np.nan),
            axon_p=arms["axon"].get(t, {}).get("p", np.nan),
            dend_kw_H=arms["dend"].get(t, {}).get("H", np.nan),
            dend_p=arms["dend"].get(t, {}).get("p", np.nan),
            rho_xhemi=rho, n_shared_partner_types_xhemi=len(lr),
            n_synapses_axon=n_ax, n_synapses_dendrite=n_de,
            frac_partners_compartment_exclusive=frac_ex,
            fold_axon_over_dendrite=float(2 ** (ya.median() - yd.median())) if len(ya) and len(yd) else np.nan,
            compartment_route_available=avail, compartment_p=p_comp))
    tt = pd.DataFrame(rows)
    tt["targeting_q_bh"] = bh(tt.targeting_p)
    tt["axon_q_bh"] = bh(tt.axon_p)
    tt["dend_q_bh"] = bh(tt.dend_p)
    tt["compartment_q_bh"] = bh(tt.compartment_p)
    within = (tt.axon_q_bh < ALPHA) | (tt.dend_q_bh < ALPHA)
    split = tt.compartment_route_available & (tt.compartment_q_bh < ALPHA)
    tt["within_one_compartment"] = within
    tt["compartment_route"] = split
    tt["mech_class"] = np.select([within & split, within & ~split, ~within & split],
                                 ["both", "within_compartment_only", "compartment_only"], "neither")
    tt["test"] = ("Kruskal-Wallis across partner types of per-connection log2(mean load / neuron median), "
                  f"connections >= {MIN_SYN_TYPE} synapses, partner types reached by >= {MIN_NEURONS_PER_PARTNER} member neurons, "
                  f">= {MIN_PARTNER_TYPES} partner types; no permutation, no position")
    tt = tt.sort_values("fold_p10_p90", ascending=False)
    tt.to_csv(OUT_CELLTYPE, index=False)
    q = tt[(tt.targeting_q_bh < ALPHA) & (tt.n_neurons >= 5)]
    print(f"wrote {OUT_CELLTYPE}: {len(tt)} testable types; targeting q<{ALPHA}: "
          f"{int((tt.targeting_q_bh < ALPHA).sum())}; of those with >= 5 neurons: {len(q)} "
          f"({int(q.within_one_compartment.sum())} also within one compartment)")
    print(tt.mech_class.value_counts().to_string())
    print(q.head(14)[["cell_type", "n_neurons", "n_partner_types_tested", "fold_p10_p90",
                      "top_partner_type", "bottom_partner_type", "targeting_q_bh",
                      "within_one_compartment", "rho_xhemi"]].to_string(index=False))


def main():
    ps = pd.read_parquet(PER_SYNAPSE,
                         columns=["pre", "post", "pre_label", "load_250"])
    ps = ps[ps.pre_label.isin(["axon", "dendrite"])]
    with pa.memory_map(META) as src:
        meta = ipc.open_file(src).read_all().select(
            ["fafb_783_id", "cell_type", "super_class",
             "flow", "side"]).to_pandas()
    meta["fafb_783_id"] = meta["fafb_783_id"].astype(str)
    # rule 17b: efferent neurons' own presynapses are incomplete (axons leave the volume), so they leave both stages
    ps["pre_cell_type"] = ps["pre"].astype(str).map(meta.set_index("fafb_783_id")["cell_type"])
    ps, eff_ex = drop_efferent(ps, "fafb", id_col="pre", type_col="pre_cell_type")
    ps = ps.drop(columns="pre_cell_type")
    print(rule_line([eff_ex]))
    ps["partner_cell_type"] = ps["post"].map(
        meta.set_index("fafb_783_id")["cell_type"])
    untyped = ps.partner_cell_type.isna() | (ps.partner_cell_type == "")
    print(f"dropped {int(untyped.sum()):,} of {len(ps):,} synapses to untyped partners")
    ps = ps[~untyped]
    type_targeting(ps, meta)

    g = ps.groupby(["pre", "pre_label", "partner_cell_type"], observed=True)["load_250"]
    conn = pd.DataFrame({"n": g.size(), "mean_load": g.mean(),
                         "var_load": g.var(ddof=1)}).reset_index()
    conn = conn.rename(columns={"pre_label": "compartment"})
    conn = conn[conn.n >= MIN_SYN].copy()
    print(f"connections with >= {MIN_SYN} synapses: {len(conn):,} "
          f"({conn.pre.nunique():,} neurons, {conn.partner_cell_type.nunique():,} partner types)")

    # within-neuron, within-compartment: each connection against its neuron's median partner
    key = ["pre", "compartment"]
    conn["k_partners"] = conn.groupby(key, observed=True)["partner_cell_type"].transform("size")
    conn["log2_vs_own_median"] = np.log2(
        conn["mean_load"] / conn.groupby(key, observed=True)["mean_load"].transform("median"))
    conn.to_csv(OUT_CONN, index=False)
    print(f"wrote {OUT_CONN}")

    # is the spread bigger than its own measurement error?
    rows = []
    for (pre, comp), grp in conn.groupby(key, observed=True):
        if len(grp) < MIN_PARTNERS:
            continue
        rows.append((pre, comp, len(grp),
                     grp["mean_load"].var(ddof=1),
                     (grp["var_load"] / grp["n"]).mean(),
                     grp["mean_load"].quantile(.9) / max(grp["mean_load"].quantile(.1), 1e-9)))
    spread = pd.DataFrame(rows, columns=["pre", "compartment", "k_partners",
                                         "between_var", "sampling_var", "fold_p90_p10"])
    spread["var_ratio"] = spread.between_var / spread.sampling_var

    # partner types that are systematically loaded high or low
    eligible = conn[conn.k_partners >= MIN_PARTNERS]
    bytype = (eligible.groupby("partner_cell_type", observed=True)
              .agg(n_connections=("log2_vs_own_median", "size"),
                   n_presynaptic_neurons=("pre", "nunique"),
                   median_log2_vs_own_median=("log2_vs_own_median", "median"))
              .reset_index())
    bytype = bytype[bytype.n_connections >= MIN_CONN].sort_values(
        "median_log2_vs_own_median")
    bytype.to_csv(OUT_TYPE, index=False)
    print(f"wrote {OUT_TYPE}: {len(bytype):,} partner types with >= {MIN_CONN} connections")

    # the same partner type reached by the same neuron in BOTH compartments
    both = conn.pivot_table(index=["pre", "partner_cell_type"],
                            columns="compartment", values="mean_load").dropna()
    ad = np.log2(both["axon"] / both["dendrite"])

    def by_comp(s, f):
        """Apply f to the axon and dendrite rows of a `spread` column."""
        return {c: round(float(f(s[spread.compartment == c])), 4)
                for c in ("axon", "dendrite")}

    summary = {
        "min_synapses_per_connection": MIN_SYN,
        "n_connections": int(len(conn)),
        "n_neurons": int(conn.pre.nunique()),
        "n_partner_types": int(conn.partner_cell_type.nunique()),
        "mean_load_250_by_compartment": {
            c: round(float(conn.loc[conn.compartment == c, "mean_load"].median()), 4)
            for c in ("axon", "dendrite")},
        "n_neurons_scored_for_spread": by_comp(spread.k_partners, len),
        "fold_p90_p10_median": by_comp(spread.fold_p90_p10, np.median),
        "var_ratio_median": by_comp(spread.var_ratio, np.median),
        "frac_var_ratio_above_1": by_comp(spread.var_ratio, lambda x: (x > 1).mean()),
        "bytype_n": int(len(bytype)),
        "bytype_log2_range": [round(float(bytype.median_log2_vs_own_median.min()), 4),
                              round(float(bytype.median_log2_vs_own_median.max()), 4)],
        "bytype_lowest": bytype.head(6).partner_cell_type.tolist(),
        "bytype_highest": bytype.tail(6).partner_cell_type.tolist(),
        "both_compartments_n_pairs": int(len(both)),
        "axon_over_dendrite_log2_median": round(float(ad.median()), 4),
        "axon_over_dendrite_fold_median": round(float(2 ** ad.median()), 4),
        "frac_axon_heavier": round(float((ad > 0).mean()), 4),
        "efferent_excluded": eff_ex,
    }
    with open(OUT_JSON, "w") as fh:
        json.dump(summary, fh, indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
