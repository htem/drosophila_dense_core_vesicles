"""Do DCV-rich afferents wire differently? (Figure 5, afferent neurons)

Unit = afferent CELL TYPE. For each type:
  afferent DCV  = cell-type median axonal DCV per um^3 of axon (the threshold RDS's sensory_types$f;
                  BANC cut 21.0, FAFB cut 9.77 -- data/cell_dcv_threshold{_banc}.rds, read via
                  R/process/afferent_wiring_export.R)
  (a) targets   = synapse-weighted mean soma DCV density (NP kinds) of its INTRINSIC postsynaptic partners,
                  each partner taking its cell-type median (own value where untyped)
  (b) inputs    = the same for its INTRINSIC presynaptic partners (axo-axonic input onto the afferent)
  intrinsic     = flow == "intrinsic" (so not afferent, not efferent; ascending/descending are intrinsic)
Edges: count >= 3 (MIN_W). Spearman at type level; null = permute afferent DCV across types (pooled) or
within strata (cell_function; body region from data/reference/sensory_body_region.csv).

  python3 python/connectivity/afferent_connectivity.py
Inputs from: Rscript R/process/afferent_wiring_export.R
Outputs: data/derived/afferent_connectivity_{targets,inputs,wiring,stats}.csv, data/derived/afferent_connectivity_stats.json
"""
import json, numpy as np, pandas as pd, pyarrow.feather as pf
from scipy import stats
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

MIN_W = 3          # synapses an edge needs to count
MIN_SYN_TYPE = 30  # measured synapses a type needs before its partner mean is used
NPERM = 10000
MIN_STRATUM = 4    # types a stratum needs to contribute to a stratified test
RNG = np.random.default_rng(20261024)
EDGES = {"banc": "data/banc/banc_888_edgelist_simple_v3.feather",
         "fafb": "data/fafb/fafb_783_simple_edgelist.feather"}

region_map = pd.read_csv("data/reference/sensory_body_region.csv").set_index("body_part_sensory")["region"].to_dict()
soma_thr = pd.read_csv("data/thresholds/afferent_wiring_soma_thresholds.csv").set_index("dataset")["soma_threshold"].to_dict()


def mode(x):
    x = x.dropna()
    x = x[x.astype(str).str.len() > 0]
    return x.mode().iloc[0] if len(x) else np.nan


def load(ds):
    nt = pd.read_parquet(f"data/{ds}/afferent_wiring_neurons_{ds}.parquet")
    nt["id"] = nt["id"].astype(str)
    st = pd.read_csv(f"data/derived/connectivity/afferent_wiring_sensory_types_{ds}.csv")
    sid = set(open(f"data/derived/connectivity/afferent_wiring_sensory_ids_{ds}.txt").read().split())
    try:
        sid -= set(open(f"data/derived/connectivity/afferent_wiring_dropped_ids_{ds}.txt").read().split())
    except FileNotFoundError:
        pass
    el = pd.read_feather(pinned_input(EDGES[ds]), columns=["pre", "post", "count"])
    el = el[el["count"] >= MIN_W].rename(columns={"count": "w"})
    el["pre"] = el["pre"].astype(str); el["post"] = el["post"].astype(str)
    return nt, st, sid, el


def neuron_classes(nt):
    sc = nt["super_class"].fillna("")
    cls = np.select(
        [nt.flow.eq("afferent"), nt.flow.eq("efferent"),
         nt.flow.eq("intrinsic") & sc.str.startswith("descending"),
         nt.flow.eq("intrinsic") & sc.str.startswith("ascending"),
         nt.flow.eq("intrinsic")],
        ["afferent", "efferent", "descending", "ascending", "intrinsic_local"], default="unknown")
    return pd.Series(cls, index=nt.id)


def partner_dcv(nt):
    """Partner DCV: cell-type median soma density over intrinsic neurons; own value where untyped."""
    intr = nt[nt.flow.eq("intrinsic")].copy()
    tmed = intr.dropna(subset=["soma_dcv"]).groupby("cell_type")["soma_dcv"].median()
    v = intr["cell_type"].map(tmed)
    v = v.where(v.notna() & intr["cell_type"].notna(), intr["soma_dcv"])
    out = pd.Series(v.values, index=intr.id).dropna()
    # percentile among measured intrinsic neurons (robust alternative to the raw density mean)
    pct = out.rank(pct=True)
    return out, pct


def type_annotations(ds, nt, st, aff_ids, banc_ref=None):
    a = nt[nt.id.isin(aff_ids)]
    if ds == "banc":
        g = a.groupby("cell_type").agg(cell_function=("cell_function", mode),
                                       body_part=("body_part_sensory", mode)).reset_index()
    else:
        # FAFB has no cell_function column: take BANC's for the same-named type; else FAFB's own class
        g = a.groupby("cell_type").agg(fafb_function=("fafb_function", mode)).reset_index()
        g = g.merge(banc_ref, on="cell_type", how="left")
        g["function_source"] = np.where(g["cell_function"].notna(), "BANC same-name type", "FAFB cell_class")
        g["cell_function"] = g["cell_function"].fillna("fafb:" + g["fafb_function"].astype(str))
        g["body_part"] = g["body_part"].where(g["body_part"].notna(),
                                              np.where(g["fafb_function"].eq("visual"), "retina", "antenna_or_head"))
    g["body_region"] = g["body_part"].map(region_map)
    if ds == "fafb":
        g.loc[g.body_region.isna() & g.body_part.eq("antenna_or_head"), "body_region"] = "head"
    g["cell_function"] = g["cell_function"].fillna("unknown")
    g["body_region"] = g["body_region"].fillna("unknown")
    return g.drop(columns=[c for c in ["fafb_function"] if c in g.columns])


def partner_side(el, aff_map, pdcv, ppct, cls, rich_cut, side,
                 classes=("intrinsic_local", "descending", "ascending")):
    """side='targets': afferent -> partner; side='inputs': partner -> afferent. Intrinsic partners only."""
    a_col, p_col = ("pre", "post") if side == "targets" else ("post", "pre")
    e = el[el[a_col].isin(aff_map.index)].copy()
    e["atype"] = e[a_col].map(aff_map)
    e["pcls"] = e[p_col].map(cls).fillna("unknown")
    e = e[e.pcls.isin(list(classes))]
    tot = e.groupby("atype")["w"].sum().rename("syn_intrinsic")
    e["pd"] = e[p_col].map(pdcv); e["pp"] = e[p_col].map(ppct)
    m = e.dropna(subset=["pd"])
    m = m.assign(wpd=m.w * m.pd, wpp=m.w * m.pp, wlog=m.w * np.log10(m.pd + 1e-4),
                 wrich=m.w * (m.pd >= rich_cut))
    g = m.groupby("atype").agg(syn_measured=("w", "sum"), wpd=("wpd", "sum"), wpp=("wpp", "sum"),
                               wlog=("wlog", "sum"), wrich=("wrich", "sum"),
                               n_partners=(p_col, "nunique"))
    out = pd.DataFrame({
        "syn_intrinsic": tot, "syn_measured": g.syn_measured,
        "coverage": g.syn_measured / tot,
        "n_partners_measured": g.n_partners,
        "partner_dcv_wmean": g.wpd / g.syn_measured,
        "partner_dcv_wmean_log10": g.wlog / g.syn_measured,
        "partner_dcv_pct_wmean": g.wpp / g.syn_measured,
        "partner_rich_share": g.wrich / g.syn_measured})
    out.index.name = "cell_type"
    return out.reset_index()


def rho_perm(x, y, strata=None, nperm=NPERM):
    """Spearman; pooled null permutes x across types; stratified null permutes x within strata and the
    statistic is the Pearson correlation of within-stratum percentile ranks (strata < MIN_STRATUM dropped)."""
    x = np.asarray(x, float); y = np.asarray(y, float)
    if strata is None:
        obs = stats.spearmanr(x, y).statistic
        rx = stats.rankdata(x); ry = stats.rankdata(y)
        null = np.array([np.corrcoef(RNG.permutation(rx), ry)[0, 1] for _ in range(nperm)])
        return dict(rho=obs, p_perm=(1 + np.sum(np.abs(null) >= abs(obs))) / (nperm + 1), n=len(x), n_strata=1)
    s = pd.Series(np.asarray(strata))
    keep = s.map(s.value_counts()) >= MIN_STRATUM
    x, y, s = x[keep.values], y[keep.values], s[keep].values
    if len(x) < 6:
        return dict(rho=np.nan, p_perm=np.nan, n=len(x), n_strata=len(set(s)))
    df = pd.DataFrame(dict(x=x, y=y, s=s))
    rx = df.groupby("s")["x"].rank(pct=True).values; ry = df.groupby("s")["y"].rank(pct=True).values
    # centre within stratum so the statistic carries no between-stratum signal
    rx = rx - df.assign(r=rx).groupby("s")["r"].transform("mean").values
    ry = ry - df.assign(r=ry).groupby("s")["r"].transform("mean").values
    obs = np.corrcoef(rx, ry)[0, 1]
    idx = [np.where(s == k)[0] for k in np.unique(s)]
    null = np.empty(nperm)
    for i in range(nperm):
        rp = rx.copy()
        for ix in idx:
            rp[ix] = rx[RNG.permutation(ix)]
        null[i] = np.corrcoef(rp, ry)[0, 1]
    return dict(rho=obs, p_perm=(1 + np.sum(np.abs(null) >= abs(obs))) / (nperm + 1), n=len(x),
                n_strata=len(idx))


def wiring(el, aff_map, cls, nt):
    """Per afferent type: output/input volumes, partner diversity, class shares, reciprocity."""
    ids = aff_map.index
    out = el[el.pre.isin(ids)].copy(); inn = el[el.post.isin(ids)].copy()
    out["atype"] = out.pre.map(aff_map); inn["atype"] = inn.post.map(aff_map)
    out["pcls"] = out.post.map(cls).fillna("unknown"); inn["pcls"] = inn.pre.map(cls).fillna("unknown")
    ctype = nt.set_index("id")["cell_type"]
    out["ptype"] = out.post.map(ctype); out["ptype"] = out["ptype"].fillna("id:" + out.post)
    # reciprocity: share of an afferent's output synapses onto partners that also synapse back onto it
    back = set(zip(inn.post, inn.pre))  # (afferent, partner) pairs with partner -> afferent
    out["recip"] = [(a, p) in back for a, p in zip(out.pre, out.post)]
    per_n = out.groupby(["atype", "pre"]).agg(out_syn=("w", "sum"), n_partner_types=("ptype", "nunique"),
                                             n_partners=("post", "nunique")).reset_index()
    n_neur = pd.Series(aff_map).value_counts().rename("n_neurons")
    T = pd.DataFrame(index=sorted(set(aff_map.values)))
    T.index.name = "cell_type"
    T = T.join(n_neur)
    T["n_with_output"] = per_n.groupby("atype").size()
    T["out_syn_per_neuron"] = out.groupby("atype")["w"].sum() / T.n_neurons
    T["in_syn_per_neuron"] = inn.groupby("atype")["w"].sum() / T.n_neurons
    T["out_syn_per_neuron"] = T.out_syn_per_neuron.fillna(0); T["in_syn_per_neuron"] = T.in_syn_per_neuron.fillna(0)
    T["partner_types_per_neuron"] = per_n.groupby("atype")["n_partner_types"].median()
    T["partners_per_neuron"] = per_n.groupby("atype")["n_partners"].median()
    T["in_per_out"] = (inn.groupby("atype")["w"].sum() / out.groupby("atype")["w"].sum())
    T["in_per_out_intrinsic"] = (inn[inn.pcls.isin(["intrinsic_local", "descending", "ascending"])]
                                 .groupby("atype")["w"].sum() / out.groupby("atype")["w"].sum())
    known_o = out[out.pcls != "unknown"]; tot_o = known_o.groupby("atype")["w"].sum()
    for c in ["intrinsic_local", "descending", "ascending", "efferent", "afferent"]:
        T[f"out_share_{c}"] = known_o[known_o.pcls == c].groupby("atype")["w"].sum() / tot_o
    T["out_share_intrinsic_all"] = (known_o[known_o.pcls.isin(["intrinsic_local", "descending", "ascending"])]
                                    .groupby("atype")["w"].sum() / tot_o)
    known_i = inn[inn.pcls != "unknown"]; tot_i = known_i.groupby("atype")["w"].sum()
    T["in_share_afferent"] = known_i[known_i.pcls == "afferent"].groupby("atype")["w"].sum() / tot_i
    T["reciprocity"] = out[out.recip].groupby("atype")["w"].sum() / out.groupby("atype")["w"].sum()
    T["out_share_unknown_class"] = out[out.pcls == "unknown"].groupby("atype")["w"].sum() / out.groupby("atype")["w"].sum()
    share_cols = [c for c in T.columns if c.startswith(("out_share_", "in_share_")) or c == "reciprocity"]
    has_out = T.out_syn_per_neuron > 0
    T.loc[has_out, share_cols] = T.loc[has_out, share_cols].fillna(0)
    return T.reset_index()


WIRING_METRICS = ["out_syn_per_neuron", "in_syn_per_neuron", "partners_per_neuron", "partner_types_per_neuron",
                  "out_share_intrinsic_all", "out_share_intrinsic_local", "out_share_descending",
                  "out_share_ascending", "out_share_efferent", "out_share_afferent", "in_share_afferent",
                  "in_per_out", "in_per_out_intrinsic", "reciprocity"]
LOG_METRICS = {"out_syn_per_neuron", "in_syn_per_neuron", "partners_per_neuron", "partner_types_per_neuron",
               "in_per_out", "in_per_out_intrinsic"}


def strat_diff(v, rich, strata, nperm=NPERM):
    """Rich-minus-poor difference in means, pooled over strata containing both groups with weights
    n_r*n_p/(n_r+n_p); null permutes the rich label within stratum. Pooled (unstratified) p beside it."""
    df = pd.DataFrame(dict(v=v, r=rich.astype(bool), s=strata)).dropna()
    ok = df.groupby("s")["r"].transform(lambda r: r.any() and (~r).any())
    d = df[ok]
    if d.r.sum() < 2:
        return dict(effect=np.nan, p_strat=np.nan, p_pooled=np.nan, n_rich=int(df.r.sum()),
                    n_poor=int((~df.r).sum()), n_strata=0, n_rich_matched=0)
    groups = [(g.v.values, g.r.values) for _, g in d.groupby("s")]

    def stat(gs):
        num = den = 0.0
        for vv, rr in gs:
            nr, npp = rr.sum(), (~rr).sum(); wt = nr * npp / (nr + npp)
            num += wt * (vv[rr].mean() - vv[~rr].mean()); den += wt
        return num / den
    obs = stat(groups)
    null = np.array([stat([(vv, RNG.permutation(rr)) for vv, rr in groups]) for _ in range(nperm)])
    allv, allr = df.v.values, df.r.values
    obs_p = allv[allr].mean() - allv[~allr].mean()
    null_p = np.array([(lambda rr: allv[rr].mean() - allv[~rr].mean())(RNG.permutation(allr)) for _ in range(nperm)])
    return dict(effect=obs, p_strat=(1 + np.sum(np.abs(null) >= abs(obs))) / (nperm + 1),
                effect_pooled=obs_p, p_pooled=(1 + np.sum(np.abs(null_p) >= abs(obs_p))) / (nperm + 1),
                n_rich=int(df.r.sum()), n_poor=int((~df.r).sum()), n_strata=len(groups),
                n_rich_matched=int(d.r.sum()), n_poor_matched=int((~d.r).sum()))


def bh(p):
    p = np.asarray(p, float); o = np.argsort(p); n = np.sum(~np.isnan(p))
    q = np.full_like(p, np.nan); ranked = p[o] * n / (np.arange(len(p)) + 1)
    q[o] = np.minimum.accumulate(ranked[::-1])[::-1]
    return np.minimum(q, 1)


def main():
    TG, IN, WR, ST = [], [], [], []
    banc_ref = None
    for ds in ["banc", "fafb"]:
        nt, st, sid, el = load(ds)
        cls = neuron_classes(nt)
        aff = nt[nt.id.isin(sid) & nt.cell_type.isin(st.cell_type)]
        aff_map = pd.Series(aff.cell_type.values, index=aff.id)
        ann = type_annotations(ds, nt, st, set(aff.id), banc_ref)
        if ds == "banc":
            banc_ref = ann[["cell_type", "cell_function", "body_part"]]
        base = st[["cell_type", "n", "f", "dcv_rich"]].rename(columns={"n": "n_neurons_axon", "f": "afferent_dcv"})
        base = base.merge(ann, on="cell_type", how="left")
        base.insert(0, "dataset", ds)
        pdcv, ppct = partner_dcv(nt)
        rich_cut = soma_thr[ds]
        for side, store in [("targets", TG), ("inputs", IN)]:
            ps = base.merge(partner_side(el, aff_map, pdcv, ppct, cls, rich_cut, side), on="cell_type", how="left")
            # sensitivity: local intrinsic partners only (ascending and descending neurons removed)
            loc = partner_side(el, aff_map, pdcv, ppct, cls, rich_cut, side, classes=("intrinsic_local",))
            ps = ps.merge(loc[["cell_type", "syn_measured", "partner_dcv_wmean"]].rename(columns={
                "syn_measured": "syn_measured_localonly", "partner_dcv_wmean": "partner_dcv_wmean_localonly"}),
                on="cell_type", how="left")
            ps["function_x_region"] = ps["cell_function"].astype(str) + " | " + ps["body_region"].astype(str)
            ps["used"] = ps.syn_measured.fillna(0) >= MIN_SYN_TYPE
            store.append(ps)
            u = ps[ps.used]
            for y in ["partner_dcv_wmean", "partner_dcv_pct_wmean", "partner_rich_share", "partner_dcv_wmean_localonly"]:
                uu = u[u.syn_measured_localonly.fillna(0) >= MIN_SYN_TYPE] if y.endswith("localonly") else u
                for strat in [None, "cell_function", "body_region", "function_x_region"]:
                    r = rho_perm(uu.afferent_dcv, uu[y], None if strat is None else uu[strat])
                    ST.append(dict(dataset=ds, side=side, measure=y, control=strat or "pooled", **r))
            # per-stratum rho (descriptive)
            for k, g in u.groupby("cell_function"):
                if len(g) >= 8:
                    ST.append(dict(dataset=ds, side=side, measure="partner_dcv_wmean",
                                   control=f"within:{k}", rho=stats.spearmanr(g.afferent_dcv, g.partner_dcv_wmean).statistic,
                                   p_perm=np.nan, n=len(g), n_strata=1))
        w = base.merge(wiring(el, aff_map, cls, nt), on="cell_type", how="left")
        WR.append(w)
        print(ds, "types", len(base), "rich", int(base.dcv_rich.sum()), "afferent neurons", len(aff_map))
    TG, IN, WR = pd.concat(TG), pd.concat(IN), pd.concat(WR)
    # wiring tests: rich vs poor within cell_function (primary) and pooled
    WT = []
    for ds, w in WR.groupby("dataset"):
        w = w[w.n_with_output.fillna(0) >= 1]
        for m in WIRING_METRICS:
            v = np.log10(w[m]) if m in LOG_METRICS else w[m]
            v = v.replace([-np.inf, np.inf], np.nan)
            rr = w.dcv_rich.astype(bool)
            r = strat_diff(v.values, w.dcv_rich.values, w.cell_function.values)
            r2 = strat_diff(v.values, w.dcv_rich.values, (w.cell_function.astype(str) + " | " + w.body_region.astype(str)).values)
            WT.append(dict(dataset=ds, metric=m, scale="log10" if m in LOG_METRICS else "share",
                           median_rich=w.loc[rr, m].median(), median_poor=w.loc[~rr, m].median(), **r,
                           effect_fxr=r2["effect"], p_fxr=r2["p_strat"], n_rich_matched_fxr=r2["n_rich_matched"]))
            # continuous version (no cut): within-cell_function rank correlation with afferent DCV
            ok = v.notna().values
            rc = rho_perm(w.afferent_dcv.values[ok], v.values[ok], w.cell_function.values[ok], nperm=2000)
            WT[-1].update(rho_within_function=rc["rho"], p_rho_within_function=rc["p_perm"])
    WT = pd.DataFrame(WT)
    WT["q_strat"] = np.nan
    for ds in WT.dataset.unique():
        k = WT.dataset == ds
        WT.loc[k, "q_strat"] = bh(WT.loc[k, "p_strat"].values)
    ST = pd.DataFrame(ST)
    TG.to_csv("data/derived/connectivity/afferent_connectivity_targets.csv", index=False)
    IN.to_csv("data/derived/connectivity/afferent_connectivity_inputs.csv", index=False)
    WR.to_csv("data/derived/connectivity/afferent_connectivity_wiring.csv", index=False)
    ST.to_csv("data/derived/connectivity/afferent_connectivity_stats.csv", index=False)
    WT.to_csv("data/derived/connectivity/afferent_connectivity_wiring_tests.csv", index=False)
    print(ST[ST.measure.eq("partner_dcv_wmean") & ~ST.control.str.startswith("within")].round(4).to_string())
    print(WT.round(4).to_string())


if __name__ == "__main__":
    main()
