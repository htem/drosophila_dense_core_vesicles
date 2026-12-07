#!/usr/bin/env python3
"""dcv_membrane_contact_stats.py -- the membrane-adjacent NP-DCV inventory from the O2 samples (python/presynapse/dcv_membrane_contact.py).

INPUT   <in_dir>/dmc_samples_<ds>.parquet, dmc_strata_<ds>.csv.gz, dmc_neurons_<ds>.csv.gz (O2), data/derived/presynapse/presyn_pools_cohort.csv
        (cell type, side, super class, group), data/derived/presynapse/presyn_pools_per_neuron.csv.gz (arbour cable near / away, panel 3h).
CALL    membrane-adjacent = 2D edge gap g2_p8 <= 16 nm (one 16-nm voxel); sensitivities: <= 32 nm, the 3D gap, centroid
        conventions p0 / p2. QC: segmentation label at the centroid == host, or >= 50% of the disc on the host.
WEIGHTS every sample carries w = stratum size / sampled (stratum = neuron x compartment x near), so weighted sums are counts.
OUTPUT  data/derived/dcv_membrane/dmc_<ds>_{pooled,neurons,types,tests,shares,calmatch}.csv (+ _summary.json)

    python python/presynapse/dcv_membrane_contact_stats.py <ds> <in_dir>
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

DER = "data/derived/dcv_membrane"
OUT = os.environ.get("DMC_OUT", DER)       # e.g. data/derived/dcv_membrane/capture06 for the capture-excluded run
# Efferent neurons are left out of analyses of their own presynapses (their axons are missing from the dataset). Every split that uses the neuron's OWN presynapses (near/away, <= 0.2 um T-bar, per-um near/away, their risk ratios)
# leaves out flow == EXCLUDE_FLOW neurons; overall, compartment, packet (caller-free n1) and mito rates keep them.
EXCLUDE_FLOW = "efferent"
CAP_MIN = os.environ.get("DMC_CAPTURE_MIN")   # drop neurons with soma capture < this (dmc_<ds>_capture.csv); NaN capture kept
COMPS = ["soma", "pn", "linker", "dendrite", "axon", "undet"]
B = 1000
SEED = 20261111
RULE = os.environ.get("DMC_RULE", "disc").split(":")   # "disc" (sections 1-3) or "mask:m_contact:5" (section 4)
SENS = (["adj", "adj2", "adj3d", "adj_p0", "adj_p2"] if RULE[0] == "disc" else
        ["adj", "adj_gap_only", "adj_c5", "adj_ext_only", "adj_disc"] if RULE[0].startswith("appose") else
        ["adj", "adj_k3", "adj_k7", "adj_sum", "adj_arc25", "adj_disc"])
MIN_TYPE = 1            # no minimum neuron count; reliability is encoded (n neurons), not excluded


def load(ds, d):
    S = pd.read_parquet(os.path.join(d, f"dmc_samples_{ds}.parquet"))
    S["root"] = S.root.astype("int64").astype(str)
    co = pd.read_csv("data/derived/presynapse/presyn_pools_cohort.csv", dtype={"id": str})
    co = co[co.dataset == ds][["id", "cell_type", "side", "super_class", "flow"]].rename(columns={"id": "root"})
    S = S.merge(co, on="root", how="left")
    n0 = len(S)
    S["qc"] = (S.seg_centre.astype("float") == S.root.astype(float)) | (S.disc_host_frac >= 0.5)
    S["qc"] &= S.g2_p8.notna()
    qc = dict(n_sampled=n0, n_qc_fail=int((~S.qc).sum()), share_centre_host=float((S.seg_centre.astype(float) == S.root.astype(float)).mean()))
    S = S[S.qc].copy()
    if CAP_MIN is not None:
        cp = pd.read_csv(os.path.join(DER, f"dmc_{ds}_capture.csv"), dtype={"root": str}).set_index("root").capture
        bad = set(cp[cp < float(CAP_MIN)].index)
        qc["capture_min"] = float(CAP_MIN); qc["n_neurons_capture_excluded"] = len(bad & set(S.root))
        qc["n_neurons_capture_missing"] = len(set(S.root) - set(cp.dropna().index))
        S = S[~S.root.isin(bad)].copy()
    S["adj_disc"] = S.g2_p8 <= 16
    if RULE[0] == "disc":
        S["adj"] = S.adj_disc
        S["adj2"] = S.g2_p8 <= 32
        S["adj3d"] = S.g3 <= 16
        S["adj_p0"] = S.g2_p0 <= 16
        S["adj_p2"] = S.g2_p2 <= 16
    elif RULE[0] in ("appose", "appose_nogap"):   # the frozen rule; oblique NP-DCVs excluded from both classes
        import json
        fr = json.load(open(os.path.join(DER, "frozen_rule_banc.json")))
        A = pd.read_parquet(os.path.join(d, f"dmc_appose_{ds}.parquet"))
        A["root"] = A.root.astype("int64").astype(str)
        n1 = len(S)
        S = S.merge(A.drop_duplicates(["group_id", "root"]), on=["group_id", "root"], how="left")
        assert len(S) == n1
        ok = (S.a_ok == True) & S.a_how.isin(["own", "other"])  # noqa: E712
        qc["n_appose_missing"] = int((~ok).sum()); qc["appose_how"] = S.a_how.value_counts(dropna=False).to_dict()
        S = S[ok].copy()
        obl = S.a_oblique.astype(bool)
        qc["n_oblique_excluded"] = int(obl.sum()); qc["w_share_oblique"] = float(S.w[obl].sum() / S.w.sum())
        S = S[~obl].copy()
        ext = S[fr["ext_col"]] >= fr["ext_thr"]
        if RULE[0] == "appose":
            gap_ok = S.a_gap_ratio.notna()
            qc["n_no_gap_measure"] = int((~gap_ok).sum()); S = S[gap_ok].copy(); ext = ext[gap_ok]
            S["adj"] = (S.a_gap_ratio < fr["tau"]) & ext
            S["adj_gap_only"] = S.a_gap_ratio < fr["tau"]
            S["adj_c5"] = (S.a_gap_ratio < fr["tau"]) & (S.a_contact >= 5)
        else:
            S["adj"] = ext
            S["adj_gap_only"] = ext
            S["adj_c5"] = S.a_contact >= 5
        S["adj_ext_only"] = S[fr["ext_col"]] >= fr["ext_thr"]
        S["adj_nb_root"] = S.adj & (S.a_nb_label == "other root")
        qc["frozen_rule"] = fr
    else:                                   # mask rule (report section 4): DMC_RULE=mask:<column>:<threshold>
        mp = os.path.join(d, f"dmc_mask_{ds}.parquet")
        M = pd.read_parquet(mp)
        M["root"] = M.root.astype("int64").astype(str)
        n1 = len(S)
        S = S.merge(M.drop_duplicates(["group_id", "root"]), on=["group_id", "root"], how="left")
        assert len(S) == n1
        okm = S.m_how.isin(["own", "other"]) & S.m_n.fillna(0).gt(0)
        qc["n_mask_missing"] = int((~okm).sum()); qc["mask_how"] = S.m_how.value_counts(dropna=False).to_dict()
        S = S[okm].copy()
        col, k = RULE[1], float(RULE[2])
        S["adj"] = S[col] >= k
        S["adj_k3"] = S.m_contact >= 3
        S["adj_k7"] = S.m_contact >= 7
        S["adj_sum"] = S.m_contact_sum >= k
        S["adj_arc25"] = S.m_arc >= 0.25
    S["adj_disc"] = S.adj_disc.astype(bool)
    S["tbar"] = S.d_pre <= 200
    # within-neuron caliber quintile (weighted by the stratum weights = over the neuron's NP-DCVs)
    def wq(g):
        o = np.argsort(g.r_node.to_numpy(), kind="stable")
        cw = np.cumsum(g.w.to_numpy()[o]) / g.w.sum()
        q = np.empty(len(g), int)
        q[o] = np.minimum((cw * 5 - 1e-9).astype(int), 4)
        return pd.Series(q, index=g.index)
    S["calq"] = S.groupby("root", group_keys=False).apply(wq)
    return S, qc


def wrate(g, col="adj"):
    return float(np.average(g[col], weights=g.w)) if len(g) and g.w.sum() > 0 else np.nan


def boot_ci(S, sel, col="adj", b=B):
    """pooled weighted rate with a neuron-bootstrap 95% CI"""
    g = S[sel]
    num = (g[col] * g.w).groupby(g.root).sum(); den = g.w.groupby(g.root).sum()
    est = num.sum() / den.sum()
    rng = np.random.default_rng(SEED)
    ids = num.index.to_numpy(); nu, de = num.to_numpy(), den.to_numpy()
    bs = []
    for _ in range(b):
        k = rng.integers(0, len(ids), len(ids))
        bs.append(nu[k].sum() / de[k].sum())
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return est, lo, hi, int(len(g)), int(len(ids))


def packet_k(S):
    v = S.n1.to_numpy(); w = S.w.to_numpy(); o = np.argsort(v)
    cw = np.cumsum(w[o]) / w.sum()
    return int(v[o][np.searchsorted(cw, 0.75)])


def per_neuron(S, groups):
    rows = []
    for (r, *_), g in S.groupby(["root", "cell_type", "side"], dropna=False):
        rec = dict(root=r, cell_type=g.cell_type.iloc[0], side=g.side.iloc[0], super_class=g.super_class.iloc[0], n=len(g))
        for name, sel in groups.items():
            h = g[sel(g)]
            rec[name] = wrate(h) if len(h) >= 3 else np.nan
            rec[name + "_n"] = len(h)
        rows.append(rec)
    return pd.DataFrame(rows)


def paired(types, a, b, label, side="all"):
    """paired Wilcoxon over types (every type, no minimum neurons) + a neuron-count-weighted sensitivity: weighted share of
    types with a > b and a sign-flip permutation test of the n-weighted mean difference (10,000 flips)"""
    t = types.dropna(subset=[a, b])
    if len(t) < 5:
        return dict(contrast=label, side=side, n_types=len(t), med_a=np.nan, med_b=np.nan, frac_a_gt_b=np.nan, p=np.nan,
                    wfrac_a_gt_b=np.nan, p_weighted=np.nan)
    p = stats.wilcoxon(t[a], t[b]).pvalue if (t[a] != t[b]).any() else 1.0
    w = t["n"].to_numpy(float) if "n" in t else np.ones(len(t))
    dlt = (t[a] - t[b]).to_numpy(float)
    obs = abs(np.sum(w * dlt) / w.sum())
    rng = np.random.default_rng(SEED)
    fl = rng.choice([-1.0, 1.0], size=(10000, len(dlt)))
    null = np.abs((fl * (w * dlt)).sum(1) / w.sum())
    return dict(contrast=label, side=side, n_types=len(t), med_a=float(t[a].median()), med_b=float(t[b].median()),
                frac_a_gt_b=float((t[a] > t[b]).mean()), p=float(p),
                wfrac_a_gt_b=float(np.sum(w * (dlt > 0)) / w.sum()), p_weighted=float((np.sum(null >= obs) + 1) / (len(null) + 1)))


def mh_rr(S, sel_a, sel_b, strata, b=1000):
    """Mantel-Haenszel risk ratio a vs b over strata (every stratum set starts with `root`, so each stratum lies inside one
    neuron); weighted counts; neuron-bootstrap 95% CI from per-neuron MH numerator / denominator sums"""
    assert strata[0] == "root"
    d = S.assign(_a=sel_a(S).astype(bool), _b=sel_b(S).astype(bool))
    d = d[d._a | d._b]
    d = d.assign(wa=d.w * d._a, wb=d.w * d._b, ea=d.w * d._a * d.adj, eb=d.w * d._b * d.adj)
    g = d.groupby(strata)[["wa", "wb", "ea", "eb"]].sum()
    g = g[(g.wa > 0) & (g.wb > 0)]
    T = g.wa + g.wb
    g = g.assign(num=g.ea * g.wb / T, den=g.eb * g.wa / T)
    r = g.groupby(level=0)[["num", "den"]].sum()
    est = r.num.sum() / r.den.sum() if r.den.sum() > 0 else np.nan
    rng = np.random.default_rng(SEED)
    nu, de = r.num.to_numpy(), r.den.to_numpy()
    bs = []
    for _ in range(b):
        k = rng.integers(0, len(nu), len(nu))
        bs.append(nu[k].sum() / de[k].sum() if de[k].sum() > 0 else np.nan)
    lo, hi = np.nanpercentile(bs, [2.5, 97.5]) if len(nu) else (np.nan, np.nan)
    return est, lo, hi


def main(ds, d):
    os.makedirs(OUT, exist_ok=True)
    S, qc = load(ds, d)
    k = packet_k(S)
    S["packet"] = S.n1 >= k
    if "pn_packet" not in S:
        print("WARNING: no pn_packet column (no Poisson-packet lookup for this dataset); those rows are left out", flush=True)
        S["pn_packet"] = None
    S["arbour"] = S.comp != "soma"
    S["pre_ok"] = (S.flow != EXCLUDE_FLOW).to_numpy()        # own presynapses complete (not efferent)
    eff = S.loc[~S.pre_ok, ["root", "cell_type"]].drop_duplicates()
    qc["exclude_flow"] = EXCLUDE_FLOW
    qc["presynapse_splits_excluded_neurons"] = int(eff.root.nunique())
    qc["presynapse_splits_excluded_types"] = int(eff.cell_type.dropna().nunique())
    qc["presynapse_splits_excluded_samples"] = int((~S.pre_ok).sum())
    # ---------------- pooled rates
    P = []
    defs = [("all", lambda g: np.ones(len(g), bool))] + [(f"comp={c}", (lambda c: lambda g: g.comp == c)(c)) for c in COMPS] + [
        ("arbour near (<=1 um)", lambda g: g.arbour & g.near & g.pre_ok), ("arbour away (>1 um)", lambda g: g.arbour & ~g.near & g.pre_ok),
        ("arbour <=0.2 um", lambda g: g.arbour & g.tbar & g.pre_ok),
        ("arbour near (<=1 um), incl. efferent", lambda g: g.arbour & g.near),
        ("arbour away (>1 um), incl. efferent", lambda g: g.arbour & ~g.near),
        ("arbour <=0.2 um, incl. efferent", lambda g: g.arbour & g.tbar),
        ("in packet (n1>=k)", lambda g: g.packet), ("outside packet", lambda g: ~g.packet),
        ("arbour in packet", lambda g: g.arbour & g.packet), ("arbour outside packet", lambda g: g.arbour & ~g.packet),
        ("pn Poisson packet", lambda g: (g.comp == "pn") & (g.pn_packet == True)),  # noqa: E712
        ("pn not in Poisson packet", lambda g: (g.comp == "pn") & (g.pn_packet == False))]  # noqa: E712
    for name, sel in defs:
        for col in SENS:
            m = sel(S)
            if m.sum() == 0:
                continue
            e, lo, hi, n, nn = boot_ci(S, m, col, b=B if col == "adj" else 200)
            P.append(dict(group=name, call=col, rate=e, lo=lo, hi=hi, n_samples=n, n_neurons=nn))
    P = pd.DataFrame(P)
    P.to_csv(os.path.join(OUT, f"dmc_{ds}_pooled.csv"), index=False)
    # ---------------- compartment shares (all NP-DCVs vs membrane-adjacent)
    sh = S.groupby("comp").apply(lambda g: pd.Series(dict(all_w=g.w.sum(), adj_w=(g.w * g.adj).sum()))).reindex(COMPS).fillna(0)
    sh["share_all"] = sh.all_w / sh.all_w.sum(); sh["share_adj"] = sh.adj_w / sh.adj_w.sum()
    for sd in ["left", "right"]:
        g = S[S.side == sd]
        s2 = g.groupby("comp").apply(lambda h: (h.w * h.adj).sum()).reindex(COMPS).fillna(0)
        sh[f"share_adj_{sd}"] = s2 / s2.sum()
    sh.reset_index().to_csv(os.path.join(OUT, f"dmc_{ds}_shares.csv"), index=False)
    # ---------------- per neuron, per type, paired tests
    G = {f"r_{c}": (lambda c: lambda g: g.comp == c)(c) for c in COMPS}
    G.update(r_near=lambda g: g.arbour & g.near & g.pre_ok, r_away=lambda g: g.arbour & ~g.near & g.pre_ok,
             r_tbar=lambda g: g.arbour & g.tbar & g.pre_ok,
             r_pk=lambda g: g.arbour & g.packet, r_nopk=lambda g: g.arbour & ~g.packet, r_all=lambda g: np.ones(len(g), bool))
    N = per_neuron(S, G)
    pools = pd.read_csv("data/derived/presynapse/presyn_pools_per_neuron.csv.gz", dtype={"id": str})
    pools = pools[(pools.dataset == ds) & (pools.comp == "arbour")][["id", "pre_um", "ext_um", "cable_near_um", "cable_elig_um",
                                                                      "n_syn", "n_off", "group"]].rename(columns={"id": "root"})
    N = N.merge(pools, on="root", how="left")
    N["adj_near_um"] = N.pre_um * N.r_near        # NaN for efferent neurons (r_near / r_away are)
    N["adj_away_um"] = N.ext_um * N.r_away
    N.to_csv(os.path.join(OUT, f"dmc_{ds}_neurons.csv.gz"), index=False)
    cols = [c for c in N.columns if c.startswith("r_") and not c.endswith("_n")] + ["adj_near_um", "adj_away_um", "pre_um", "ext_um"]
    def types_of(Nx):
        t = Nx.dropna(subset=["cell_type"]).groupby("cell_type")
        T = t[cols].median()
        T["n"] = t.size(); T["n_left"] = t.side.apply(lambda s: (s == "left").sum()); T["n_right"] = t.side.apply(lambda s: (s == "right").sum())
        T["super_class"] = t.super_class.agg(lambda s: s.mode().iat[0] if len(s.mode()) else np.nan)
        T["group"] = t.group.agg(lambda s: s.mode().iat[0] if len(s.dropna()) else np.nan)
        return T[T.n >= MIN_TYPE].reset_index()
    T = types_of(N)
    T.to_csv(os.path.join(OUT, f"dmc_{ds}_types.csv"), index=False)
    tests = []
    for side in ["all", "left", "right"]:
        Tx = T if side == "all" else types_of(N[N.side == side].assign()) if False else None
        if side != "all":
            Nx = N[N.side == side]
            t = Nx.dropna(subset=["cell_type"]).groupby("cell_type")
            Tx = t[cols].median(); Tx["n"] = t.size(); Tx = Tx.reset_index()   # every type with >= 1 neuron on that side
        for a, b, lab in [("r_near", "r_away", "near vs away (arbour)"), ("r_tbar", "r_away", "<=0.2 um vs away"),
                          ("r_pk", "r_nopk", "in vs outside packet (arbour)"), ("r_axon", "r_dendrite", "axon vs dendrite"),
                          ("r_axon", "r_pn", "axon vs primary neurite"), ("r_soma", "r_axon", "soma vs axon"),
                          ("r_linker", "r_axon", "linker vs axon"), ("r_dendrite", "r_pn", "dendrite vs primary neurite"),
                          ("adj_near_um", "adj_away_um", "adjacent per um near vs away")]:
            tests.append(paired(Tx, a, b, lab, side))
    # caliber-matched (within-neuron radius quintile x neuron strata)
    cm = []
    A = S[S.arbour & S.pre_ok]
    e, lo, hi = mh_rr(A, lambda g: g.near, lambda g: ~g.near, ["root", "calq"])
    e0 = wrate(A[A.near]) / wrate(A[~A.near])
    cm.append(dict(contrast="near vs away (arbour)", rr_raw=e0, rr_cal=e, lo=lo, hi=hi))
    A2 = S[S.arbour]
    e, lo, hi = mh_rr(A2, lambda g: g.near, lambda g: ~g.near, ["root", "calq"])
    cm.append(dict(contrast="near vs away (arbour), incl. efferent", rr_raw=wrate(A2[A2.near]) / wrate(A2[~A2.near]), rr_cal=e, lo=lo, hi=hi))
    A = S[S.arbour]
    e, lo, hi = mh_rr(A, lambda g: g.packet, lambda g: ~g.packet, ["root", "calq"])
    cm.append(dict(contrast="in vs outside packet (arbour)", rr_raw=wrate(A[A.packet]) / wrate(A[~A.packet]), rr_cal=e, lo=lo, hi=hi))
    for c in ["soma", "pn", "linker", "dendrite"]:
        e, lo, hi = mh_rr(S, (lambda c: lambda g: g.comp == c)(c), lambda g: g.comp == "axon", ["root", "calq"])
        cm.append(dict(contrast=f"{c} vs axon", rr_raw=wrate(S[S.comp == c]) / wrate(S[S.comp == "axon"]), rr_cal=e, lo=lo, hi=hi))
    # caliber-standardised compartment rates (direct standardisation to the pooled quintile mix)
    mix = S.groupby("calq").w.sum() / S.w.sum()
    std = {}
    for c in COMPS:
        g = S[S.comp == c]
        rq = g.groupby("calq").apply(lambda h: wrate(h))
        std[c] = float((rq.reindex(mix.index) * mix).sum() / mix[rq.reindex(mix.index).notna()].sum()) if len(rq) else np.nan
    # ---------------- mitochondria. (i) DCV side: share with an own mitochondrion centroid within 1 / 0.5 um,
    # membrane-adjacent vs not, within neuron x compartment (MH) and + caliber quintile; (ii) mito side, normalised per DCV:
    # own mitochondria within 1 um per membrane-adjacent vs per non-adjacent NP-DCV.
    mit = []
    if "d_mito" in S and np.isfinite(S.d_mito).any():
        Sm = S[S.root.isin(S.loc[np.isfinite(S.d_mito), "root"].unique())].copy()
        Sm["m1"] = Sm.d_mito <= 1000; Sm["m05"] = Sm.d_mito <= 500
        for col in ["m1", "m05"]:
            Sx = Sm.assign(adj_save=Sm.adj, adj=Sm[col])        # mh_rr scores `adj`: here the outcome is the mito flag
            for strata, lab in [(["root", "comp"], "neuron x compartment"), (["root", "comp", "calq"], "neuron x compartment x caliber")]:
                e, lo, hi = mh_rr(Sx, lambda g: g.adj_save, lambda g: ~g.adj_save, strata)
                mit.append(dict(measure=f"share with mito {'1' if col == 'm1' else '0.5'} um", strata=lab, rr=e, lo=lo, hi=hi,
                                rate_adj=wrate(Sx[Sx.adj_save]), rate_non=wrate(Sx[~Sx.adj_save])))
        # (ii) mitochondria within 1 um per DCV of each class
        Sx = Sm.assign(adj_save=Sm.adj, adj=Sm.n_mito_1.astype(float))
        e, lo, hi = mh_rr(Sx, lambda g: g.adj_save, lambda g: ~g.adj_save, ["root", "comp"])
        mit.append(dict(measure="mitochondria within 1 um per DCV", strata="neuron x compartment", rr=e, lo=lo, hi=hi,
                        rate_adj=float(np.average(Sm.n_mito_1[Sm.adj], weights=Sm.w[Sm.adj])),
                        rate_non=float(np.average(Sm.n_mito_1[~Sm.adj], weights=Sm.w[~Sm.adj]))))
    else:
        print("WARNING: no mitochondria distances in the samples; mito analyses skipped", flush=True)
    if mit:
        Sm2 = Sm.assign(adj_flag=Sm.adj)
        rows = []
        for r, g in Sm2.groupby("root"):
            a, b = g[g.adj_flag], g[~g.adj_flag]
            if len(a) >= 3 and len(b) >= 3:
                rows.append(dict(root=r, cell_type=g.cell_type.iloc[0], side=g.side.iloc[0],
                                 m1_adj=float(np.average(a.m1, weights=a.w)), m1_non=float(np.average(b.m1, weights=b.w)),
                                 nm_adj=float(np.average(a.n_mito_1, weights=a.w)), nm_non=float(np.average(b.n_mito_1, weights=b.w))))
        Nm = pd.DataFrame(rows)
        Nm.to_csv(os.path.join(OUT, f"dmc_{ds}_mito_neurons.csv.gz"), index=False)
        for side in ["all", "left", "right"]:
            Nx = Nm if side == "all" else Nm[Nm.side == side]
            t = Nx.dropna(subset=["cell_type"]).groupby("cell_type")
            Tm = t[["m1_adj", "m1_non", "nm_adj", "nm_non"]].median(); Tm["n"] = t.size(); Tm = Tm.reset_index()
            tests.append(paired(Tm, "m1_adj", "m1_non", "mito within 1 um: adjacent vs not", side))
            tests.append(paired(Tm, "nm_adj", "nm_non", "mitochondria per DCV within 1 um: adjacent vs not", side))
        pd.DataFrame(mit).to_csv(os.path.join(OUT, f"dmc_{ds}_mito.csv"), index=False)
        print(pd.DataFrame(mit).round(3).to_string(index=False))
    CM = pd.DataFrame(cm)
    CM.to_csv(os.path.join(OUT, f"dmc_{ds}_calmatch.csv"), index=False)
    pd.DataFrame(tests).to_csv(os.path.join(OUT, f"dmc_{ds}_tests.csv"), index=False)
    summ = dict(qc, rule=":".join(RULE), packet_k=k, n_neurons=int(S.root.nunique()), n_types=int(len(T)), comp_rate_calstd=std,
                nn_label0_share=float((S.nn_label == 0).mean()), r_nm_median=float(S.r_nm.median()),
                gap_wmean_nm=float(np.average(S.g2_p8, weights=S.w)))
    _nan = lambda v: (None if isinstance(v, float) and v != v else {k: _nan(x) for k, x in v.items()} if isinstance(v, dict) else v)  # strict JSON for R
    json.dump(_nan(summ), open(os.path.join(OUT, f"dmc_{ds}_summary.json"), "w"), indent=1, default=float)
    print(json.dumps(summ, indent=1, default=float))
    print(P[P.call == "adj"].round(4).to_string(index=False))
    print(pd.DataFrame(tests).round(4).to_string(index=False))
    print(CM.round(3).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
