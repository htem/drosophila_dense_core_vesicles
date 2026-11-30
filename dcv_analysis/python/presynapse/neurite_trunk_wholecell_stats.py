#!/usr/bin/env python3
"""Whole-cell packet features from python/presynapse/neurite_trunk_wholecell.py at its defaults (since 2026-11-24: soma-zone NP-DCVs excluded
before the scan, packets <= 1 um of cable; O2 run record packet_calibration_20261124/wc.sh). The Figure 3h panel draws the
shuffle-calibrated ratios of python/presynapse/packet_calibration_summary.py; the ratios here (observed packets vs local chance, full cohort)
go to the panel's sidecar and the numbers.
Rows (packets at feature / chance): own presynapse, own postsynapse, mitochondrion, branch point (nat prune_twigs 5 um),
bouton (k 1.5), near the nucleus (<= 10 um from the surface), caliber. Per row: vs chance on the local cable (+-10 um
geodesic shift, K = 20) and the same-caliber chance (null pieces in the packet window's radius tercile); near nucleus
also vs the same-soma-distance chance (pieces at the packet's geodesic distance from the soma +-1 um, anywhere).
Ratio = sum over packets of observed / sum of chance (caliber: exp mean log ratio); 95% CI = 200 bootstraps over
CELL TYPES (ASB 2026-11-11: resample types with replacement, each type's neurons as measured; FAFB cell_type, BANC
fafb_cell_type then cell_type; an untyped neuron is its own unit).
AGREEMENT RULE (pre-stated 2026-11-11, before the values were re-read): a row is kept on the panel only if, for the main
model (chance on the local cable), FAFB and BANC agree in direction (both > 1 or both < 1) AND |log2 FAFB - log2 BANC| < 1
(fold estimates within 2x). Rows failing it are listed in wc_stats.txt and the report, not drawn. Bouton contrast: share of boutons vs of presynapse-free swellings that overlap a packet, Mantel-Haenszel risk
ratio stratified by neuron x swelling cable tercile x peak-ratio tercile (k 1.3 / 1.5 / 2), bootstrap over neurons.
Efferent neurons are excluded (ASB 2026-11-19; python/common/presyn_flow_rule.py): their own presynapses are incomplete.
Writes data/derived/neurite_trunk/wc_features.csv, wc_bouton_contrast.csv, wc_summary.csv (per dataset: neurons, efferent
exclusions, packets, share of NP-DCVs outside the soma zone in packets, packet cable), wc_stats.txt.
"""
import os
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common.presyn_flow_rule import drop_efferent, rule_line  # noqa: E402

SRC = sys.argv[1] if len(sys.argv) > 1 else "data/cache/primary_neurite/wc"
DER = "data/derived/neurite_trunk"
B = 200
rng = np.random.default_rng(20261111)
ROWS = [("presyn", "pre"), ("postsyn", "post"), ("mito", "mito"), ("branch", "branch"), ("bouton", "bouton_1.5"),
        ("nucleus", "nuc10")]


TYPE = {}                                                     # id -> cell type (bootstrap unit), set per dataset in main()


def unit(ids):
    return pd.Series([TYPE.get(i, i) for i in ids], index=getattr(ids, "index", None))


def boot(d, f):
    d = d.assign(u=unit(d.id).to_numpy())
    s = d.groupby("u")[["o", "e"]].sum()
    ids = s.index.to_numpy()
    est = s.o.sum() / s.e.sum()
    bs = []
    for _ in range(B):
        k = rng.integers(len(ids), size=len(ids))
        bs.append(s.o.to_numpy()[k].sum() / s.e.to_numpy()[k].sum())
    return est, *np.quantile(bs, [0.025, 0.975])


def oe(P, col, null):
    d = P[["id", col, null]].dropna().rename(columns={col: "o", null: "e"})
    if not len(d) or d.e.sum() == 0:
        return dict(oe=np.nan, lo=np.nan, hi=np.nan, obs=np.nan, exp=np.nan, n_packets=len(d), n_neurons=d.id.nunique())
    est, lo, hi = boot(d, None)
    return dict(oe=est, lo=lo, hi=hi, obs=d.o.mean(), exp=d.e.mean(), n_packets=len(d), n_neurons=d.id.nunique())


def cal(P):
    d = P[["id", "calibre", "calibre_null"]].dropna()
    x = np.log(d.calibre) - d.calibre_null
    g = pd.DataFrame(dict(u=unit(d.id).to_numpy(), x=x.to_numpy())).groupby("u").x.agg(["sum", "size"])
    est = np.exp(g["sum"].sum() / g["size"].sum())
    bs = []
    for _ in range(B):
        k = rng.integers(len(g), size=len(g))
        bs.append(np.exp(g["sum"].to_numpy()[k].sum() / g["size"].to_numpy()[k].sum()))
    return dict(oe=est, lo=np.quantile(bs, 0.025), hi=np.quantile(bs, 0.975), obs=np.nan, exp=np.nan, n_packets=len(d),
                n_neurons=d.id.nunique())


def mh(S):
    S = S.copy()
    S["ct"] = pd.qcut(S.cable_um, 3, labels=False, duplicates="drop")
    S["rt"] = pd.qcut(S.peak_ratio, 3, labels=False, duplicates="drop")
    S["st"] = S.id.astype(str) + "_" + S.ct.astype(str) + "_" + S.rt.astype(str)
    t = S.groupby(["id", "st"]).apply(lambda g: pd.Series(dict(a=(g.presyn & g.packet).sum(), n1=g.presyn.sum(),
                                                                c=(~g.presyn & g.packet).sum(), n0=(~g.presyn).sum())))
    t = t[(t.n1 > 0) & (t.n0 > 0)].reset_index()
    t["N"] = t.n1 + t.n0
    uu = unit(t.id).to_numpy()
    num = (t.a * t.n0 / t.N).groupby(uu).sum(); den = (t.c * t.n1 / t.N).groupby(uu).sum()
    est = num.sum() / den.sum()
    ids = num.index.to_numpy(); bs = []
    for _ in range(B):
        k = rng.integers(len(ids), size=len(ids))
        bs.append(num.to_numpy()[k].sum() / den.to_numpy()[k].sum())
    raw1 = S[S.presyn].packet.mean(); raw0 = S[~S.presyn].packet.mean()
    return dict(rr_mh=est, lo=np.quantile(bs, 0.025), hi=np.quantile(bs, 0.975), share_bouton=raw1, share_swell0=raw0,
                n_bouton=int(S.presyn.sum()), n_swell0=int((~S.presyn).sum()), n_strata=len(t), n_neurons=len(ids))


def main():
    out, con, L, EX, SUM = [], [], [], [], []
    import os
    for ds in ("banc", "fafb"):
        if not os.path.exists(f"{SRC}/wc_packets_{ds}.csv.gz"):
            L.append(f"{ds.upper()}: ABSENT ({SRC}/wc_packets_{ds}.csv.gz)"); continue
        tn = pd.read_csv(f"{DER}/trunk_neurons_all_pn_{ds}.csv.gz", dtype={"id": str}, usecols=["id", "cell_type"], low_memory=False)
        if ds == "banc":
            A = pd.read_feather("data/banc/banc_888_annotations_cache.feather", columns=["root_id", "fafb_cell_type"])
            A = A.assign(id=A.root_id.astype(str)).drop_duplicates("id")[["id", "fafb_cell_type"]]
            tn = tn.merge(A, on="id", how="left"); tn["cell_type"] = tn.fafb_cell_type.fillna(tn.cell_type)
        TYPE.clear(); TYPE.update({i: t for i, t in zip(tn.id, tn.cell_type) if isinstance(t, str) and t})
        P = pd.read_csv(f"{SRC}/wc_packets_{ds}.csv.gz", dtype={"id": str})
        N = pd.read_csv(f"{SRC}/wc_neurons_{ds}.csv.gz", dtype={"id": str})
        # EFFERENT RULE (ASB 2026-11-19; python/common/presyn_flow_rule.py): the panel is about packets at own presynapses, and an
        # efferent neuron's axon leaves the dataset, so its own presynapses are incomplete -> the whole cohort drops efferents.
        N = N.assign(cell_type=N.id.map(TYPE))
        N, ex = drop_efferent(N, ds)
        P = P[P.id.isin(set(N.id))]
        EX.append(ex)
        SUM.append(dict(dataset=ds, n_neurons=len(N), n_efferent_excluded=ex["n_neurons"], n_efferent_types=ex["n_types"],
                        n_packets=len(P), neurons_with_packet=P.id.nunique(), np_outside_soma=int(N.n_np.sum()),
                        np_soma_zone=int(N.n_soma_zone.sum()),
                        share_in_packets_pooled=float((N.share_in_packets * N.n_np).sum() / N.n_np.sum()),
                        share_in_packets_median=float(N.share_in_packets.median()),
                        soma_zone_share_median=float((N.n_soma_zone / (N.n_soma_zone + N.n_np)).median()),
                        packet_cable_um_median=float(P.cable_um.median()), packet_np_median=float(P.n_dcv.median()),
                        component_cable_um_median=float(P.comp_cable_um.median())))
        L.append(f"{ds.upper()}: {len(N):,} neurons (primary-neurite cohort, soma root); {len(P):,} whole-cell packets on "
                 f"{P.id.nunique():,} neurons ({P.id.nunique()/len(N)*100:.0f}%); median {P.groupby('id').size().median():.0f} per neuron "
                 f"with any; NP-DCVs in packets median share {N.share_in_packets.median():.3f} (pooled {(N.share_in_packets * N.n_np).sum() / N.n_np.sum():.3f}); "
                 f"soma-zone NP-DCVs excluded before the scan median share {(N.n_soma_zone / (N.n_soma_zone + N.n_np)).median():.3f}; "
                 f"packet cable median {P.cable_um.median():.2f} um (component before the 1 um split median {P.comp_cable_um.median():.2f} um); "
                 f"packet size median {P.n_dcv.median():.0f}; "
                 f"window radius median {P.R_um.median():.2f} um; nat branch points per neuron median {N.n_bp_nodes.median():.0f}; "
                 f"axon cable share median {(N.axon_cable_um / N.cable_um).median():.2f}; nucleus source {N.nuc_source.value_counts().to_dict()}")
        for name, col in ROWS:
            r = oe(P, col, col + "_null"); out.append(dict(dataset=ds, feature=name, chance="cable", **r))
            r = oe(P[P.n_cal >= 3], col, col + "_cal_null"); out.append(dict(dataset=ds, feature=name, chance="same caliber", **r))
        for X in (5, 10, 15):
            if f"nuc{X}_geo_null" in P:
                r = oe(P, f"nuc{X}", f"nuc{X}_geo_null"); out.append(dict(dataset=ds, feature=f"nucleus_{X}um", chance="same soma distance", **r))
                r = oe(P, f"nuc{X}", f"nuc{X}_null"); out.append(dict(dataset=ds, feature=f"nucleus_{X}um", chance="cable", **r))
        for k in ("1.3", "2.0"):
            r = oe(P, f"bouton_{k}", f"bouton_{k}_null"); out.append(dict(dataset=ds, feature=f"bouton_k{k}", chance="cable", **r))
        for k in ("1.3", "1.5", "2.0"):
            r = oe(P, f"swell0_{k}", f"swell0_{k}_null"); out.append(dict(dataset=ds, feature=f"swell0_k{k}", chance="cable", **r))
        out.append(dict(dataset=ds, feature="caliber", chance="cable", **cal(P)))
        S = pd.read_csv(f"{SRC}/wc_swell_{ds}.csv.gz", dtype={"id": str})
        S = S[S.id.isin(set(N.id))]
        S["presyn"] = S.presyn.astype(str).str.lower().eq("true"); S["packet"] = S.packet.astype(str).str.lower().eq("true")
        for k in (1.3, 1.5, 2.0):
            Sk = S[np.isclose(S.k, k)]
            r = mh(Sk); con.append(dict(dataset=ds, k=k, **r))
            L.append(f"{ds.upper()} swellings k {k}: {len(Sk):,} ({r['n_bouton']:,} boutons, {r['n_swell0']:,} without presynapse) on "
                     f"{Sk.id.nunique():,} neurons; overlap a packet: boutons {r['share_bouton']:.3f}, presynapse-free {r['share_swell0']:.3f}; "
                     f"MH risk ratio (neuron x cable x peak-ratio strata) {r['rr_mh']:.2f} [{r['lo']:.2f}, {r['hi']:.2f}] over {r['n_neurons']:,} cell types (bootstrap units)")
    L.append(rule_line(EX))
    F = pd.DataFrame(out)
    C = pd.DataFrame(con)
    # agreement rule on the main model (chance on the local cable), per drawn row
    main = F[(F.chance == "cable") & F.feature.isin([r[0] for r in ROWS] + ["caliber"])][["dataset", "feature", "oe"]]
    bc = C[np.isclose(C.k, 1.5)][["dataset", "rr_mh"]].assign(feature="bouton_vs_swell").rename(columns={"rr_mh": "oe"})
    W = pd.concat([main, bc]).pivot(index="feature", columns="dataset", values="oe")
    W["same_direction"] = np.sign(np.log(W.fafb)) == np.sign(np.log(W.banc))
    W["log2_diff"] = (np.log2(W.fafb) - np.log2(W.banc)).abs()
    W["keep"] = W.same_direction & (W.log2_diff < 1) & W.fafb.notna() & W.banc.notna()
    W.reset_index().to_csv(f"{DER}/wc_agreement.csv", index=False, float_format="%.4g")
    L.append("AGREEMENT RULE (pre-stated): keep a row only if FAFB and BANC agree in direction and |log2 FAFB - log2 BANC| < 1 (main model, chance on the local cable).")
    for ftr, r in W.iterrows():
        L.append(f"  {ftr}: FAFB {r.fafb:.2f}, BANC {r.banc:.2f}, |log2 diff| {r.log2_diff:.2f}, same direction {bool(r.same_direction)} -> "
                 f"{'KEEP' if r.keep else 'DROP'}")
    F.to_csv(f"{DER}/wc_features.csv", index=False, float_format="%.5g")
    pd.DataFrame(SUM).to_csv(f"{DER}/wc_summary.csv", index=False, float_format="%.5g")
    C.to_csv(f"{DER}/wc_bouton_contrast.csv", index=False, float_format="%.5g")
    for r in F.itertuples():
        L.append(f"  {r.dataset} {r.feature} vs {r.chance}: {r.oe:.2f} [{r.lo:.2f}, {r.hi:.2f}] (obs {r.obs:.3f}, chance {r.exp:.3f}; "
                 f"{r.n_packets:,} packets, {r.n_neurons:,} neurons)")
    open(f"{DER}/wc_stats.txt", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
