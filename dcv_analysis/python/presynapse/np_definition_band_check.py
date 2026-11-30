#!/usr/bin/env python3
"""Check 1 analysis (laptop, repo root as cwd). Near-presynapse O/E (share of DCVs within 1 um of own T-bar sites over the share
of cable VOLUME within 1 um; R/analysis/tbar_bands_oe.R oe_near, whole arbor, T-bar medoid, uniform-volume null) for three DCV
sets of the capped triage sample, with the published null counts reused.
Scoring per set as tbar_bands_oe.R: n_o >= 20, n_sites >= 5, >= 5 expected DCVs in each of az / peri / extra; group core
(presyn_pools_per_neuron.csv.gz), efferent neurons removed (python/common/presyn_flow_rule.py).
Usage: LOOSE=1 python3 python/presynapse/np_definition_band_check.py <obs3 dir with <ds>_obs3_*.csv.gz> [<out dir>]
With <out dir> it also writes np_band_check_per_neuron.csv.gz (one row per neuron measured with status ok: capped sample size, per-set
counts, whole-arbor near O/E and scored flag per set, group and efferent flag) and np_band_check_summary.json (the numbers printed below).
The LOOSE scoring (n * e_near >= 5 instead of >= 5 expected in each band) is the run behind check1_report_loose.txt and numbers.R.
The obs3 band counts come from the O2 run (O2 script np_definition_checks/: c1_prep.sh -> check1_prep_det.py; c1_obs.sh -> check1_bands_obs3.R, 2026-11-29,
/n/data1/hms/neurobio/wilson/dcv_ssl/checks1129/out); the null counts are the committed tbar_bands_counts_<ds>.csv.gz (src vol)."""
import json
import glob, os, sys, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from scipy.stats import wilcoxon, spearmanr
sys.path.insert(0, "python"); from common.presyn_flow_rule import drop_efferent

OBS = sys.argv[1]; OUTD = sys.argv[2] if len(sys.argv) > 2 else None
pern, summ = [], {}
B = dict(az=["b0", "b1"], peri=["b2", "b3"], extra=["b4"], near=["b0", "b1", "b2", "b3"])
pn = pd.read_csv("data/derived/presynapse/presyn_pools_per_neuron.csv.gz", dtype={"id": str})
pn = pn[pn.comp == "arbour"][["dataset", "id", "cell_type", "fafb_cell_type", "group", "side"]].drop_duplicates(["dataset", "id"])
TYPES = ["s-LNv", "l-LNv", "DN1a", "DN1pA", "EL", "EPG", "DNc01", "DNc02", "CB1026", "Lat", "CB1508", "FB7J", "CB1215", "SMP540"]
q = lambda x: f"{np.median(x):.2f} [IQR {np.quantile(x, .25):.2f} to {np.quantile(x, .75):.2f}]"
pertype = []
for ds in ("banc", "fafb"):
    cn = pd.read_csv(f"data/derived/tbar_bands/tbar_bands_counts_{ds}.csv.gz", dtype={"id": str})
    me = pd.read_csv(f"data/derived/tbar_bands/tbar_bands_meta_{ds}.csv.gz", dtype={"id": str})
    cn = cn[(cn.comp == "arbour") & (cn.ref == "site")]
    ex = cn[cn.src == "vol"].copy(); pub = cn[cn.src == "obs"].copy()
    for b, cols in B.items():
        ex["e_" + b] = ex[cols].sum(1) / ex.n
    ex = ex[["id"] + ["e_" + b for b in B]].merge(me[me.comp == "arbour"][["id", "n_sites"]], on="id")
    f = sorted(glob.glob(f"{OBS}/{ds}_obs3_*.csv.gz"))
    o = pd.concat([pd.read_csv(x, dtype={"id": str}) for x in f], ignore_index=True)
    st = o.drop_duplicates("id").status.value_counts().to_dict()
    o = o[o.status == "ok"]
    # capped sample per neuron: n_capped (<= 256 DCVs) and n_set (DCVs of each set within it), one value per neuron and set
    cap = o.drop_duplicates(["id", "set"]).pivot(index="id", columns="set", values="n_set").add_prefix("nset_")
    cap["n_capped"] = o.drop_duplicates("id").set_index("id").n_capped.reindex(cap.index)
    cap = cap.reset_index()
    summ[ds] = dict(status=st, neurons_ok=int(len(cap)), capped_dcvs=int(cap.n_capped.sum()),
                    tri_np_dcvs=int(cap.nset_tri_np.sum()), core3_np_dcvs=int(cap.nset_core3_np.sum()),
                    tri_np_share_pooled=float(cap.nset_tri_np.sum() / cap.n_capped.sum()))
    o = o[o.comp == "arbour"]
    # published core3 O/E (all NP-DCVs of the neuron, not capped) for harness validation
    pub["near_o"] = pub[B["near"]].sum(1) / pub.n
    pub = pub[["id", "n", "near_o"]].rename(columns={"n": "n_pub"})
    rows = []
    for s, g in o.groupby("set"):
        g = g.merge(ex, on="id")
        for b, cols in B.items():
            g["oe_" + b] = (g[cols].sum(1) / g.n) / g["e_" + b]
        g["scored"] = ((g.n >= 20) & (g.n_sites >= 5) & (g.n * g.e_near >= 5)) if os.environ.get("LOOSE") else ((g.n >= 20) & (g.n_sites >= 5) & (g.n * g.e_az >= 5) & (g.n * g.e_peri >= 5) & (g.n * g.e_extra >= 5))
        g["set"] = s; rows.append(g)
    a = pd.concat(rows).merge(pn[pn.dataset == ds], on="id", how="left")
    a_all = a.copy()
    a, exd = drop_efferent(a, ds)
    eff_ids = set(a_all.id) - set(a.id)
    print(f"\n===== {ds.upper()}  obs3 tasks {len(f)}; status {st}; efferent removed {exd['n_neurons']} neurons ({exd['n_types']} types)")
    print(f"  measured whole-arbor neurons with a null row: {a.id.nunique():,}; group: {a.drop_duplicates('id').group.value_counts().to_dict()}")
    a = a[a.group == "core"]
    w = a.pivot_table(index=["id", "cell_type", "fafb_cell_type", "side"], columns="set", values=["oe_near", "scored", "n"], aggfunc="first")
    w.columns = [f"{x}_{y}" for x, y in w.columns]; w = w.reset_index()
    wa = a_all.pivot_table(index="id", columns="set", values=["oe_near", "scored"], aggfunc="first")
    wa.columns = [f"{x}_{y}" for x, y in wa.columns]
    meta = pn[pn.dataset == ds][["id", "cell_type", "group"]]
    pt_ = cap.merge(meta, on="id", how="left").merge(wa.reset_index(), on="id", how="left")
    pt_.insert(0, "dataset", ds); pt_["efferent"] = pt_.id.isin(eff_ids)
    pern.append(pt_)
    # validation: core3 on the capped sample vs the published core3 O/E (all NP-DCVs)
    v = w.merge(pub.merge(ex[["id", "e_near"]], on="id"), on="id")
    v["oe_pub"] = v.near_o / v.e_near
    vv = v[(v.scored_core3_np == True) & (v.n_pub >= 20)]
    r = spearmanr(np.log2(vv.oe_near_core3_np), np.log2(vv.oe_pub)).statistic
    print(f"  HARNESS CHECK core3 capped vs published (all NP-DCVs, src obs): n {len(vv):,}, Spearman of log2 O/E {r:.3f}; "
          f"median log2 O/E capped {np.median(np.log2(vv.oe_near_core3_np)):.2f} vs published {np.median(np.log2(vv.oe_pub)):.2f}")
    for s in ("tri_np", "core3_np", "all"):
        x = w[w[f"scored_{s}"] == True]; l = np.log2(x[f"oe_near_{s}"]); l = l[np.isfinite(l)]
        print(f"  {s:9s} scored neurons {len(l):,} (types {x.cell_type.nunique():,}): median log2 near O/E {q(l)}; "
              f"share > 0 {np.mean(l > 0):.1%}; median fold {2 ** np.median(l):.2f}")
    p = w[(w.scored_tri_np == True) & (w.scored_core3_np == True)].copy()
    p["lt"] = np.log2(p.oe_near_tri_np.astype(float)); p["lc"] = np.log2(p.oe_near_core3_np.astype(float)); p["la"] = np.log2(p.oe_near_all.astype(float))
    for c in ("n_tri_np", "n_core3_np", "n_all"): p[c] = p[c].astype(float)
    p = p[np.isfinite(p["lt"]) & np.isfinite(p["lc"])]
    dlt = p["lt"] - p["lc"]; wt = wilcoxon(p["lt"], p["lc"])
    print(f"  PAIRED (scored in both): n {len(p):,} neurons, {p.cell_type.nunique():,} types; tri {q(p["lt"])}; core3 {q(p["lc"])}; all {q(p["la"].dropna())}")
    print(f"    tri - core3: median {np.median(dlt):.3f} [IQR {np.quantile(dlt, .25):.3f} to {np.quantile(dlt, .75):.3f}], mean {dlt.mean():.3f}; "
          f"Wilcoxon signed-rank V {wt.statistic:.0f}, p {wt.pvalue:.2g}; share of neurons with tri > 0: {np.mean(p["lt"] > 0):.1%} "
          f"(core3 > 0: {np.mean(p["lc"] > 0):.1%}); Spearman tri vs core3 across neurons {spearmanr(p["lt"], p["lc"]).statistic:.2f}")
    print(f"    shares of the capped sample per neuron (median): tri {np.median(p.n_tri_np / p.n_all):.2f}, core3 {np.median(p.n_core3_np / p.n_all):.2f}")
    # type medians across all scored-in-both types (>= 3 neurons), then the call-out types
    summ[ds].update(paired_neurons=int(len(p)), paired_types=int(p.cell_type.nunique()),
                    spearman_tri_vs_core3=float(spearmanr(p["lt"], p["lc"]).statistic),
                    median_log2_oe_tri=float(np.median(p["lt"])), median_log2_oe_core3=float(np.median(p["lc"])),
                    median_paired_diff_tri_minus_core3=float(np.median(dlt)), wilcoxon_p=float(wt.pvalue))
    tm = p.groupby("cell_type").agg(n=("id", "size"), lt=("lt", "median"), lc=("lc", "median"), la=("la", "median"))
    t3 = tm[tm.n >= 3]
    print(f"    types >= 3 paired neurons: {len(t3)}; type-median tri {q(t3["lt"])}; core3 {q(t3["lc"])}; share of types tri > 0 {np.mean(t3["lt"] > 0):.1%}; "
          f"Spearman of type medians tri vs core3 {spearmanr(t3["lt"], t3["lc"]).statistic:.2f}")
    for t in TYPES:
        k = p[p.cell_type == t]
        if len(k):
            pertype.append(dict(dataset=ds, cell_type=t, n=len(k), log2_tri=round(k["lt"].median(), 2), log2_core3=round(k["lc"].median(), 2),
                                log2_all=round(k["la"].median(), 2), diff=round((k["lt"] - k["lc"]).median(), 2)))
pt = pd.DataFrame(pertype)
print("\nCALL-OUT TYPES (median per-neuron log2 near-presynapse O/E, whole arbor, neurons scored in both NP sets):")
print(pt.to_string(index=False))
pt.to_csv(os.path.join(OBS, "check1_callout_types%s.csv" % ("_loose" if os.environ.get("LOOSE") else "")), index=False)
if OUTD:
    pd.concat(pern, ignore_index=True).to_csv(os.path.join(OUTD, "np_band_check_per_neuron.csv.gz"), index=False)
    pt.to_csv(os.path.join(OUTD, "np_band_check_callout_types.csv"), index=False)
    summ["scoring"] = "loose (n >= 20, n_sites >= 5, n * e_near >= 5)" if os.environ.get("LOOSE") else "strict (>= 5 expected in each band)"
    json.dump(summ, open(os.path.join(OUTD, "np_band_check_summary.json"), "w"), indent=1)
