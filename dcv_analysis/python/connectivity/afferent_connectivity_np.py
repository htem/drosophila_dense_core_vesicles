"""Afferent-to-partner DCV correlation with afferent DCV measured on NP-DCVs only, beside all detections. The afferent axis of the afferent-wiring scatters (asset stems
afferent_wiring_{targets,inputs}_{banc,fafb}) is the cell-type median of axonal DCVs per um^3 of axon counted on ALL
detections. This reruns the same analysis with that axis replaced by each NP-DCV variant of
R/analysis/afferent_np_dcv_density.R (data/derived/afferent_np_dcv/afferent_np_dcv_types.csv), and with the all-detection
value as the reproduction arm. Everything else is python/connectivity/afferent_connectivity.py itself, imported: the same
sensory neurons (the committed id lists), intrinsic partners, soma NP-DCV density of partners, edge and synapse floors,
Spearman at type level and the same permutation nulls (pooled; within cell function, body region, function x region).
The partner side is computed once per connectome and side and reused for every variant, since it does not depend on the
afferent measure.

  Rscript R/analysis/afferent_np_dcv_density.R   (writes the type table and data/cache/afferent_np_dcv/afferent_wiring_neurons_<ds>.parquet)
  python3 python/connectivity/afferent_connectivity_np.py
Outputs (data/derived/afferent_np_dcv/): afferent_np_dcv_connectivity_{targets,inputs}.csv (one row per connectome x variant x
afferent type, the columns of data/derived/connectivity/afferent_connectivity_{targets,inputs}.csv plus `variant`),
afferent_np_dcv_connectivity_stats.csv (the columns of afferent_connectivity_stats.csv plus `variant`, `p_within` for the
per-function rows, and `committed_rho`, the all-detection value in the committed table, on the reproduction arm).
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import afferent_connectivity as AC  # noqa: E402  (reads its two reference tables from the repo root at import)

OUT = "data/derived/afferent_np_dcv"
CACHE = "data/cache/afferent_np_dcv"
MEASURES = ["partner_dcv_wmean", "partner_dcv_pct_wmean", "partner_rich_share"]
WITHIN_MIN = 8          # types a cell function needs for its own rho (afferent_connectivity.py)
WITHIN_NPERM = 10000


def load(ds):
    """afferent_connectivity.load() with the neuron table read from this analysis's cache (the tracked copy is not on disk)."""
    p = f"{CACHE}/afferent_wiring_neurons_{ds}.parquet"
    if not os.path.exists(p):
        raise SystemExit(f"{p} absent -- run Rscript R/analysis/afferent_np_dcv_density.R first")
    nt = pd.read_parquet(p)
    nt["id"] = nt["id"].astype(str)
    sid = set(open(f"data/derived/connectivity/afferent_wiring_sensory_ids_{ds}.txt").read().split())
    try:
        sid -= set(open(f"data/derived/connectivity/afferent_wiring_dropped_ids_{ds}.txt").read().split())
    except FileNotFoundError:
        if ds == "fafb":     # only FAFB drops neurons (those BANC identifies as ascending interneurons)
            print("WARNING: data/derived/connectivity/afferent_wiring_dropped_ids_fafb.txt absent; no FAFB sensory neuron removed", flush=True)
    el = pd.read_feather(AC.EDGES[ds], columns=["pre", "post", "count"])
    el = el[el["count"] >= AC.MIN_W].rename(columns={"count": "w"})
    el["pre"] = el["pre"].astype(str)
    el["post"] = el["post"].astype(str)
    return nt, sid, el


def within_perm(x, y, nperm=WITHIN_NPERM):
    """Spearman within one cell function and its permutation P (afferent DCV permuted across the function's types)."""
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    obs = np.corrcoef(rx, ry)[0, 1]
    null = np.array([np.corrcoef(AC.RNG.permutation(rx), ry)[0, 1] for _ in range(nperm)])
    return obs, (1 + np.sum(np.abs(null) >= abs(obs))) / (nperm + 1)


def main():
    types = pd.read_csv(f"{OUT}/afferent_np_dcv_types.csv")
    committed = pd.read_csv("data/derived/connectivity/afferent_connectivity_stats.csv")
    TG, IN, ST = [], [], []
    banc_ref = None
    for ds in ["banc", "fafb"]:
        nt, sid, el = load(ds)
        ty = types[types.dataset == ds]
        variants = ["all"] + [c[2:] for c in ty.columns if c.startswith("f_np_") and ty[c].notna().any()]
        cls = AC.neuron_classes(nt)
        st0 = ty[["cell_type"]]
        aff = nt[nt.id.isin(sid) & nt.cell_type.isin(st0.cell_type)]
        aff_map = pd.Series(aff.cell_type.values, index=aff.id)
        ann = AC.type_annotations(ds, nt, st0, set(aff.id), banc_ref)
        if ds == "banc":
            banc_ref = ann[["cell_type", "cell_function", "body_part"]]
        pdcv, ppct = AC.partner_dcv(nt)
        rich_cut = AC.soma_thr[ds]
        sides = {}
        for side in ["targets", "inputs"]:
            ps = AC.partner_side(el, aff_map, pdcv, ppct, cls, rich_cut, side)
            loc = AC.partner_side(el, aff_map, pdcv, ppct, cls, rich_cut, side, classes=("intrinsic_local",))
            sides[side] = ps.merge(loc[["cell_type", "syn_measured", "partner_dcv_wmean"]].rename(columns={
                "syn_measured": "syn_measured_localonly", "partner_dcv_wmean": "partner_dcv_wmean_localonly"}), on="cell_type", how="left")
        for v in variants:
            base = ty[["cell_type", "n_neurons", f"f_{v}", f"rich_{v}"]].rename(columns={
                "n_neurons": "n_neurons_axon", f"f_{v}": "afferent_dcv", f"rich_{v}": "dcv_rich"})
            base = base[base.afferent_dcv.notna()].merge(ann, on="cell_type", how="left")
            base.insert(0, "variant", v)
            base.insert(0, "dataset", ds)
            for side, store in [("targets", TG), ("inputs", IN)]:
                ps = base.merge(sides[side], on="cell_type", how="left")
                ps["function_x_region"] = ps["cell_function"].astype(str) + " | " + ps["body_region"].astype(str)
                ps["used"] = ps.syn_measured.fillna(0) >= AC.MIN_SYN_TYPE
                store.append(ps)
                u = ps[ps.used]
                for y in MEASURES:
                    for strat in [None, "cell_function", "body_region", "function_x_region"]:
                        r = AC.rho_perm(u.afferent_dcv, u[y], None if strat is None else u[strat])
                        ST.append(dict(dataset=ds, variant=v, side=side, measure=y, control=strat or "pooled", **r))
                for k, g in u.groupby("cell_function"):
                    if len(g) >= WITHIN_MIN:
                        rho, p = within_perm(g.afferent_dcv.values, g.partner_dcv_wmean.values)
                        ST.append(dict(dataset=ds, variant=v, side=side, measure="partner_dcv_wmean", control=f"within:{k}",
                                       rho=rho, p_perm=np.nan, p_within=p, n=len(g), n_strata=1))
            print(ds, v, "types", len(base), "DCV-rich", int(base.dcv_rich.sum()), "afferent neurons", len(aff_map), flush=True)
    TG, IN, ST = pd.concat(TG), pd.concat(IN), pd.DataFrame(ST)
    # reproduction arm: the all-detection rho against the committed table (same code, today's meta)
    key = ["dataset", "side", "measure", "control"]
    ST = ST.merge(committed[key + ["rho", "n"]].rename(columns={"rho": "committed_rho", "n": "committed_n"}), on=key, how="left")
    ST.loc[ST.variant != "all", ["committed_rho", "committed_n"]] = np.nan
    a = ST[(ST.variant == "all") & ST.committed_rho.notna()]
    worst = (a.rho - a.committed_rho).abs().max()
    print(f"reproduction: all-detection arm vs committed afferent_connectivity_stats.csv, max |rho difference| = {worst:.4f} "
          f"over {len(a)} rows; n differs in {int((a.n != a.committed_n).sum())} rows", flush=True)
    if worst > 0.005:
        print("WARNING: the all-detection arm does NOT reproduce the committed table (the meta or the type table moved); "
              "compare variants against today's all-detection arm, not the committed numbers", flush=True)
    TG.to_csv(f"{OUT}/afferent_np_dcv_connectivity_targets.csv", index=False)
    IN.to_csv(f"{OUT}/afferent_np_dcv_connectivity_inputs.csv", index=False)
    ST.to_csv(f"{OUT}/afferent_np_dcv_connectivity_stats.csv", index=False)
    show = ST[ST.measure.eq("partner_dcv_wmean") & ST.control.isin(["pooled", "cell_function"])]
    print(show.pivot_table(index=["dataset", "side", "control"], columns="variant", values="rho").round(3).to_string())


if __name__ == "__main__":
    main()
