#!/usr/bin/env python3
"""packet_calibration_summary.py -- summarise python/presynapse/packet_calibration.py (O2) into data/derived/packet_calibration/.

Reads <src>/packet_calibration_rows_<ds>.parquet (one row per neuron x variant x model x permutation) and writes
  packet_calibration_share.csv      packet share, observed vs each shuffle (median over neurons and pooled; null mean, 95% range,
                                    one-sided permutation P; per-neuron share of neurons above their own null 95th percentile)
  packet_calibration_share_by_density.csv   the same medians within deciles of NP-DCV density (NP-DCVs per um of kept cable)
  packet_calibration_features.csv   per feature (presynapse, mitochondrion, branch point, bouton, nucleus): pooled O/E of the
                                    observed packets and of each shuffle's packets against the same local chance, the
                                    calibrated ratio (observed O/E / null O/E) with a 95% interval from 200 resamples of cell
                                    types, and the two-sided permutation P of observed O/E against the shuffle O/Es
  packet_calibration.json           parameters, permutations, seeds, coverage, efferent exclusions
Efferent neurons are dropped from every row (python/common/presyn_flow_rule.py), as in python/presynapse/neurite_trunk_wholecell_stats.py.

  python3 python/presynapse/packet_calibration_summary.py <src dir> [out dir]
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common.presyn_flow_rule import drop_efferent, rule_line  # noqa: E402

SRC = sys.argv[1]
OUT = sys.argv[2] if len(sys.argv) > 2 else "data/derived/packet_calibration"
FEATS = {"pre": "own presynapse", "mito": "mitochondrion", "branch": "branch point", "bouton": "bouton", "nuc": "near nucleus"}
NB = 200
rng = np.random.default_rng(20261124)


def types(ds, ids):
    tn = pd.read_csv(f"data/derived/neurite_trunk/trunk_neurons_all_pn_{ds}.csv.gz", dtype={"id": str}, usecols=["id", "cell_type"],
                     low_memory=False)
    if ds == "banc":
        A = pd.read_feather("data/banc/banc_888_annotations_cache.feather", columns=["root_id", "fafb_cell_type"])
        A = A.assign(id=A.root_id.astype(str)).drop_duplicates("id")[["id", "fafb_cell_type"]]
        tn = tn.merge(A, on="id", how="left")
        tn["cell_type"] = tn.fafb_cell_type.fillna(tn.cell_type)
    m = dict(zip(tn.id, tn.cell_type))
    return pd.Series([m.get(i) if isinstance(m.get(i), str) and m.get(i) else i for i in ids], index=ids)


def perm_p(obs, null, side="greater"):
    null = np.asarray(null)
    return (1 + np.sum(null >= obs if side == "greater" else null <= obs)) / (len(null) + 1)


def main():
    os.makedirs(OUT, exist_ok=True)
    share_rows, dens_rows, feat_rows, meta, EX = [], [], [], {}, []
    for ds in ("banc", "fafb"):
        f = os.path.join(SRC, f"packet_calibration_rows_{ds}.parquet")
        if not os.path.exists(f):
            raise SystemExit(f"FATAL: {f} absent; run packet_calibration.py merge {SRC} {ds} first")
        d = pd.read_parquet(f)
        d["id"] = d["id"].astype(str)
        tp = types(ds, d.id.unique())
        nn = pd.DataFrame(dict(id=d.id.unique()))
        nn["cell_type"] = tp.reindex(nn.id).to_numpy()
        nn, ex = drop_efferent(nn, ds)
        EX.append(ex)
        n_before = d.id.nunique()
        d = d[d.id.isin(set(nn.id))]
        d["share"] = d.n_dcv_packets / d.n_np
        d["density"] = d.n_np / d.cable_um
        d["unit"] = tp.reindex(d.id).to_numpy()
        B = int(d.loc[d.model != "obs", "perm"].max())
        meta[ds] = dict(neurons_run=int(n_before), neurons_after_efferent_rule=int(d.id.nunique()), permutations_per_model=B,
                        rows=int(len(d)), soma_zone_share_of_np_median=float((d[d.model == "obs"].drop_duplicates("id").eval(
                            "n_soma_zone / n_np_all")).median()))
        for variant, dv in d.groupby("variant"):
            ob = dv[dv.model == "obs"].set_index("id")
            for model in ("uni", "vol"):
                nu = dv[dv.model == model]
                per = nu.groupby("perm")
                med_null = per.share.median()
                pool_null = per.n_dcv_packets.sum() / per.n_np.sum()
                nshare = nu.pivot_table(index="id", columns="perm", values="share")
                q95 = nshare.quantile(0.95, axis=1).reindex(ob.index)
                share_rows.append(dict(
                    dataset=ds, variant=variant, null=model, n_neurons=len(ob), n_perm=per.ngroups,
                    obs_median_share=ob.share.median(), null_median_share_mean=med_null.mean(),
                    null_median_share_lo=med_null.quantile(0.025), null_median_share_hi=med_null.quantile(0.975),
                    p_median=perm_p(ob.share.median(), med_null),
                    obs_pooled_share=ob.n_dcv_packets.sum() / ob.n_np.sum(), null_pooled_share_mean=pool_null.mean(),
                    null_pooled_share_lo=pool_null.quantile(0.025), null_pooled_share_hi=pool_null.quantile(0.975),
                    p_pooled=perm_p(ob.n_dcv_packets.sum() / ob.n_np.sum(), pool_null),
                    neurons_above_own_null95=float((ob.share > q95).mean()),
                    obs_excess_share_median=float((ob.share - nshare.mean(axis=1).reindex(ob.index)).median()),
                    obs_neurons_with_packet=float((ob.n_packets > 0).mean()),
                    null_neurons_with_packet=float((nu.n_packets > 0).groupby(nu.perm).mean().mean())))
                # density deciles (on the observed neuron set)
                bins = pd.qcut(ob.density, 10, labels=False, duplicates="drop")
                nmean = nshare.mean(axis=1).reindex(ob.index)
                for b in sorted(bins.unique()):
                    ids = bins.index[bins == b]
                    nb = nu[nu.id.isin(set(ids))].groupby("perm").share.median()
                    dens_rows.append(dict(dataset=ds, variant=variant, null=model, density_decile=int(b) + 1,
                                          density_lo=ob.density[ids].min(), density_hi=ob.density[ids].max(), n_neurons=len(ids),
                                          obs_median_share=ob.share[ids].median(), null_median_share_mean=nb.mean(),
                                          null_median_share_lo=nb.quantile(0.025), null_median_share_hi=nb.quantile(0.975),
                                          neurons_above_own_null95=float((ob.share[ids] > q95[ids]).mean()),
                                          median_excess=float((ob.share[ids] - nmean[ids]).median())))
                # features
                for ft, label in FEATS.items():
                    for chance, so, se in (("cable", f"{ft}_o", f"{ft}_e"), ("same caliber", f"{ft}_o_cal", f"{ft}_e_cal")):
                        obs_oe = ob[so].sum() / ob[se].sum()
                        null_oe = per[so].sum() / per[se].sum()
                        # per neuron: observed sums and the null sums averaged over permutations; bootstrap over cell types
                        g = pd.DataFrame(dict(o=ob[so], e=ob[se], u=ob.unit))
                        nm = nu.groupby("id")[[so, se]].mean().reindex(ob.index)
                        g["no"], g["ne"] = nm[so].to_numpy(), nm[se].to_numpy()
                        gu = g.groupby("u")[["o", "e", "no", "ne"]].sum()
                        A_ = gu.to_numpy()
                        bs = []
                        for _ in range(NB):
                            k = rng.integers(len(A_), size=len(A_))
                            s_ = A_[k].sum(0)
                            bs.append((s_[0] / s_[1]) / (s_[2] / s_[3]))
                        cal = obs_oe / (A_[:, 2].sum() / A_[:, 3].sum())
                        feat_rows.append(dict(
                            dataset=ds, variant=variant, null=model, feature=label, chance=chance,
                            obs_oe=obs_oe, null_oe_mean=null_oe.mean(), null_oe_lo=null_oe.quantile(0.025),
                            null_oe_hi=null_oe.quantile(0.975),
                            p_perm=np.nan if not np.isfinite(obs_oe) else
                            min(1.0, 2 * min(perm_p(obs_oe, null_oe.dropna()), perm_p(obs_oe, null_oe.dropna(), "less"))),
                            obs_packets_at_feature=float(ob[so].sum()), obs_chance_at_feature=float(ob[se].sum()),
                            null_packets_at_feature_per_perm=float(per[so].sum().mean()),
                            calibrated_ratio=cal, calibrated_lo=np.quantile(bs, 0.025), calibrated_hi=np.quantile(bs, 0.975),
                            obs_packets=int(ob[f"{ft}_n"].sum()), null_packets_per_perm=float(per[f"{ft}_n"].sum().mean()),
                            n_types=len(gu)))
    S = pd.DataFrame(share_rows); S.to_csv(os.path.join(OUT, "packet_calibration_share.csv"), index=False, float_format="%.4g")
    pd.DataFrame(dens_rows).to_csv(os.path.join(OUT, "packet_calibration_share_by_density.csv"), index=False, float_format="%.4g")
    Fe = pd.DataFrame(feat_rows); Fe.to_csv(os.path.join(OUT, "packet_calibration_features.csv"), index=False, float_format="%.4g")
    meta.update(dict(
        producer="python/presynapse/packet_calibration.py (O2) + python/presynapse/packet_calibration_summary.py (laptop)",
        caller=("python/neurite_trunk_wholecell.call_packets at its defaults: soma-zone NP-DCVs removed first (a5 rule: nearest node "
                "<= 5 um geodesic or <= 10 um Euclidean from the root); Poisson scan (window 0.5 um, baseline W 10 um floored 0.5 x "
                "mean, alpha 1e-4); each significant stretch split into packets of <= 1 um cable, >= 5 NP-DCVs (variant somaex_cap1)"),
        o2_run=("packet_calibration_20261124/run.sh, sbatch arrays 60668901 (BANC) and 60668902 (FAFB), short -A wilson, 80 tasks x "
                "15 neurons, B = 50; 26 CPU hours"),
        nulls=dict(uni="redistributed within SWC label, probability proportional to piece length",
                   vol="redistributed within SWC label, probability proportional to piece length x radius^2"),
        local_chance="K = 20 pieces within 10 um geodesic of the peak, same radius R; same caliber = null pieces in the window radius tercile",
        p_values=("shares: one-sided permutation P = (1 + #null >= observed) / (B + 1); features: two-sided permutation P = "
                  "2 x the smaller one-sided P of the observed O/E against the shuffle O/Es (capped at 1; minimum 2 / (B + 1))"),
        bootstrap=f"{NB} resamples of cell types (FAFB cell_type, BANC fafb_cell_type then cell_type; untyped neurons their own unit)",
        seeds=dict(shuffle_and_local_chance="20261124 + 1000 x task + neuron index", bootstrap=20261124),
        efferent_rule=rule_line(EX) if EX else None))
    json.dump(meta, open(os.path.join(OUT, "packet_calibration.json"), "w"), indent=1, default=float)
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(S.round(3).to_string()); print(Fe.round(3).to_string())


if __name__ == "__main__":
    main()
