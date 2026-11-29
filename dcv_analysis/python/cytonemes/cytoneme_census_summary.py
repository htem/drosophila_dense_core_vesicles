#!/usr/bin/env python3
"""Summaries of the mesh-based soma-process census (python/cytonemes/cytoneme_mesh_census.py, O2): merges the parts, then per type and
dataset the share of neurons with >= 1 soma process carrying >= 1 NP-DCV (Wilson 95% CI), median processes per neuron,
median NP-DCVs on processes; the DCV-poor reference sample pooled (same statistics); FAFB-BANC agreement over the types
measured in both (Spearman of the shares; all shared types, and weighted by min n). Describes, does not test.

    python python/cytonemes/cytoneme_census_summary.py --parts <dir with census_*_<ds>_<part>.csv.gz> --out data/derived/cytoneme_census
"""
import argparse
import glob
import json
import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def wilson(x, n, z=1.96):
    n = np.asarray(n, float); x = np.asarray(x, float); p = np.where(n > 0, x / np.maximum(n, 1), np.nan)
    den = 1 + z ** 2 / n; c = (p + z ** 2 / (2 * n)) / den; h = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2)) / den
    return p, np.clip(c - h, 0, 1), np.clip(c + h, 0, 1)


def wspearman(x, y, w):
    rx, ry = pd.Series(x).rank().to_numpy(), pd.Series(y).rank().to_numpy()
    return float(np.cov(np.c_[rx, ry].T, aweights=w)[0, 1] / np.sqrt(np.cov(rx, aweights=w) * np.cov(ry, aweights=w)))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--parts", required=True); ap.add_argument("--out", required=True); a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True); summ = {}; T = {}
    for ds in ("fafb", "banc"):
        fn = sorted(glob.glob(os.path.join(a.parts, f"census_neurons_{ds}_*.csv.gz")))
        if not fn: continue
        N = pd.concat([pd.read_csv(f, dtype={"id": str}) for f in fn]).drop_duplicates("id")
        fp = sorted(glob.glob(os.path.join(a.parts, f"census_processes_{ds}_*.csv.gz")))
        P = pd.concat([pd.read_csv(f, dtype={"id": str}) for f in fp if os.path.getsize(f) > 30]) if fp else pd.DataFrame()
        co = pd.read_csv(os.path.join(a.out, f"cohort_{ds}.csv"), dtype={"id": str})
        N = co.merge(N, on="id", how="left"); N["status"] = N.status.fillna("not_run")
        N.to_csv(os.path.join(a.out, f"census_neurons_{ds}.csv.gz"), index=False)
        if len(P): P.to_csv(os.path.join(a.out, f"census_processes_{ds}.csv.gz"), index=False)
        ok = N[N.status == "ok"].copy(); ok["pos"] = ok.n_proc_np > 0; ok["anyp"] = ok.n_proc > 0
        g = ok[ok.group != "reference"].groupby("cell_type")
        t = pd.DataFrame({"n": g.size(), "n_pos": g.pos.sum(), "n_any": g.anyp.sum(), "med_proc": g.n_proc.median(),
                          "med_proc_np": g.n_proc_np.median(), "med_np_on_proc": g.n_np_on_proc.median(),
                          "mean_proc": g.n_proc.mean(), "rich": g.rich_type.first()}).reset_index()
        t["share"], t["lo"], t["hi"] = wilson(t.n_pos, t.n); t["dataset"] = ds
        T[ds] = t; t.to_csv(os.path.join(a.out, f"census_types_{ds}.csv"), index=False)
        ref = ok[ok.group == "reference"]; rp, rl, rh = wilson(ref.pos.sum(), len(ref))
        rich = ok[ok.group == "rich"]; qp, ql, qh = wilson(rich.pos.sum(), len(rich))
        # reference by type: the share's spread across DCV-poor types (types with >= 5 measured neurons) for the band
        rt = ref.groupby("cell_type").pos.agg(["size", "mean"]); rt5 = rt[rt["size"] >= 5]
        summ[ds] = dict(status=N.status.value_counts().to_dict(), n_ok=int(len(ok)), n_types_measured=int(len(t)),
                        rich_neurons=int(len(rich)), rich_share=[float(qp), float(ql), float(qh)],
                        ref_neurons=int(len(ref)), ref_share=[float(rp), float(rl), float(rh)],
                        ref_type_share_q=[float(x) for x in np.nanquantile(rt5["mean"], [0.25, 0.5, 0.75])] if len(rt5) else None,
                        ref_types_ge5=int(len(rt5)),
                        rich_med_proc=float(rich.n_proc.median()), ref_med_proc=float(ref.n_proc.median()),
                        rich_any_proc=float(rich.anyp.mean()), ref_any_proc=float(ref.anyp.mean()),
                        proc_len_median_um=float(P.length_um.median()) if len(P) else None)
    if "fafb" in T and "banc" in T:
        m = T["fafb"].merge(T["banc"], on="cell_type", suffixes=("_f", "_b"))
        r = spearmanr(m.share_f, m.share_b)
        w = np.minimum(m.n_f, m.n_b)
        m4 = m[(m.n_f >= 4) & (m.n_b >= 4)]
        r4 = spearmanr(m4.share_f, m4.share_b) if len(m4) > 3 else None
        summ["fafb_banc"] = dict(n_types=int(len(m)), rho=float(r.statistic), p=float(r.pvalue), rho_w=wspearman(m.share_f, m.share_b, w),
                                 n_types_ge4=int(len(m4)), rho_ge4=float(r4.statistic) if r4 else None, p_ge4=float(r4.pvalue) if r4 else None)
        m.to_csv(os.path.join(a.out, "census_types_fafb_banc.csv"), index=False)
    def clean(o):
        if isinstance(o, dict): return {k: clean(v) for k, v in o.items()}
        if isinstance(o, list): return [clean(v) for v in o]
        if isinstance(o, float) and not np.isfinite(o): return None
        return o
    summ = clean(summ)
    json.dump(summ, open(os.path.join(a.out, "census_summary.json"), "w"), indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
