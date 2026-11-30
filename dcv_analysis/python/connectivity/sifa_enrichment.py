#!/usr/bin/env python3
# Writes data/derived/sifa/sifa_enrichment_by_neuron.csv.gz (--out default), read by python/cytonemes/sifa_core_set.py.
# Run: python3 python/connectivity/sifa_enrichment.py
#
"""SIFa targeting by ENRICHMENT against a neuropil co-location null (the brain-wide core target set).

The surface metric ranks neurons by how much membrane sits near SIFa DCVs, but a neuron scores high
just by arborising where SIFa cable (hence its DCVs) is dense = CO-LOCATION, not targeting. This asks
instead: is a neuron apposed to SIFa DCVs MORE than expected given WHERE it arborises?

Null (neuropil co-location baseline): p_k = fraction of ALL postsynapses in neuropil k that lie within
X nm of a SIFa DCV. For neuron i with c_ik postsynapses in neuropil k:
    Expected  E_i = sum_k c_ik * p_k         (what co-location alone predicts)
    Observed  O_i = its postsynapses within X of a SIFa DCV
    Enrichment e_i = O_i / E_i               (>1 = apposed beyond co-location)
    Significance: O_i ~ Poisson(E_i), one-sided sf; BH q across neurons.
The CORE SET = neurons with e_i >= EMIN and q < QMAX (and enough synapses to be meaningful).
Output: data/derived/sifa/sifa_enrichment_by_neuron.csv.gz, read by sifa_core_set.py.
(A jittered-DCV decoy control was planned but is not implemented in this script.)

  <venv>/python python/connectivity/sifa_enrichment.py --x_nm 500 --emin 2 --qmax 0.05
"""
import argparse, numpy as np, pandas as pd
import pyarrow.dataset as ds, pyarrow.feather as pf
from scipy.spatial import cKDTree
from scipy import stats

SYN = "data/fafb/fafb_783_synapses.parquet"
# Cell-DCV table resolved by python/common/cell_dcv_source.py (v2 only).
# SIFa counts differ ~3.3x between v1 and v2, so never quote a v1 SIFa count against v2 results.
import sys, os as _os
# repo root is three levels above this file (R/analysis/<file>)
_REPO = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
sys.path.insert(0, _os.path.join(_REPO, "python"))
from common import cell_dcv_source as _cds
DCV = _cds.path()
META = "data/fafb/fafb_783_meta.feather"


def bh_qvalues(p):
    """Benjamini-Hochberg q-values for an array of p-values."""
    p = np.asarray(p, float); n = len(p); order = np.argsort(p)
    q = np.empty(n)
    # enforce monotonicity from the top
    ranked = np.minimum.accumulate((p[order] * n / (np.arange(n) + 1))[::-1])[::-1]
    q[order] = np.minimum(ranked, 1.0)
    return q


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--x_nm", type=float, default=500.0)
    ap.add_argument("--emin", type=float, default=2.0, help="enrichment cutoff for the core set")
    ap.add_argument("--qmax", type=float, default=0.05)
    ap.add_argument("--min_post", type=int, default=50, help="min postsynapses for a neuron to be scored")
    ap.add_argument("--min_obs", type=int, default=5, help="min observed in-range postsynapses")
    ap.add_argument("--exclude", default="outside_neuropil",
                    help="comma-list of DCV neuropils to drop (transport pool); '' keeps all")
    ap.add_argument("--out", default="data/derived/sifa/sifa_enrichment_by_neuron.csv.gz",
                    help="gzipped: the consumer (sifa_core_set.py) reads the .gz, and this "
                         "wrote a plain .csv that nothing tracked while a stale .gz from "
                         "2026-07-23 stayed in git -- the same split the release-sites "
                         "producer had. One name, both ends.")
    args = ap.parse_args()
    X = args.x_nm

    meta = pf.read_feather(META, columns=["fafb_783_id", "cell_type", "super_class", "side"])
    meta = meta.rename(columns={"fafb_783_id": "root_783"}); meta["root_783"] = meta.root_783.astype(str)
    sifa_ids = set(meta.loc[meta.cell_type.isin(["DNc01", "DNc02"]), "root_783"])
    proof = set(meta.root_783)

    # v1 is feather with a per-detection `neuropil`; v2 is parquet without one, so its neuropil
    # comes from the transfer map keyed on group_id (python/process/assign_cell_dcv_v2_neuropil.py).
    if _cds.version() == "v2":
        import pyarrow.parquet as _pq
        dcv = _pq.read_table(DCV, columns=["x", "y", "z", "root_783", "group_id"]).to_pandas()
        npl = _pq.read_table(_cds.neuropil_path()).to_pandas()
        dcv = dcv.merge(npl, on="group_id", how="left")
        dcv["neuropil"] = dcv["neuropil"].fillna("unknown")
        dcv = dcv.drop(columns=["group_id"])
    else:
        dcv = pf.read_feather(DCV, columns=["x", "y", "z", "root_783", "neuropil"])
    dcv["root_783"] = dcv.root_783.astype(str)
    sd = dcv[dcv.root_783.isin(sifa_ids)]
    drop = [s for s in args.exclude.split(",") if s]
    if drop:
        before = len(sd); sd = sd[~sd.neuropil.isin(drop)]
        print(f"dropped DCV transport pool {drop}: {before} -> {len(sd)} release-plausible DCVs", flush=True)
    sd = sd[["x", "y", "z"]].to_numpy(float)
    print(f"SIFa DCVs used: {len(sd)}", flush=True)
    tree = cKDTree(sd)

    # One streaming pass over all synapses: flag those within X nm of a SIFa DCV, and count
    # per neuropil (background p_k) and per (post neuron, neuropil) (for E_i and O_i).
    dataset = ds.dataset(SYN)
    cols = ["x", "y", "z", "post", "neuropil"]
    parts, bg_parts, nb = [], [], 0
    for batch in dataset.to_batches(columns=cols, batch_size=3_000_000):
        d = batch.to_pandas()
        xyz = d[["x", "y", "z"]].to_numpy(float)
        dr, _ = tree.query(xyz, k=1, distance_upper_bound=X, workers=-1)
        d["ir"] = np.isfinite(dr).astype(np.int64); d["one"] = np.int64(1)
        bg_parts.append(d.groupby("neuropil", observed=True)[["one", "ir"]].sum().reset_index())
        parts.append(d.groupby(["post", "neuropil"], observed=True)[["one", "ir"]].sum().reset_index())
        nb += len(d); print(f"  {nb:,} synapses processed", flush=True)

    bg = pd.concat(bg_parts).groupby("neuropil", observed=True)[["one", "ir"]].sum()
    bg["pk"] = bg.ir / bg.one
    pn = pd.concat(parts).groupby(["post", "neuropil"], observed=True)[["one", "ir"]].sum().reset_index()
    pn = pn.merge(bg[["pk"]], on="neuropil", how="left")
    pn["exp"] = pn.one * pn.pk
    per = pn.groupby("post", observed=True).agg(n_postsyn=("one", "sum"), obs_in_range=("ir", "sum"),
                                                exp_in_range=("exp", "sum")).reset_index()
    per = per.rename(columns={"post": "root_783"})
    per = per[~per.root_783.isin(sifa_ids) & per.root_783.isin(proof) & (per.n_postsyn >= args.min_post)].copy()
    per["enrichment"] = per.obs_in_range / per.exp_in_range.replace(0, np.nan)
    per["pval"] = stats.poisson.sf(per.obs_in_range.values - 1, per.exp_in_range.values)
    df = per[["root_783", "n_postsyn", "obs_in_range", "exp_in_range", "enrichment", "pval"]].copy()
    df["qval"] = bh_qvalues(df.pval.values)
    df = df.merge(meta, on="root_783", how="left")
    df["core"] = (df.enrichment >= args.emin) & (df.qval < args.qmax) & (df.obs_in_range >= args.min_obs)
    df = df.sort_values("enrichment", ascending=False)
    df.to_csv(args.out, index=False)

    core = df[df.core]
    apposed = df[df.obs_in_range > 0]
    print(f"\nwrote {args.out}: {len(df)} neurons scored; {len(core)} in the core set "
          f"(enrichment>={args.emin}, q<{args.qmax}, obs>={args.min_obs}).", flush=True)
    print(f"among {len(apposed)} apposed neurons: median enrichment {apposed.enrichment.median():.2f}; "
          f"the neuropil null already controls co-location (E_i = neuropil-matched expectation, Poisson q).", flush=True)
    print("\ncore set breadth by super_class:", flush=True)
    print(core.super_class.value_counts().to_string(), flush=True)
    print(f"\ncore set: {core.root_783.nunique()} neurons across {core.cell_type.nunique()} cell types.", flush=True)
    print("\ntop core cell types (n>=2 members, by median enrichment):", flush=True)
    ct = (core.groupby(["cell_type", "super_class"])
          .agg(n=("root_783", "nunique"), med_e=("enrichment", "median"), med_obs=("obs_in_range", "median"))
          .query("n>=2").sort_values("med_e", ascending=False).head(25))
    print(ct.to_string(), flush=True)


if __name__ == "__main__":
    main()
