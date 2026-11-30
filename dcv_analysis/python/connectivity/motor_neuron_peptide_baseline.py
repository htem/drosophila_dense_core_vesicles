#!/usr/bin/env python3
"""A7: a matched baseline for "almost all motor neurons ... express at least one neuropeptide".

The Results quote 97.2% (cord) and 94.5% (brain) of motor neurons with >= 1 read of any curated
peptide. To give that a comparison, each atlas is scored with the same panel and read rule for
  (a) all non-motor neurons, and
  (b) non-motor neurons matched on library size: nUMI-decile stratification (deciles of the motor
      nUMI distribution, each weighted 10%), and 1:1 nearest-neighbour matching (with replacement)
      on standardised log nUMI and log nGene, within stage (cord) or source experiment (brain),
under four read rules: ge1 (>= 1 read, the manuscript's rule), ge2, cpm100 (>= 100 CPM) and
thin_ge1 (>= 1 read after binomial thinning to the atlas's 10th-percentile nUMI; shallower cells
dropped). Also per-gene proctolin enrichment (motor / matched non-motor rate) and its rank.

Panels: cord `old34` (33 peptides + Arc1, reproduces the quoted 97.2%), `old33` (without Arc1, a
Gag capsid gene), `np52` (data/reference/np_gene_panel.csv); brain `nr33` (numbers.R's literal 33-gene
list, resolved case-sensitively as numbers.R does: burs, Ccap, hug do not resolve) and `np52`.
Cord = Cachero mature neurons at 48 h APF (the quoted row; all stages also written). Brain = the
288,018-cell Allen per-cell cache, KCs excluded; raw counts = expm1(x) * nUMI / 1e4.

    python python/connectivity/motor_neuron_peptide_baseline.py
Writes data/derived/dcv_calls/motor_neuron_peptide_baseline_{anypeptide,proctolin,pergene,depth}.csv
"""
import csv
import os
import sys

import h5py
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from single_cell.build_single_cell_np_tables import resolve_gene_symbols, singlecell_root  # noqa: E402  (the project gene-symbol rule)

SC = singlecell_root()
LOOM = f"{SC}/cachero_2026_et_al/VNC.neurons.loom"
ALLEN_DET = f"{SC}/GSE296540_allen_2026_et_al/allen_percell_brain.csv.gz"
ALLEN_EXPR = f"{SC}/GSE296540_allen_2026_et_al/allen_percell_expr_brain.csv.gz"
OUTD = "data/derived/dcv_calls"
MN = ["rhea", "futsch", "twit"]
THIN_Q = 0.10
SEED = 20261015

OLD33 = ["amn", "AstA", "AstC", "burs", "Capa", "Ccap", "CCHa1", "CNMa", "Crz", "Dh31", "Dh44",
         "Dsk", "Eh", "FMRFa", "hug", "Ilp2", "Ilp3", "Ilp5", "ITP", "Lk", "Mip", "Ms", "natalisin",
         "NPF", "Nplp1", "Orcokinin", "Pdf", "Proc", "SIFa", "sNPF", "SP", "Tk", "Trissin"]
with open("data/reference/np_gene_panel.csv") as fh:
    NP52 = [(r["gene"], r["alt"]) for r in csv.DictReader(fh)]
assert len(NP52) == 52


# ------------------------------------------------------------------ matching / statistics
def baselines(pos, is_mn, other, lu, lg, strata, keep=None):
    """Motor rate and three non-motor baselines for one boolean positivity vector."""
    if keep is None:
        keep = np.ones_like(is_mn)
    mn = is_mn & keep
    ot = other & keep
    p_mn = pos[mn].mean()
    out = {"n_mn": int(mn.sum()), "n_other": int(ot.sum()), "frac_mn": p_mn,
           "frac_other_all": pos[ot].mean()}
    # decile stratification on nUMI (deciles of the motor distribution)
    edges = np.quantile(lu[mn], np.linspace(0, 1, 11))
    edges[0], edges[-1] = -np.inf, np.inf
    bm = np.clip(np.searchsorted(edges, lu[mn], side="right") - 1, 0, 9)
    bo = np.clip(np.searchsorted(edges, lu[ot], side="right") - 1, 0, 9)
    po = pos[ot]
    w = np.bincount(bm, minlength=10) / len(bm)
    rate = np.array([po[bo == b].mean() if (bo == b).any() else np.nan for b in range(10)])
    nb = np.bincount(bo, minlength=10)
    out["frac_other_decile"] = np.nansum(w * rate)
    var_dec = np.nansum(w ** 2 * rate * (1 - rate) / np.maximum(nb, 1))
    out["se_excess_decile"] = np.sqrt(p_mn * (1 - p_mn) / mn.sum() + var_dec)
    # nearest neighbour on standardised (log nUMI, log nGene), within strata
    X = np.c_[lu, lg]
    X = (X - X[ot].mean(0)) / X[ot].std(0)
    matched = np.empty(mn.sum(), int)
    dists = np.empty(mn.sum())
    mn_idx = np.flatnonzero(mn)
    ot_idx = np.flatnonzero(ot)
    for s in np.unique(strata[mn]):
        mi = mn_idx[strata[mn_idx] == s]
        oi = ot_idx[strata[ot_idx] == s]
        d, j = cKDTree(X[oi]).query(X[mi], k=1)
        sel = np.isin(mn_idx, mi)
        matched[sel] = oi[j]
        dists[sel] = d
    diff = pos[mn_idx].astype(float) - pos[matched].astype(float)
    out["frac_other_nn"] = pos[matched].mean()
    out["se_excess_nn"] = diff.std(ddof=1) / np.sqrt(len(diff))
    out["nn_unique_controls"] = int(len(np.unique(matched)))
    out["nn_median_dist_sd"] = float(np.median(dists))
    for k in ("all", "decile", "nn"):
        out[f"excess_{k}"] = p_mn - out[f"frac_other_{k}"]
    return out, matched, mn_idx


def thin(counts, depth, D, rng):
    keep = depth >= D
    p = np.where(keep, D / np.maximum(depth, 1), 0.0)
    return rng.binomial(counts.astype(np.int64), p[:, None]), keep


def rules(counts, depth, thinned):
    cpm = counts / np.maximum(depth, 1)[:, None] * 1e6
    return {"ge1": counts >= 1, "ge2": counts >= 2, "cpm100": cpm >= 100, "thin_ge1": thinned >= 1}


def run_atlas(atlas, subset, meta, counts_by_gene, panels, strata, rng):
    """meta: DataFrame with nUMI, nGene, is_mn; counts_by_gene: dict gene -> int array."""
    depth = meta["nUMI"].to_numpy(float)
    lu, lg = np.log10(depth), np.log10(meta["nGene"].to_numpy(float))
    is_mn = meta["is_mn"].to_numpy()
    other = ~is_mn
    genes = list(counts_by_gene)
    C = np.column_stack([counts_by_gene[g] for g in genes])
    D = float(np.quantile(depth[depth > 0], THIN_Q))
    T, keep_thin = thin(C, depth, D, rng)
    R = rules(C, depth, T)
    gi = {g: i for i, g in enumerate(genes)}
    any_rows, gene_rows = [], []
    for rule, M in R.items():
        keep = keep_thin if rule == "thin_ge1" else None
        for pname, pg in panels.items():
            cols = [gi[g] for g in pg if g in gi]
            pos = M[:, cols].any(1)
            o, _, _ = baselines(pos, is_mn, other, lu, lg, strata, keep)
            any_rows.append({"atlas": atlas, "subset": subset, "panel": pname,
                             "n_panel_genes": len(cols), "rule": rule,
                             "thin_depth_umi": D if rule == "thin_ge1" else np.nan, **o})
        # per gene, np52 only
        for g in panels["np52"]:
            if g not in gi:
                continue
            o, _, _ = baselines(M[:, gi[g]], is_mn, other, lu, lg, strata, keep)
            gene_rows.append({"atlas": atlas, "subset": subset, "rule": rule, "gene": g,
                              "frac_mn": o["frac_mn"], "frac_other_all": o["frac_other_all"],
                              "frac_other_decile": o["frac_other_decile"],
                              "frac_other_nn": o["frac_other_nn"], "n_mn": o["n_mn"],
                              "n_other": o["n_other"]})
    dep = {"atlas": atlas, "subset": subset, "n_mn": int(is_mn.sum()), "n_other": int(other.sum()),
           "median_nUMI_mn": np.median(depth[is_mn]), "median_nUMI_other": np.median(depth[other]),
           "median_nGene_mn": np.median(meta["nGene"][is_mn]),
           "median_nGene_other": np.median(meta["nGene"][other]), "thin_depth_umi": D,
           "n_mn_thin": int((is_mn & keep_thin).sum()), "n_other_thin": int((other & keep_thin).sum())}
    return any_rows, gene_rows, dep


# ------------------------------------------------------------------ cord
def load_cord():
    f = h5py.File(LOOM, "r")
    g = np.array([x.decode() for x in f["row_attrs"]["Gene"][:]])
    ca = f["col_attrs"]
    meta = pd.DataFrame({
        "stage": [x.decode() for x in ca["Stage"][:]],
        "maturation": [x.decode() for x in ca["maturation"][:]],
        "nUMI": ca["nUMI"][:].astype(float), "nGene": ca["nGene"][:].astype(float)})

    # The project gene-symbol rule (exact incl. the panel's `alt`, then a unique case-insensitive
    # match); the resolver names every rescue, ambiguity and absence.
    old = resolve_gene_symbols(MN + OLD33 + ["Arc1"], g, context="Cachero VNC loom, old lists")
    want = {name: old.index.get(name) for name in MN + OLD33 + ["Arc1"]}
    np52 = resolve_gene_symbols([gene for gene, _ in NP52], g,
                                aliases={gene: [alt] for gene, alt in NP52 if alt},
                                context="Cachero VNC loom, NP panel")
    np52_names = []
    for gene, _ in NP52:
        if gene in np52:
            want["np52:" + gene] = np52.index[gene]
            np52_names.append(gene)
    missing = [k for k, v in want.items() if v is None]
    rows = sorted({v for v in want.values() if v is not None})
    print(f"cord: reading {len(rows)} loom rows; unresolved: {missing}", flush=True)
    data = {}
    for k, r in enumerate(rows):
        data[r] = f["matrix"][r, :].astype(np.int64)
        if k % 10 == 0:
            print(f"  row {k}/{len(rows)}", flush=True)
    f.close()
    cnt = {k: data[v] for k, v in want.items() if v is not None}
    return meta, cnt, np52_names, missing


def main():
    rng = np.random.default_rng(SEED)
    any_all, gene_all, dep_all = [], [], []

    meta, cnt, np52_cord, miss_cord = load_cord()
    is_mn = (cnt["rhea"] > 0) & (cnt["futsch"] > 0) & (cnt["twit"] > 0)
    meta["is_mn"] = is_mn
    # gene vectors keyed by canonical np52 name; old lists keyed by their own spelling
    genes = {}
    for gname in np52_cord:
        genes[gname] = cnt["np52:" + gname]
    for gname in OLD33 + ["Arc1"]:
        if gname in cnt and gname not in genes:
            genes["old:" + gname] = cnt[gname]
    # map old spellings onto canonical columns where they are the same loom row
    def old_cols(lst):
        out = []
        for gname in lst:
            canon = next((a for a, b in NP52 if gname in (a, b)), None)
            if canon in genes:
                out.append(canon)
            elif "old:" + gname in genes:
                out.append("old:" + gname)
        return out
    panels = {"np52": np52_cord, "old33": old_cols(OLD33), "old34": old_cols(OLD33 + ["Arc1"])}
    mature = (meta["maturation"] == "mature").to_numpy()
    for subset, sel in [("48h_APF", mature & (meta["stage"] == "48").to_numpy()),
                        ("all_stages", mature)]:
        m = meta[sel].reset_index(drop=True)
        cg = {k: v[sel] for k, v in genes.items()}
        strata = m["stage"].to_numpy()
        a, gr, d = run_atlas("cord_Cachero2026", subset, m, cg, panels, strata, rng)
        any_all += a
        gene_all += gr
        dep_all.append(d)
        print(f"cord {subset} done", flush=True)

    # ---------------------------------------------------------------- brain
    hdr = pd.read_csv(ALLEN_EXPR, nrows=0).columns
    np52_brain = []
    for gene, alt in NP52:
        if f"expr_{gene}" in hdr:
            np52_brain.append(gene)
        elif alt and f"expr_{alt}" in hdr:
            np52_brain.append(alt)
    cols = ["cell_id", "nUMI", "nGene"] + [f"expr_{x}" for x in MN + np52_brain]
    ex = pd.read_csv(ALLEN_EXPR, usecols=cols)
    det = pd.read_csv(ALLEN_DET, usecols=["cell_id", "experiment"] + [f"det_{x}" for x in MN])
    assert (ex["cell_id"].to_numpy() == det["cell_id"].to_numpy()).all()
    nU = ex["nUMI"].to_numpy(float)
    bc = {}
    worst = 0.0
    for x in MN + np52_brain:
        raw = np.expm1(ex[f"expr_{x}"].to_numpy(float)) * nU / 1e4
        r = np.rint(raw)
        worst = max(worst, float(np.abs(raw - r).max()))
        bc[x] = r.astype(np.int64)
    print(f"brain: max |count - integer| when inverting log1p CP10K = {worst:.4f}", flush=True)
    for x in MN:
        assert ((bc[x] > 0) == det[f"det_{x}"].astype(bool).to_numpy()).all(), x
    bmeta = pd.DataFrame({"nUMI": nU, "nGene": ex["nGene"].to_numpy(float)})
    bmeta["is_mn"] = (bc["rhea"] > 0) & (bc["futsch"] > 0) & (bc["twit"] > 0)
    nr33 = [x for x in OLD33 if f"expr_{x}" in hdr]   # numbers.R's exact-name resolution
    bpanels = {"np52": np52_brain, "nr33": nr33}
    bgenes = {x: bc[x] for x in np52_brain}
    strata = det["experiment"].to_numpy()
    a, gr, d = run_atlas("brain_Allen2026", "all", bmeta, bgenes, bpanels, strata, rng)
    any_all += a
    gene_all += gr
    d["n_panel_np52"] = len(np52_brain)
    d["n_panel_nr33"] = len(nr33)
    dep_all.append(d)

    A = pd.DataFrame(any_all)
    G = pd.DataFrame(gene_all)
    for k in ("all", "decile", "nn"):
        G[f"enrich_{k}"] = G["frac_mn"] / G[f"frac_other_{k}"].replace(0, np.nan)
        G[f"rank_{k}"] = G.groupby(["atlas", "subset", "rule"])[f"enrich_{k}"].rank(
            ascending=False, method="min")
        # rank among peptides detected in >= 5% of motor neurons (guards against tiny-rate ratios)
        common = G["frac_mn"] >= 0.05
        G[f"rank5_{k}"] = np.nan
        G.loc[common, f"rank5_{k}"] = G[common].groupby(["atlas", "subset", "rule"])[
            f"enrich_{k}"].rank(ascending=False, method="min")
    top = (G.sort_values("enrich_nn", ascending=False)
           .groupby(["atlas", "subset", "rule"]).head(1)[["atlas", "subset", "rule", "gene", "enrich_nn"]]
           .rename(columns={"gene": "top_gene_nn", "enrich_nn": "top_enrich_nn"}))
    P = G[G["gene"] == "Proc"].merge(top, on=["atlas", "subset", "rule"])
    os.makedirs(OUTD, exist_ok=True)
    A.to_csv(f"{OUTD}/motor_neuron_peptide_baseline_anypeptide.csv", index=False)
    G.to_csv(f"{OUTD}/motor_neuron_peptide_baseline_pergene.csv", index=False)
    P.to_csv(f"{OUTD}/motor_neuron_peptide_baseline_proctolin.csv", index=False)
    pd.DataFrame(dep_all).to_csv(f"{OUTD}/motor_neuron_peptide_baseline_depth.csv", index=False)
    print("cord np52 unresolved:", [a for a, b in NP52 if a not in np52_cord])
    print("brain np52 unresolved:", [a for a, b in NP52 if a not in np52_brain and b not in np52_brain])
    print("brain nr33:", len(nr33))


if __name__ == "__main__":
    sys.exit(main())
