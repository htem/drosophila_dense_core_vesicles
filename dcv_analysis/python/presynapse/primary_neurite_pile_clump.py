#!/usr/bin/env python3
"""primary_neurite_pile_clump.py -- two caller-free, interpretable primary-neurite trace metrics per CELL TYPE (Figure 3g, ASB
2026-11-11: "a two axis scatter of two of the more interpretable metrics by which the traces in f can be understood").
Static EM: positions only.

Per neuron (FAFB / BANC DCV-rich types, primary neurite >= 30 um, soma root, >= 10 NP-DCVs on it; positions
data/cache/primary_neurite/pn5/pn5_dcv_<ds>.parquet, O2 jobs 938d28da / 77f99d6b):
  pile     log2((NP-DCVs in the first fifth + 0.5) / (NP-DCVs in the last fifth + 0.5)) of the primary neurite (soma edge ->
           arbor; the fifths are equal length, so this is the density ratio). 0 = even; > 0 = piled near the soma.
  clump    the caller-free clumping index (python/presynapse/primary_neurite_clumpfree.py, data/derived/neurite_trunk/pn_clumpfree_<ds>.csv):
           log2(variance-to-mean of 1-um-bin counts / its mean over caliber-weighted shuffles). 0 = as clumped as caliber
           chance; > 0 = clumped. Available for the >= 30 NP-DCV cable-table cohort only.
  density  NP-DCVs per um of primary neurite (the alternative third metric).
  pile_null  pile of the same neuron's NP-DCVs shuffled once by caliber (pi r^2 x length; cable-table neurons only).
Type = median over its neurons; types with >= 2 neurons having both pile and clump are drawn.
Reproducibility: left vs right neurons (type medians per side, Spearman over types with both sides); FAFB vs BANC (type
medians, BANC typed on fafb_cell_type, Spearman over shared types).
Writes data/derived/neurite_trunk/pn_pile_clump_neurons_<ds>.csv, pn_pile_clump_types_<ds>.csv, pn_pile_clump_stats.txt.
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

DER = "data/derived/neurite_trunk"
MIN_N = 10
SEED = 20261111


def cohort(ds):
    N = pd.read_csv(f"{DER}/trunk_neurons_all_pn_{ds}.csv.gz", dtype={"id": str}, low_memory=False,
                    usecols=["id", "cell_type", "side", "status", "root_is_soma", "trunk_len_um"])
    N = N[(N.status == "ok") & (N.root_is_soma == "verified") & (N.trunk_len_um >= 30)]
    R = pd.read_csv("data/derived/presynapse/presyn_pools_cohort.csv", dtype={"id": str})
    N = N[N.id.isin(R[(R.dataset == ds) & R.dcv_rich_type].id)]
    if ds == "banc":
        A = pd.read_feather("data/banc/banc_888_annotations_cache.feather", columns=["root_id", "fafb_cell_type"])
        A = A.assign(id=A.root_id.astype(str)).drop_duplicates("id")[["id", "fafb_cell_type"]]
        N = N.merge(A, on="id", how="left"); N["type"] = N.fafb_cell_type
    else:
        N["type"] = N.cell_type
    return N


def pile_of(s, L):
    a = np.sum(s < L / 5); b = np.sum(s > 4 * L / 5)
    return np.log2((a + 0.5) / (b + 0.5))


def run(ds, rng):
    N = cohort(ds)
    D = pd.read_parquet(f"data/cache/primary_neurite/pn5/pn5_dcv_{ds}.parquet", columns=["id", "s_um"]); D["id"] = D.id.astype(str)
    S = {k: g.s_um.to_numpy(float) for k, g in D[D.id.isin(N.id)].groupby("id")}
    cab = pd.read_parquet(f"data/cache/primary_neurite/{ds}/trunk_cable_{ds}.parquet", columns=["id", "s_um", "len_um", "radius_swc", "in_cohort"])
    cab = cab[cab.in_cohort]; cab["id"] = cab.id.astype(str)
    CB = {k: g.sort_values("s_um")[["s_um", "len_um", "radius_swc"]].to_numpy(float) for k, g in cab[cab.id.isin(N.id)].groupby("id")}
    rows = []
    for r in N.itertuples():
        s = S.get(r.id)
        if s is None: continue
        L = r.trunk_len_um; s = s[(s >= 0) & (s <= L)]
        if len(s) < MIN_N: continue
        pn = np.nan
        cb = CB.get(r.id)
        if cb is not None:
            rad = np.where(np.isfinite(cb[:, 2]) & (cb[:, 2] > 0), cb[:, 2], np.nanmedian(cb[cb[:, 2] > 0, 2]))
            w = np.pi * rad ** 2 * cb[:, 1]; w = w / w.sum()
            pick = rng.choice(len(cb), len(s), p=w)
            pn = pile_of(np.clip(cb[pick, 0] + (rng.random(len(s)) - 0.5) * cb[pick, 1], 0, L), L)
        rows.append(dict(id=r.id, type=r.type, side=r.side, L=L, n_pn=len(s), pile=pile_of(s, L), pile_null=pn, density=len(s) / L))
    M = pd.DataFrame(rows)
    C = pd.read_csv(f"{DER}/pn_clumpfree_{ds}.csv", dtype={"id": str})[["id", "clump", "p_clump"]]
    M = M.merge(C, on="id", how="left")
    M.to_csv(f"{DER}/pn_pile_clump_neurons_{ds}.csv", index=False, float_format="%.5g")
    B = M.dropna(subset=["type", "clump"])
    T = B.groupby("type").agg(n=("id", "size"), pile=("pile", "median"), clump=("clump", "median"), density=("density", "median"),
                              pile_null=("pile_null", "median")).reset_index()
    T = T[T.n >= 1]          # no type-size floor (ASB 2026-11-11; was n >= 2): a type value is a median of neuron values
    T.to_csv(f"{DER}/pn_pile_clump_types_{ds}.csv", index=False, float_format="%.5g")
    return M, B, T


def lr(B, col):
    s = B[B.side.isin(["left", "right"])].groupby(["type", "side"])[col].median().unstack().dropna()
    r = spearmanr(s.left, s.right)
    return len(s), r.correlation, r.pvalue


def main():
    rng = np.random.default_rng(SEED)
    out = {}
    L = []
    for ds in ("fafb", "banc"):
        M, B, T = run(ds, rng); out[ds] = (M, B, T)
        rn = spearmanr(B.pile, B.clump); rt = spearmanr(T.pile, T.clump); rd = spearmanr(T.pile, T.density); rc = spearmanr(T.clump, T.density)
        L.append(f"{ds.upper()}: {len(M):,} DCV-rich neurons with >= {MIN_N} primary-neurite NP-DCVs; {len(B):,} also with the clumping index "
                 f"(>= 30 cable-table cohort); {len(T):,} types drawn (every type; {(T.n == 1).sum():,} singletons; {(T.n >= 2).sum():,} with >= 2 neurons, the old floor)")
        L.append(f"  type medians: pile median {T.pile.median():.2f} (IQR {T.pile.quantile(.25):.2f} to {T.pile.quantile(.75):.2f}; "
                 f"{(T.pile > 0).mean()*100:.0f}% > 0); clump median {T.clump.median():.2f} (IQR {T.clump.quantile(.25):.2f} to "
                 f"{T.clump.quantile(.75):.2f}; {(T.clump > 0).mean()*100:.0f}% > 0); caliber-shuffle pile median over types {T.pile_null.median():.2f}")
        L.append(f"  Spearman pile vs clump: types {rt.correlation:.2f} (p = {rt.pvalue:.2g}), neurons {rn.correlation:.2f}; "
                 f"pile vs density (types) {rd.correlation:.2f}; clump vs density (types) {rc.correlation:.2f}")
        for col in ("pile", "clump", "density"):
            n, r, p = lr(B, col)
            L.append(f"  L-R {col}: {n} types with both sides, Spearman of side medians {r:.2f} (p = {p:.2g})")
    # the f exemplar types that are not DCV-rich (lLN2X12): the same metrics from all of the type's measured neurons, the
    # clumping index from the same function (python/presynapse/primary_neurite_clumpfree.py one(), same seed rule) -- drawn as an exemplar
    # only, flagged in the sidecar, never among the grey types
    import sys; sys.path.insert(0, "python"); import primary_neurite_clumpfree as CF
    E = pd.read_csv(f"{DER}/pn_exemplars_e_fafb.csv", dtype={"id": str})
    miss = [t for t in E.cell_type if t not in set(out["fafb"][2].type)]
    X = []
    if miss:
        N = pd.read_csv(f"{DER}/trunk_neurons_all_pn_fafb.csv.gz", dtype={"id": str}, low_memory=False,
                        usecols=["id", "cell_type", "side", "status", "root_is_soma", "trunk_len_um"])
        N = N[(N.status == "ok") & (N.root_is_soma == "verified") & (N.trunk_len_um >= 30) & N.cell_type.isin(miss)]
        cab = pd.read_parquet("data/cache/primary_neurite/fafb/trunk_cable_fafb.parquet", columns=["id", "s_um", "len_um", "radius_swc"])
        dcv = pd.read_parquet("data/cache/primary_neurite/fafb/trunk_dcv_fafb.parquet", columns=["id", "s_um"])
        cab["id"] = cab.id.astype(str); dcv["id"] = dcv.id.astype(str)
        crng = np.random.default_rng(CF.SEED)
        for r in N.itertuples():
            s = dcv[dcv.id == r.id].s_um.to_numpy(float); g = cab[cab.id == r.id].sort_values("s_um").reset_index(drop=True)
            s2 = s[(s >= 0) & (s <= r.trunk_len_um)]
            if len(s2) < MIN_N or not len(g): continue
            c = CF.one(s, g, crng)
            X.append(dict(id=r.id, type=r.cell_type, side=r.side, pile=pile_of(s2, r.trunk_len_um), clump=c["clump"] if c else np.nan,
                          density=len(s2) / r.trunk_len_um))
        X = pd.DataFrame(X)
        XT = X.groupby("type").agg(n=("id", "size"), pile=("pile", "median"), clump=("clump", "median"), density=("density", "median")).reset_index()
        XT.to_csv(f"{DER}/pn_pile_clump_exemplar_extra_fafb.csv", index=False, float_format="%.5g")
        for r in XT.itertuples():
            L.append(f"exemplar type not DCV-rich (drawn as exemplar only): {r.type}, {r.n} neurons, pile {r.pile:.2f}, clump {r.clump:.2f}, "
                     f"density {r.density:.2f} /um")
    TF, TB = out["fafb"][2], out["banc"][2]
    J = TF.merge(TB, on="type", suffixes=("_f", "_b"))
    for col in ("pile", "clump", "density"):
        r = spearmanr(J[col + "_f"], J[col + "_b"])
        rf, rb = J[col + "_f"].rank().to_numpy(), J[col + "_b"].rank().to_numpy(); w = np.minimum(J.n_f, J.n_b).to_numpy(float)
        rw = np.cov(rf, rb, aweights=w)[0, 1] / np.sqrt(np.cov(rf, aweights=w) * np.cov(rb, aweights=w))
        J2 = J[(J.n_f >= 2) & (J.n_b >= 2)]; r2 = spearmanr(J2[col + "_f"], J2[col + "_b"])
        L.append(f"FAFB-BANC {col}: {len(J)} shared types (any n), Spearman of type medians {r.correlation:.2f} (p = {r.pvalue:.2g}); "
                 f"weighted by min(n) {rw:.2f}; sensitivity, >= 2 neurons in both (the old floor): {len(J2)} types, {r2.correlation:.2f}")
    open(f"{DER}/pn_pile_clump_stats.txt", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
