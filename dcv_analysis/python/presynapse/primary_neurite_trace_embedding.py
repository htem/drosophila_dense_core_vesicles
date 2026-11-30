#!/usr/bin/env python3
"""primary_neurite_trace_embedding.py -- 3f: UMAP of normalised NP-DCV traces along the primary neurite (ASB 2026-11-11).

TRACE per neuron: NP-DCV counts in 20 bins of relative position s / L (soma edge 0 -> primary-neurite end 1, the arbor
entry), Gaussian-smoothed (SD 0.75 bin, edges reflected), divided by the neuron's own mean (shape only: no count, no length).
SOMA-PILE SCORE: log2((mean of bins 1-4 + 0.05) / (mean of bins 17-20 + 0.05)) of the shape (first vs last fifth).
COHORT: FAFB DCV-rich types (data/derived/presynapse/presyn_pools_cohort.csv), primary neurite >= 30 um, soma root verified, >= 10 NP-DCVs on
it; positions of every measured neuron (O2 job 938d28da, data/cache/primary_neurite/pn5/pn5_dcv_fafb.parquet).
EMBEDDING: umap-learn, metric hellinger on the shape renormalised to sum 1, n_neighbors 30, min_dist 0.3, random_state
20261111; one point per neuron. REGIONS: k-means (k = 8, seed 20261111) on the 2-D embedding; mean shape per region.
NULL: for neurons with a cable table (the >= 30 cohort run), NP-DCVs shuffled within the neurite by caliber (pi r^2 x length,
SWC radius), one draw each, traced the same way and projected with umap.transform. Coverage: the map is gridded 40 x 40
over the real points' range; a cell is "reached" by the null if it holds >= 1 null point; reported: share of real neurons
in cells the null does not reach (and with a stricter >= 3 null points).
REPRODUCIBILITY: per FAFB type with left and right neurons, Euclidean distance between the L and R centroids in the map vs
the same for random L/R pairings across types (1,000 permutations, p = share of permuted means <= observed); BANC preview
traces (>= 30 cohort positions, fafb_cell_type) projected into the FAFB map: FAFB vs BANC centroid distance on shared types
vs random pairings, and Spearman of each map coordinate.
Outputs data/derived/neurite_trunk/pn_trace_embedding_{neurons,regions,null,banc,stats}.csv / .txt.

  python python/presynapse/primary_neurite_trace_embedding.py
"""
import numpy as np
import pandas as pd
import umap
from scipy.ndimage import gaussian_filter1d
from sklearn.cluster import KMeans

NB, SD_BIN, MIN_N, SEED, K = 20, 0.75, 10, 20261111, 8
DER = "data/derived/neurite_trunk"


def shape(s, L):
    c = np.histogram(s[(s >= 0) & (s <= L)], np.linspace(0, L, NB + 1))[0].astype(float)
    c = gaussian_filter1d(c, SD_BIN, mode="reflect")
    return c / c.mean() if c.mean() > 0 else None


def pile(x):
    return np.log2((x[:4].mean() + 0.05) / (x[-4:].mean() + 0.05))


def neurons(ds, pos):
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
    D = pd.read_parquet(pos, columns=["id", "s_um"]); D["id"] = D.id.astype(str)
    S = {k: g.s_um.to_numpy(float) for k, g in D[D.id.isin(N.id)].groupby("id")}
    rows, X = [], []
    for r in N.itertuples():
        s = S.get(r.id)
        if s is None: continue
        s = s[(s >= 0) & (s <= r.trunk_len_um)]
        if len(s) < MIN_N: continue
        x = shape(s, r.trunk_len_um)
        if x is None: continue
        rows.append(dict(id=r.id, type=r.type, side=r.side, L=r.trunk_len_um, n_pn=len(s), pile=pile(x))); X.append(x)
    return pd.DataFrame(rows), np.array(X)


def null_shapes(ds, M, rng):
    C = f"data/cache/primary_neurite/{ds}"
    cab = pd.read_parquet(f"{C}/trunk_cable_{ds}.parquet", columns=["id", "s_um", "len_um", "radius_swc", "in_cohort"])
    cab = cab[cab.in_cohort]; cab["id"] = cab.id.astype(str)
    CB = {k: g.sort_values("s_um")[["s_um", "len_um", "radius_swc"]].to_numpy(float) for k, g in cab[cab.id.isin(M.id)].groupby("id")}
    ids, X = [], []
    for r in M.itertuples():
        cb = CB.get(r.id)
        if cb is None: continue
        rad = np.where(np.isfinite(cb[:, 2]) & (cb[:, 2] > 0), cb[:, 2], np.nanmedian(cb[cb[:, 2] > 0, 2]))
        w = np.pi * rad ** 2 * cb[:, 1]; w = w / w.sum()
        pick = rng.choice(len(cb), r.n_pn, p=w)
        x = shape(np.clip(cb[pick, 0] + (rng.random(r.n_pn) - 0.5) * cb[pick, 1], 0, r.L), r.L)
        if x is not None: ids.append(r.id); X.append(x)
    return ids, np.array(X)


def to_dist(X):
    return X / X.sum(1, keepdims=True)


def main():
    rng = np.random.default_rng(SEED)
    M, X = neurons("fafb", "data/cache/primary_neurite/pn5/pn5_dcv_fafb.parquet")
    U = umap.UMAP(n_neighbors=30, min_dist=0.3, metric="hellinger", random_state=SEED)
    E = U.fit_transform(to_dist(X))
    M["u1"], M["u2"] = E[:, 0], E[:, 1]
    km = KMeans(K, n_init=20, random_state=SEED).fit(E)
    M["region"] = km.labels_ + 1
    reg = pd.DataFrame([dict(region=k + 1, u1=c[0], u2=c[1], n=int((km.labels_ == k).sum()), pile=float(M.pile[km.labels_ == k].median()),
                             **{f"b{j+1}": float(X[km.labels_ == k, j].mean()) for j in range(NB)}) for k, c in enumerate(km.cluster_centers_)])
    nid, NX = null_shapes("fafb", M, rng)
    NE = U.transform(to_dist(NX))
    nul = pd.DataFrame(dict(id=nid, u1=NE[:, 0], u2=NE[:, 1], pile=[pile(x) for x in NX]))
    # coverage on a 40 x 40 grid over the real points
    gx = np.linspace(E[:, 0].min(), E[:, 0].max(), 41); gy = np.linspace(E[:, 1].min(), E[:, 1].max(), 41)
    cell = lambda a: (np.clip(np.searchsorted(gx, a[:, 0]) - 1, 0, 39), np.clip(np.searchsorted(gy, a[:, 1]) - 1, 0, 39))
    H = np.zeros((40, 40)); np.add.at(H, cell(NE), 1)
    cr = cell(E); hit = H[cr]
    sub = M.id.isin(nid).to_numpy()
    lines = [f"FAFB DCV-rich neurons with a measured primary neurite (>= 30 um, soma root) and >= {MIN_N} NP-DCVs on it: n = {len(M)} "
             f"in {M.type.nunique()} types; UMAP hellinger, n_neighbors 30, min_dist 0.3, random_state {SEED}; k-means k = {K}",
             f"soma-pile score log2(first / last fifth of the shape): median {M.pile.median():.2f}, IQR {M.pile.quantile(0.25):.2f} to {M.pile.quantile(0.75):.2f}; "
             f"null (caliber shuffle) median {nul.pile.median():.2f}",
             f"null: {len(nul)} neurons with a cable table projected; share of real neurons in grid cells the null does not reach: "
             f"{(hit == 0).mean():.3f} (all), {(hit[sub] == 0).mean():.3f} (the same {sub.sum()} neurons); cells with < 3 null points: {(hit < 3).mean():.3f}",
             f"share of real neurons with soma-pile score above the null's 95th percentile ({nul.pile.quantile(0.95):.2f}): {(M.pile > nul.pile.quantile(0.95)).mean():.3f}"]
    # left-right reproducibility
    lr = M[M.side.isin(["left", "right"])].groupby(["type", "side"])[["u1", "u2"]].mean().unstack("side").dropna()
    Lc = lr.xs("left", axis=1, level=1).to_numpy(); Rc = lr.xs("right", axis=1, level=1).to_numpy()
    obs = np.linalg.norm(Lc - Rc, axis=1).mean()
    perm = np.array([np.linalg.norm(Lc - Rc[rng.permutation(len(Rc))], axis=1).mean() for _ in range(1000)])
    lines.append(f"L-R: {len(lr)} types with both sides; mean L-R centroid distance {obs:.2f} vs random pairings {perm.mean():.2f} "
                 f"(ratio {obs / perm.mean():.2f}; permutation p = {(np.sum(perm <= obs) + 1) / 1001:.4f})")
    # BANC preview projected
    B, BX = neurons("banc", "data/cache/primary_neurite/banc/pn_dcv_s_preview.parquet")
    BE = U.transform(to_dist(BX)); B["u1"], B["u2"] = BE[:, 0], BE[:, 1]
    fc = M.groupby("type")[["u1", "u2", "pile"]].mean(); bc = B.dropna(subset=["type"]).groupby("type")[["u1", "u2", "pile"]].mean()
    sh = fc.join(bc, lsuffix="_f", rsuffix="_b", how="inner")
    F_, B_ = sh[["u1_f", "u2_f"]].to_numpy(), sh[["u1_b", "u2_b"]].to_numpy()
    o2 = np.linalg.norm(F_ - B_, axis=1).mean()
    p2 = np.array([np.linalg.norm(F_ - B_[rng.permutation(len(B_))], axis=1).mean() for _ in range(1000)])
    lines.append(f"FAFB vs BANC (BANC PREVIEW: >= 30 cohort positions, {len(B)} DCV-rich neurons projected into the FAFB map; types on "
                 f"fafb_cell_type): {len(sh)} shared types; mean centroid distance {o2:.2f} vs random {p2.mean():.2f} (ratio {o2 / p2.mean():.2f}; "
                 f"p = {(np.sum(p2 <= o2) + 1) / 1001:.4f}); Spearman UMAP1 {sh.u1_f.corr(sh.u1_b, method='spearman'):.2f}, "
                 f"UMAP2 {sh.u2_f.corr(sh.u2_b, method='spearman'):.2f}, soma-pile score {sh.pile_f.corr(sh.pile_b, method='spearman'):.2f}")
    lines.append("regions (k-means): " + "; ".join(f"{r.region}: n {r.n}, pile {r.pile:.2f}" for r in reg.itertuples()))
    # supplement: finer regions (k = 12) with FAFB and BANC (projected; nearest region centre) mean shapes
    k12 = KMeans(12, n_init=20, random_state=SEED).fit(E); bl = k12.predict(BE)
    r12 = []
    for k, c in enumerate(k12.cluster_centers_):
        for ds, lab, XX, PP in (("fafb", k12.labels_, X, M.pile.to_numpy()), ("banc", bl, BX, B.pile.to_numpy())):
            w = lab == k
            r12.append(dict(dataset=ds, region=k + 1, u1=c[0], u2=c[1], n=int(w.sum()), pile=float(np.median(PP[w])) if w.any() else np.nan,
                            **{f"b{j+1}": (float(XX[w, j].mean()) if w.any() else np.nan) for j in range(NB)}))
    pd.DataFrame(r12).to_csv(f"{DER}/pn_trace_embedding_regions12.csv", index=False, float_format="%.5g")
    M.to_csv(f"{DER}/pn_trace_embedding_neurons.csv", index=False, float_format="%.5g")
    reg.to_csv(f"{DER}/pn_trace_embedding_regions.csv", index=False, float_format="%.5g")
    nul.to_csv(f"{DER}/pn_trace_embedding_null.csv", index=False, float_format="%.5g")
    B.to_csv(f"{DER}/pn_trace_embedding_banc.csv", index=False, float_format="%.5g")
    open(f"{DER}/pn_trace_embedding_stats.txt", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
