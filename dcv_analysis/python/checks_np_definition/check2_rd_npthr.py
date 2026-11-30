#!/usr/bin/env python3
"""Check 2 (sensitivity, 2026-11-29): Figure 2 held-out cell-type retrieval (pool_rd.py, n = all) restricted to held-out cell types
that are DCV-rich on NP-DCV soma density. Re-implements pool_rd.py's n = "all" arm line for line (same codebook fit, same soft
assignment, same Hellinger vector, same cosine top-1, same 100-shuffle null), first on the original held-out set (must reproduce
summary.json top1 'all'), then:
  A  queries restricted to NP-DCV-rich types, gallery = all held-out neurons (as in the paper's test)
  B  queries AND gallery restricted to NP-DCV-rich types (types re-filtered to >= 2 neurons)
Chance = cell-type labels shuffled across the scored neurons (100 draws), as pool_rd.py.
Usage: check2_rd_npthr.py <ds> <npthr_types.csv> <out.json>"""
import json, sys
import numpy as np, pandas as pd
from sklearn.cluster import MiniBatchKMeans
from sklearn.neighbors import NearestNeighbors

DS, TYPES, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
O = f"/n/data1/hms/neurobio/wilson/dcv_ssl/fig2_final3/redirect/{DS}"
RUN = "set_k64_type_q64b"
N_MAX, K, NULLS = 64, 256, 100
r = pd.read_parquet(f"{O}/rows.parquet", columns=["root_id", "ctype", "split"])
F = np.load(f"{O}/runs/{RUN}_s42_feat.npy").astype(np.float32); assert len(F) == len(r)
m = pd.read_parquet(f"{O}/runs/sup_q64b_heldout_mask.parquet", columns=["sup_heldout"]).sup_heldout.to_numpy(bool)
assert len(m) == len(r)
r, F = r[m].reset_index(drop=True), F[m]
F /= np.linalg.norm(F, axis=1, keepdims=True) + 1e-8
split = r.split.astype(str).to_numpy()
km = MiniBatchKMeans(n_clusters=K, random_state=0, batch_size=8192, n_init=3).fit(F[split == "train"])
C = km.cluster_centers_ / np.linalg.norm(km.cluster_centers_, axis=1, keepdims=True)
te_rows = np.flatnonzero(split == "test")
d, j = NearestNeighbors(n_neighbors=8, metric="cosine").fit(C).kneighbors(F[te_rows])
t = np.median(d[:, 0]) + 1e-6; w = np.exp(-(d - d[:, :1]) / t); w /= w.sum(1, keepdims=True)
g = pd.Series(np.arange(len(te_rows))).groupby(r.root_id.to_numpy()[te_rows]).indices
neu = r.iloc[te_rows].drop_duplicates("root_id").set_index("root_id").ctype
keep = [rt for rt, ix in g.items() if len(ix) >= N_MAX and pd.notna(neu.get(rt))]
ty = neu.reindex(keep).to_numpy(); vc = pd.Series(ty).value_counts(); ok = np.isin(ty, vc.index[vc >= 2])
keep = [k for k, o in zip(keep, ok) if o]; ty = ty[ok]


def vec(ix):
    v = np.zeros(K); np.add.at(v, j[ix].ravel(), w[ix].ravel()); return np.sqrt(v / len(ix))


V = np.stack([vec(g[k]) for k in keep]); V = V / (np.linalg.norm(V, axis=1, keepdims=True) + 1e-12)


def top1(Vs, lab, qmask=None):
    S = Vs @ Vs.T; np.fill_diagonal(S, -np.inf); nn = S.argmax(1); hit = lab[nn] == lab
    return hit.mean() if qmask is None else hit[qmask].mean()


rich = set(pd.read_csv(TYPES).cell_type.astype(str))
pooled = lambda s: pd.Series(s).astype(str).str.replace(r"_[a-z]$", "", regex=True).to_numpy()
tyl = pooled(ty)
q = np.isin(tyl, list(rich))
res = dict(dataset=DS, run=RUN, n_types_npthr_list=len(rich),
           orig=dict(neurons=len(keep), types=int(len(set(ty))), top1=float(top1(V, ty)),
                     null_top1=float(np.mean([top1(V, np.random.default_rng(s).permutation(ty)) for s in range(NULLS)]))))
res["heldout_types_in_list"] = int(len(set(ty[q])))
res["heldout_types_not_in_list"] = sorted(set(ty[~q]))[:50]
# A: restricted queries, full gallery
res["A_queries_restricted"] = dict(neurons=int(q.sum()), types=int(len(set(ty[q]))), top1=float(top1(V, ty, q)),
                                   null_top1=float(np.mean([top1(V, np.random.default_rng(s).permutation(ty), q) for s in range(NULLS)])))
# B: restricted gallery and queries (types re-filtered to >= 2 neurons)
tq = ty[q]; vq = pd.Series(tq).value_counts(); okq = np.isin(tq, vq.index[vq >= 2])
Vb, tb = V[q][okq], tq[okq]
res["B_gallery_and_queries_restricted"] = dict(neurons=int(len(tb)), types=int(len(set(tb))), top1=float(top1(Vb, tb)),
                                               null_top1=float(np.mean([top1(Vb, np.random.default_rng(s).permutation(tb)) for s in range(NULLS)])))
# also: the complement (types NOT NP-DCV-rich), queries only, full gallery
res["C_queries_not_rich"] = dict(neurons=int((~q).sum()), types=int(len(set(ty[~q]))),
                                 top1=float(top1(V, ty, ~q)) if (~q).any() else None)
summ = json.load(open(f"{O}/pool_rd_{RUN}/summary.json"))
res["summary_json_top1_all"] = summ["by_n"]["all"]["top1_mean"]; res["summary_json_null_top1"] = summ["null_top1"]
res["summary_json_neurons_types"] = [summ["neurons"], summ["types"]]
print(json.dumps(res, indent=1)); json.dump(res, open(OUT, "w"), indent=1)
