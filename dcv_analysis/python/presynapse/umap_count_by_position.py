"""How much of a neuron's vesicle count its POSITION in figure 5(i)/(j) predicts.

For a sample of neurons, log10 detection count is predicted as the mean over its k nearest layout neighbours
(itself excluded); reports R^2 and Spearman rho for the euclidean and cosine layouts. A per-axis correlation
cannot see a gradient UMAP has folded into a curve, hence the neighbour predictor. The R captions read the json.

Run : ~/.conda/envs/dcvssl/bin/python python/presynapse/umap_count_by_position.py [--suffix '']
Out : data/derived/dcv_appearance/neuron_embedding_count_by_position{suffix}.json
"""
import argparse, json, os
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.neighbors import NearestNeighbors

ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
ap.add_argument("--suffix", default="")
ap.add_argument("--n", type=int, default=30000, help="neurons sampled")
ap.add_argument("--k", type=int, default=25, help="layout neighbors")
ap.add_argument("--seed", type=int, default=42)
A = ap.parse_args()
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
src = os.path.join(REPO, "data", "derived", "dcv_appearance", f"neuron_embeddings{A.suffix}.parquet")
d = pd.read_parquet(src, columns=["fx", "fy", "gx", "gy", "n_det"])
y_all = np.log10(d.n_det.to_numpy(float))
rng = np.random.default_rng(A.seed)
idx = rng.choice(len(d), size=min(A.n, len(d)), replace=False)
out = dict(source=os.path.relpath(src, REPO), n_neurons=int(len(d)), n_sampled=int(len(idx)),
           k=A.k, seed=A.seed, target="log10 n_det")
for name, (xc, yc) in (("euclidean", ("fx", "fy")), ("cosine", ("gx", "gy"))):
    X = d[[xc, yc]].to_numpy(float)
    nn = NearestNeighbors(n_neighbors=A.k + 1).fit(X)
    _, nb = nn.kneighbors(X[idx])
    pred = y_all[nb[:, 1:]].mean(axis=1)          # column 0 is the neuron itself
    y = y_all[idx]
    r2 = 1 - np.sum((y - pred) ** 2) / np.sum((y - y.mean()) ** 2)
    out[name] = dict(r2=round(float(r2), 4), spearman=round(float(spearmanr(y, pred)[0]), 4))
    print(f"{name}: count variance explained by position {100*r2:.1f}%, rho {out[name]['spearman']:.3f}")
dst = os.path.join(REPO, "data", "derived", "dcv_appearance", f"neuron_embedding_count_by_position{A.suffix}.json")
json.dump(out, open(dst, "w"), indent=1)
print("wrote", os.path.relpath(dst, REPO))
