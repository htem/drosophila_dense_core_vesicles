"""Unsupervised cell-type groups from DCV geometry, cached for the figure.

Cell types (>= 3 neurons) are k-means clustered (K=8) on per-neuron medians and IQRs of vesicle
geometry, aggregated to the type. The DCV-rich label is never shown to the clustering; each group's
DCV-rich fraction is then tested against the rest (Fisher exact). Unlike a supervised AUC, the label
is out-of-sample here.

Inputs (data/derived/dcv_appearance/): <ds>_neuron_geometry.feather, <ds>_nucleus_celltype.csv,
<ds>_celltype_rich.csv. Outputs: <ds>_geometry_celltype_groups.csv (per group) and
<ds>_geometry_celltype_assignment.csv (per type), read by the figure panel.

    python3 python/dcv_appearance/dcv_geometry_celltype_groups.py fafb
    python3 python/dcv_appearance/dcv_geometry_celltype_groups.py banc
"""
import sys, os
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
from scipy.stats import fisher_exact

IN_DIR = "data/derived/dcv_appearance"
SEED = 42
K = 8
MIN_NEURONS_TYPE = 3
MIN_GROUP = 5      # a group of one or two types is noise, not a finding


def main(ds):
    n = pd.read_feather(os.path.join(IN_DIR, f"{ds}_neuron_geometry.feather"))
    key = pd.read_csv(os.path.join(IN_DIR, f"{ds}_nucleus_celltype.csv"),
                      dtype={"nucleus_id": "float64"})
    rich = pd.read_csv(os.path.join(IN_DIR, f"{ds}_celltype_rich.csv"))
    d = n.merge(key, on="nucleus_id").merge(rich, on="cell_type")
    feats = [c for c in d.columns if c.endswith(("_med", "_iqr"))]
    ct = d.groupby("cell_type")[feats].median()
    ct["rich"] = d.groupby("cell_type")["rich"].first()
    ct["n_neurons"] = d.groupby("cell_type").size()
    ct = ct[ct["n_neurons"] >= MIN_NEURONS_TYPE]
    X = StandardScaler().fit_transform(np.nan_to_num(ct[feats].to_numpy(float)))
    lab = KMeans(K, random_state=SEED, n_init=10).fit_predict(X)
    ct["group"] = lab

    base = float(ct["rich"].mean())
    rows = []
    for g in range(K):
        m = lab == g
        a, b = int(ct.rich[m].sum()), int(m.sum() - ct.rich[m].sum())
        c, e = int(ct.rich[~m].sum()), int((~m).sum() - ct.rich[~m].sum())
        orr, p = fisher_exact([[a, b], [c, e]])
        rows.append({"group": f"g{g}", "n_types": int(m.sum()), "n_rich": a,
                     "frac_rich": a / max(int(m.sum()), 1),
                     "odds_ratio": float(orr), "p": float(p)})
    out = pd.DataFrame(rows)
    # Drop groups under MIN_GROUP types (and say so): a tiny group sits at 0% or 100% by
    # construction and would set the panel's range on one cell type.
    small = out[out["n_types"] < MIN_GROUP]
    if len(small):
        print(f"  dropping {len(small)} group(s) with < {MIN_GROUP} types "
              f"({int(small['n_types'].sum())} types): a group that small fixes its own rate.",
              flush=True)
    out = out[out["n_types"] >= MIN_GROUP].sort_values("frac_rich", ascending=False)
    out["baseline_frac_rich"] = base
    out["dataset"] = ds.upper()

    f = os.path.join(IN_DIR, f"{ds}_geometry_celltype_groups.csv")
    out.to_csv(f, index=False)
    ct.reset_index()[["cell_type", "group", "rich", "n_neurons"]].to_csv(
        os.path.join(IN_DIR, f"{ds}_geometry_celltype_assignment.csv"), index=False)
    print(f"{ds}: {len(ct):,} cell types, baseline {100*base:.1f}% DCV-rich; "
          f"groups span {100*out.frac_rich.min():.1f}% to {100*out.frac_rich.max():.1f}%", flush=True)
    print(f"wrote {f}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "fafb")
