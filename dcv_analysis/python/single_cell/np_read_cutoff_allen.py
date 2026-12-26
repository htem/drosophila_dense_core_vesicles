#!/usr/bin/env python3
"""Share of adult central-brain neurons with at least k reads of at least 1 neuropeptide precursor gene, k = 1..10.

Backs the Results sentence "63% of neurons had at least two sequencing reads of a neuropeptide gene, and a stricter five-read
threshold gives 31%". Same cells, panel and count recovery as python/single_cell/np_multiplicity_allen.py (Allen et al. 2026
per-cell cache allen_percell_expr_brain.csv.gz, Kenyon cells excluded by the cache; panel data/reference/np_gene_panel.csv; counts
recovered from the log-normalised value as expm1(x) * nUMI / 1e4), so the k = 2 row equals np_any_ge2_adult_brain_frac.

Columns: all_genes (the headline), no_Nplp1 (the most widely detected precursor left out), depth_matched (after thinning every cell
to the cache's common depth, dsexpr_ columns, cells below it dropped), depth_q1..q4 (all_genes within quartiles of nUMI).

    python3 python/single_cell/np_read_cutoff_allen.py
Writes: data/derived/np_multiplicity/np_any_by_read_cutoff.csv   one row per read cutoff
"""
import csv, os, sys
import numpy as np, pandas as pd

OUTD = os.path.join("data", "derived", "np_multiplicity")
roots = {r["key"]: r["path"] for r in csv.DictReader(open(os.path.join("data", "private", "paths.csv")))}
root = os.environ.get("DCV_ALLEN") or roots.get("allen_root") or roots.get("allen")
f = os.path.join(root, "allen_percell_expr_brain.csv.gz")
if not os.path.exists(f) or os.path.getsize(f) == 0: sys.exit(f"{f} missing or an online-only placeholder")

# Neuropeptide precursor panel, with alternate spellings, as in np_multiplicity_allen.py
panel = set()
for r in csv.DictReader(open(os.path.join("data", "reference", "np_gene_panel.csv"))):
    for k in ("gene", "alt"):
        if (r.get(k) or "").strip(): panel.add(r[k].strip())
hdr = pd.read_csv(f, nrows=0).columns.tolist()
genes = sorted(g for g in panel if "expr_" + g in hdr)
dsg = [g for g in genes if "dsexpr_" + g in hdr]
print(len(genes), "panel genes in cache")
d = pd.read_csv(f, usecols=["cell_id", "nUMI", "depth_matched"] + ["expr_" + g for g in genes] + ["dsexpr_" + g for g in dsg],
                low_memory=False)

# Recover integer read counts from the log-normalised values; stop if they do not come back as integers
x = np.expm1(d[["expr_" + g for g in genes]].to_numpy(float)) * d.nUMI.to_numpy(float)[:, None] / 1e4
raw = np.rint(x)
departure = np.abs(x - raw)[raw < 20].max()
if departure > 0.05: sys.exit(f"counts do not recover as integers (max departure {departure:.3f})")
not_nplp1 = np.array([g != "Nplp1" for g in genes])

# Depth-matched counts: the smallest non-zero thinned value is one read
dm = d.depth_matched.astype(str).str.upper().isin(["TRUE", "1", "T"]).to_numpy()
if dsg:
    ds = np.expm1(d.loc[dm, ["dsexpr_" + g for g in dsg]].to_numpy(float))
    one_read = np.nanmin(ds[ds > 0])
    ds_counts = np.rint(ds / one_read)
quartile = pd.qcut(d.nUMI, 4, labels=False).to_numpy()

rows = []
for k in range(1, 11):
    r = dict(min_reads=k, all_genes=(raw >= k).any(1).mean(), no_Nplp1=(raw[:, not_nplp1] >= k).any(1).mean())
    if dsg: r["depth_matched"] = (ds_counts >= k).any(1).mean()
    for i in range(4): r[f"depth_q{i + 1}"] = (raw[quartile == i] >= k).any(1).mean()
    rows.append(r)
out = pd.DataFrame(rows)
print(out.round(3).to_string(index=False))
os.makedirs(OUTD, exist_ok=True)
out.to_csv(os.path.join(OUTD, "np_any_by_read_cutoff.csv"), index=False)
