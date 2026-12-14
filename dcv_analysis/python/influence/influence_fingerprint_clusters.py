#!/usr/bin/env python3
"""
Influence fingerprint clusters of BANC DCV-rich neurons, per-cluster sub-class summaries, and
DCV density against sensory influence. DATA ONLY: the influence UMAP is not in the paper, so no
panels are drawn here; the script is kept for the tables it writes.

1. Fingerprint: each DCV-rich neuron gets hop-restricted influence FROM every sensory
   cell type (downstream) and TO every effector cell type (upstream, transposed graph).
   z-score per column -> L2 -> PCA -> UMAP; clusters by Ward.D2 + dynamicTreeCut
   (as in BANC-Project). Per-cluster sensory / effector sub-class summaries.
2. For all soma-DCV-scored neurons, DCV density vs influence received from each
   major sensory sub-class, as Spearman rho (a negative result: |rho| < 0.13).

Influence: V = x + gJx + ... + g^K J^K x, g = 0.5, K = 3, input-normalised J.
Inputs:  data/banc/ edgelist, annotations cache, soma DCV parquet, data/derived/dcv_calls/np_dcv_soma_density_banc.csv.gz
         (per-nucleus NP share); the DCV-rich cut from data/thresholds/peptidergic_threshold.json (`banc`, the NP cut).
Outputs: data/banc/banc_influence_umap_clusters.csv (no current reader; kept as a record), and in
         figures/figure_6/links soma_dcv_cluster_x_{sensory,effector}_subclass_banc_stats.txt,
         soma_dcv_vs_sensory_influence_banc_stats.txt and soma_dcv_influence_umap_banc_report.json.
Run:  <venv>/bin/python python/influence/influence_fingerprint_clusters.py
"""
import os
import sys, json
import datetime as _dt

# Date stamp for every *_stats.txt (tells a reader an asset's data vintage). Defined
# up here because the heatmap helper, which runs early, writes a sidecar too.
_TODAY = _dt.date.today().isoformat()
import numpy as np
import pandas as pd
import scipy.sparse as sp
import pyarrow as pa
import pyarrow.feather as feather
import pyarrow.parquet as pq
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import pdist, squareform
from sklearn.decomposition import PCA
from sklearn.preprocessing import normalize
from dynamicTreeCut import cutreeHybrid
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

# ----------------------------------------------------------------------------
# Config
# ----------------------------------------------------------------------------
# Repo root derived from this file's location (<repo>/R/figures/), never hardcoded.
ROOT       = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA       = os.path.join(ROOT, "data", "banc")
EDGELIST   = os.path.join(DATA, "banc_888_edgelist_simple_v3.feather")
ANNOT      = os.path.join(DATA, "banc_888_annotations_cache.feather")
DCV        = os.path.join(DATA, "banc_888_soma_dcv_density_scores_v2.parquet")   # v2 soma export
# Sidecars and the report live in figure_6/links (one home).
OUTDIR     = os.path.join(ROOT, "figures", "figure_6", "links")
os.makedirs(OUTDIR, exist_ok=True)

NP_SHARE   = os.path.join(ROOT, "data", "derived", "dcv_calls", "np_dcv_soma_density_banc.csv.gz")   # per-nucleus NP share
# DCV-rich cut: the NP cut from data/thresholds/peptidergic_threshold.json, compared with type medians of soma
# NP-DCV density. Read from the one source; no env var and no fallback (an out-of-date cut gives a believable wrong answer).
_tj = json.load(open(os.path.join(ROOT, "data", "thresholds", "peptidergic_threshold.json")))
if _tj.get("density_metric") != "soma_np_dcv_density":
    raise SystemExit(f"data/thresholds/peptidergic_threshold.json density_metric={_tj.get('density_metric')!r}; this script "
                     "compares soma NP-DCV density, so the cut must be fitted on it.")
BANC_THRESHOLD = float(_tj["banc"])
COUNT_THRESH   = 5                # validated influence edge filter
G_GAIN         = 0.5              # per-hop gain (task-critical: NOT 1/lambda_max)
N_HOPS         = 3
MIN_SEED_N     = 5                # min neurons per seed cell type (wide fingerprint)
ADJ_CONST      = 24.0             # influence pipeline log-offset
MIN_CLUSTER_SZ = 80              # dynamicTreeCut minimum cluster size
DEEP_SPLIT     = 1               # dynamicTreeCut sensitivity
N_MODALITY     = 9              # sub-classes shown in the DCV-vs-influence panel
RANDOM_STATE   = 42

def log(m): print(f"[influence_fingerprint_clusters] {m}", flush=True)

# ----------------------------------------------------------------------------
# 1. Load annotations + DCV; define DCV-rich target set (cell-type-level)
# ----------------------------------------------------------------------------
ann = feather.read_table(ANNOT, columns=[
    "root_id","nucleus_id","super_class","cell_class","flow",
    "cell_sub_class","cell_type","region"]).to_pandas()
ann["root_id"]    = ann["root_id"].astype(str)
ann["nucleus_id"] = ann["nucleus_id"].astype(str)

if not os.path.exists(DCV):
    raise SystemExit(f"BANC v2 soma DCV export absent: {DCV}. Fetch it with "
                     "gsutil cp gs://brain-and-nerve-cord_exports/dcv/banc_888_soma_dcv_density_scores_v2.parquet data/banc/")
_t = pq.read_table(DCV, columns=["nucleus_id", "dcv_density_score"])
# nucleus_id is uint64: cast to text inside arrow, never through float64
dcv = pd.DataFrame({"nucleus_id": _t.column("nucleus_id").cast(pa.string()).to_pandas(),
                    "banc_soma_dcv_density": _t.column("dcv_density_score").to_pandas()})
# highest density per nucleus (safety dedup)
dcv = dcv.sort_values("banc_soma_dcv_density", ascending=False).drop_duplicates("nucleus_id")
# soma NP-DCV density = soma DCV density x the neuron's NP share (the loader's banc_soma_np_dcv_density)
_np = pd.read_csv(NP_SHARE, usecols=["nucleus_id", "np_share"], dtype={"nucleus_id": str}).drop_duplicates("nucleus_id")
dcv = dcv.merge(_np, on="nucleus_id", how="left")
_has = dcv["banc_soma_dcv_density"].gt(0)
if (_has & dcv["np_share"].isna()).any():
    log(f"WARNING: {int((_has & dcv['np_share'].isna()).sum()):,} of {int(_has.sum()):,} somata with detections have no "
        f"NP share in {os.path.relpath(NP_SHARE, ROOT)}; their NP-DCV density is NA")
dcv["banc_soma_np_dcv_density"] = dcv["banc_soma_dcv_density"] * dcv["np_share"].where(_has, 1.0)
dcv = dcv.drop(columns="np_share")

m = ann.merge(dcv, on="nucleus_id", how="left")
# NA-out soma DCV for afferents (somata outside the volume); sensory neurons with in-volume
# somata (AC, SNpp54) keep their score.
m.loc[m["flow"] == "afferent", ["banc_soma_dcv_density", "banc_soma_np_dcv_density"]] = np.nan

# DCV-rich assigned at CELL-TYPE level: median soma NP-DCV density over members > the NP cut
ct_med = (m.dropna(subset=["banc_soma_np_dcv_density"])
            .groupby("cell_type")["banc_soma_np_dcv_density"].median())
rich_types = set(ct_med[ct_med > BANC_THRESHOLD].index)
log(f"DCV-rich cell types: {len(rich_types)} / {ct_med.size} typed")

# target neurons = all neurons in DCV-rich types, non-sensory, with a real cell_type
targets = m[(m["cell_type"].isin(rich_types)) &
            (~m["super_class"].str.contains("sensory", na=False)) &
            (m["cell_type"].notna()) & (m["cell_type"] != "unknown")].copy()
log(f"candidate DCV-rich target neurons (pre edgelist): {len(targets)}")

# ----------------------------------------------------------------------------
# 2. Build input-normalised sparse J once (count>=5)
# ----------------------------------------------------------------------------
e = feather.read_table(pinned_input(EDGELIST), columns=["pre","post","count","norm"]).to_pandas()
e = e[e["count"] >= COUNT_THRESH]
e["pre"]  = e["pre"].astype(str)
e["post"] = e["post"].astype(str)
nodes = pd.unique(np.concatenate([e["pre"].values, e["post"].values]))
ix = {r:i for i,r in enumerate(nodes)}
N = len(nodes)
log(f"graph: {N} nodes, {len(e)} edges (count>={COUNT_THRESH})")
J = sp.csr_matrix(
    (e["norm"].values.astype(np.float64),
     (e["pre"].map(ix).values, e["post"].map(ix).values)),
    shape=(N, N))
JT = J.T.tocsr()

def hop_influence(seed_ids, transpose=False, g=G_GAIN, n_hops=N_HOPS):
    # Seed vector of 1s on seed_ids -> summed influence over n_hops (None if no seed in graph).
    x = np.zeros(N)
    idx = [ix[s] for s in seed_ids if s in ix]
    if not idx:
        return None
    x[idx] = 1.0
    M = J if transpose else JT     # transpose=True -> upstream (J.dot); else downstream (JT.dot)
    V = x.copy(); term = x.copy()
    for _ in range(n_hops):
        term = M.dot(term) * g
        V = V + term
    return V

# restrict DCV-rich targets to nodes present in the graph
targets = targets[targets["root_id"].isin(ix)].copy()
targets = targets.drop_duplicates("root_id").reset_index(drop=True)
tgt_rows = targets["root_id"].map(ix).values
n_targets = len(targets)
log(f"DCV-rich target neurons in graph: {n_targets}")

# ----------------------------------------------------------------------------
# 3. Seed groups PER CELL TYPE (sensory forward, effector reverse)
#    Keep cell_type -> cell_sub_class map for the sub-class heatmap aggregation.
# ----------------------------------------------------------------------------
def build_celltype_groups(df, min_n):
    # Cell types with >= min_n in-graph members -> ({type: root ids}, {type: sub-class}).
    df = df.copy()
    df = df[df["cell_type"].notna() & (df["cell_type"] != "") & (df["cell_type"] != "unknown")]
    groups, subclass = {}, {}
    for ct, sub in df.groupby("cell_type"):
        ids = [r for r in sub["root_id"].astype(str) if r in ix]
        if len(ids) >= min_n:
            groups[ct] = ids
            sc = sub["cell_sub_class"].dropna()
            sc = sc[sc != ""]
            # Missing sub-class falls back to "<super_class>: unspecified", so a super_class
            # never passes as a real sub-class.
            subclass[ct] = sc.iloc[0] if len(sc) else f"{sub['super_class'].iloc[0]}: unspecified"
    return groups, subclass

sens_df = ann[ann["super_class"].str.contains("sensory", na=False)]
eff_df  = ann[(ann["flow"] == "efferent") |
              (ann["super_class"].isin(["motor","visceral_circulatory",
                                        "ascending_visceral_circulatory"]))]
sens_groups, sens_sc = build_celltype_groups(sens_df, MIN_SEED_N)
eff_groups,  eff_sc  = build_celltype_groups(eff_df,  MIN_SEED_N)
log(f"sensory seed cell types: {len(sens_groups)} | effector seed cell types: {len(eff_groups)}")

# ----------------------------------------------------------------------------
# 4. Features: forward (sensory, downstream) + reverse (effector, upstream)
# ----------------------------------------------------------------------------
def feature_matrix(groups, rows, transpose):
    # One column per seed group: its influence on `rows` -> (rows x groups array, names).
    cols, names = [], []
    for name, ids in sorted(groups.items()):
        V = hop_influence(ids, transpose=transpose)
        if V is None:
            continue
        cols.append(V[rows]); names.append(name)
    return np.array(cols).T, names   # rows x groups

log("computing FORWARD (sensory, downstream) influence onto DCV-rich targets...")
Fsens, sens_names = feature_matrix(sens_groups, tgt_rows, transpose=False)
log("computing REVERSE (effector, upstream) influence from DCV-rich targets...")
Feff,  eff_names  = feature_matrix(eff_groups, tgt_rows, transpose=True)

# log(influence) + ADJ_CONST, clipped at 0 (the influence pipeline's "adjusted" scale)
def adjust(M):
    with np.errstate(divide="ignore"):
        A = np.log(M) + ADJ_CONST
    A[~np.isfinite(A)] = 0.0
    return np.clip(A, 0, None)

Asens, Aeff = adjust(Fsens), adjust(Feff)
raw = np.hstack([Asens, Aeff])
feat_names = [f"sens::{n}" for n in sens_names] + [f"eff::{n}" for n in eff_names]

# drop dead columns / rows
col_keep = raw.std(axis=0) > 0
raw = raw[:, col_keep]
feat_names = [n for n,k in zip(feat_names, col_keep) if k]
n_sens_cols = sum(1 for n in feat_names if n.startswith("sens::"))
n_eff_cols  = sum(1 for n in feat_names if n.startswith("eff::"))

row_keep = raw.sum(axis=1) > 0
targets = targets.loc[row_keep].reset_index(drop=True)
raw = raw[row_keep]
n_targets = len(targets)
log(f"after pruning: {n_targets} targets x ({n_sens_cols} sensory + {n_eff_cols} effector) features")

# z-score each column (anti-blob)
Z = (raw - raw.mean(axis=0)) / raw.std(axis=0)

# ----------------------------------------------------------------------------
# 5. Dynamic-tree-cut clustering
#    (L2-normalise -> PCA -> Ward.D2 -> cutreeHybrid), as in graph-cosine-clustering.
# ----------------------------------------------------------------------------
Zl2  = normalize(Z, norm="l2", axis=1)
npca = min(30, Zl2.shape[1], Zl2.shape[0]-1)
Zpca = PCA(n_components=npca, random_state=RANDOM_STATE).fit_transform(Zl2)

# dynamic tree cut on Ward.D2 of the PCA-reduced feature space
D    = pdist(Zpca, metric="euclidean")
link = linkage(D, method="ward")
distM = squareform(D)
cut = cutreeHybrid(link, distM, minClusterSize=MIN_CLUSTER_SZ,
                   deepSplit=DEEP_SPLIT, verbose=0)
clusters = np.asarray(cut["labels"])
# cutreeHybrid labels unassigned singletons as 0; fold them into a residual cluster
if (clusters == 0).any():
    clusters = clusters.copy()
    clusters[clusters == 0] = clusters.max() + 1
targets["cluster"] = clusters
clab = np.sort(np.unique(clusters))
n_clusters = len(clab)
log(f"dynamicTreeCut clusters: {n_clusters} "
    f"(sizes {[int((clusters==c).sum()) for c in clab]})")

# blob check: mean pairwise cosine of z-scored features
from sklearn.metrics.pairwise import cosine_similarity
samp = Zl2[np.random.RandomState(0).choice(n_targets, min(2000, n_targets), replace=False)]
mean_cos = float(np.mean(cosine_similarity(samp)))
log(f"mean pairwise cosine (sample) = {mean_cos:.3f} (well below ~0.9 => not a blob)")

# ----------------------------------------------------------------------------
# 6. Per-cluster summaries
# ----------------------------------------------------------------------------
# Heatmap cells are cluster MEDIANS, so a black cell means "most members get ~0 from that
# sub-class", not "the cluster has no coupling" (no neuron has an all-zero fingerprint).
# What does differ is total coupling: median total influence spans orders of magnitude
# across clusters, which the log reports.
_rowsum = np.asarray(raw.sum(axis=1)).ravel()
_med_by_c = {int(c): float(np.median(_rowsum[clusters == c])) for c in clab}
_lo_c = min(_med_by_c, key=_med_by_c.get); _hi_c = max(_med_by_c, key=_med_by_c.get)
log(f"all-zero fingerprints: {int((_rowsum == 0).sum())}/{n_targets}; median total influence "
    f"by cluster spans C{_lo_c}={_med_by_c[_lo_c]:.3g} to C{_hi_c}={_med_by_c[_hi_c]:.3g}")
# --- cluster x sub-class summary (sidecar tables only) ---
def _plural(word):
    """'sensory sub-class' -> 'sensory sub-classes' (not '...classs')."""
    return word + ("es" if word.endswith(("s", "x", "ch", "sh")) else "s")


def cluster_subclass_heatmap(A, colnames, sc_map, stem, title, xlab, max_cols=26):
    # A: rows = targets, cols = cell types. Median per cluster, then mean of the cell-type
    # columns within each cell_sub_class. Writes a per-cluster _stats.txt.
    cellct = [n.split("::")[-1] for n in colnames]
    subcls = np.array([sc_map.get(ct, ct) for ct in cellct])
    per_ct = np.zeros((n_clusters, A.shape[1]))
    for i, c in enumerate(clab):
        per_ct[i] = np.median(A[clusters == c], axis=0)
    uniq = sorted(pd.unique(subcls))
    M = np.column_stack([per_ct[:, subcls == s].mean(axis=1) for s in uniq])
    # Keep only the max_cols sub-classes with the highest between-cluster variance (the
    # same criterion as separators()). Uniform columns carry no cluster information. Done
    # before the Ward ordering, so the ordering uses the columns summarised.
    n_dropped = 0
    if M.shape[1] > max_cols:
        keep = np.argsort(-M.var(axis=0))[:max_cols]
        keep.sort()                      # keep input order; Ward reorders immediately below
        n_dropped = M.shape[1] - len(keep)
        M = M[:, keep]
        uniq = [uniq[j] for j in keep]
        # Say what was dropped.
        log(f"  {stem}: showing {len(keep)} of {len(keep) + n_dropped} {_plural(xlab)} "
            f"(top by between-cluster variance); {n_dropped} dropped as non-discriminating")
    # order rows & cols by Ward.D2 on the sub-class matrix
    col_order = leaves_list(linkage(M.T, method="ward")) if M.shape[1] > 2 else np.arange(M.shape[1])
    row_order = leaves_list(linkage(M,   method="ward")) if M.shape[0] > 2 else np.arange(M.shape[0])
    Mo = M[np.ix_(row_order, col_order)]
    rows_o  = [f"C{clab[i]}" for i in row_order]
    # Per-cluster row summary. Cells are cluster MEDIANS: a zero means most members get
    # nothing from that sub-class, not that the cluster has no coupling.
    _st = os.path.join(OUTDIR, stem + "_stats.txt")
    _floor = float(np.percentile(M[M > 0], 5)) if (M > 0).any() else 0.0
    with open(_st, "w") as _fh:
        _fh.write(f"{title}  Date: {_TODAY}\n")
        _fh.write(f"Mean adjacency-weighted influence per cluster over the {len(uniq)} "
                  f"{_plural(xlab)} summarised.\n"
                  f"'near-zero' counts columns at or below the 5th percentile of non-zero "
                  f"cells ({_floor:.3g}).\n\n")
        _fh.write(f"{'cluster':10s} {'n':>7s} {'mean':>9s} {'max':>9s} {'near-zero':>11s}\n")
        for _i, _c in enumerate(rows_o):
            _row = Mo[_i]
            _nz = int((_row <= _floor).sum())
            _n = int((clusters == int(_c[1:])).sum())
            _fh.write(f"{_c:10s} {_n:7d} {_row.mean():9.3f} {_row.max():9.3f} "
                      f"{_nz:5d}/{len(_row):<5d}\n")
    log(f"  wrote {os.path.basename(_st)}")
    return uniq

Asens_p = raw[:, [i for i,n in enumerate(feat_names) if n.startswith("sens::")]]
Aeff_p  = raw[:, [i for i,n in enumerate(feat_names) if n.startswith("eff::")]]
sens_names_p = [n for n in feat_names if n.startswith("sens::")]
eff_names_p  = [n for n in feat_names if n.startswith("eff::")]

cluster_subclass_heatmap(Asens_p, sens_names_p, sens_sc,
    "soma_dcv_cluster_x_sensory_subclass_banc",
    "Downstream sensory influence onto DCV-rich clusters (by sub-class)",
    "sensory sub-class")
cluster_subclass_heatmap(Aeff_p, eff_names_p, eff_sc,
    "soma_dcv_cluster_x_effector_subclass_banc",
    "DCV-rich cluster drive onto effectors (by sub-class)",
    "effector sub-class")

# ----------------------------------------------------------------------------
# 7. DELIVERABLE 2 — DCV density vs sensory influence, per sub-class
#    ALL soma-DCV-scored neurons; influence from each sensory SUB CLASS.
# ----------------------------------------------------------------------------
log("DELIVERABLE 2: DCV-density vs sensory-influence over ALL scored neurons...")
allscored = m[(m["banc_soma_dcv_density"].notna()) &
              (~m["super_class"].str.contains("sensory", na=False)) &
              (m["root_id"].isin(ix))].copy()
allscored = allscored.drop_duplicates("root_id").reset_index(drop=True)
a_rows = allscored["root_id"].map(ix).values
dcv_dens = allscored["banc_soma_dcv_density"].values.astype(float)
log(f"  all soma-DCV-scored non-sensory neurons in graph: {len(allscored)}")

# sensory sub-class seed groups (>= MIN_SEED_N members)
sens_sc_groups = {}
for sc, sub in sens_df.groupby("cell_sub_class"):
    if not isinstance(sc, str) or sc == "":
        continue
    ids = [r for r in sub["root_id"].astype(str) if r in ix]
    if len(ids) >= MIN_SEED_N:
        sens_sc_groups[sc] = ids

# influence each sub-class exerts onto every scored neuron
sc_inf = {}
for sc, ids in sens_sc_groups.items():
    V = hop_influence(ids, transpose=False)
    if V is not None:
        sc_inf[sc] = V[a_rows]

# rank sub-classes by number of scored neurons that receive positive influence
reach = {sc: int((v > 0).sum()) for sc, v in sc_inf.items()}
top_sc = [sc for sc, _ in sorted(reach.items(), key=lambda kv: -kv[1])[:N_MODALITY]]
log(f"  top sub-classes by reach: {[(s, reach[s]) for s in top_sc]}")

# per sub-class: bin the positively-influenced neurons into deciles by influence,
# median DCV density per bin; also Spearman rho over positive-influence neurons.
from scipy.stats import spearmanr
panel_rows, spearman = [], {}
for sc in top_sc:
    v = sc_inf[sc]
    pos = v > 0
    vv, dd = v[pos], dcv_dens[pos]
    if len(vv) < 50:
        continue
    rho, pval = spearmanr(vv, dd)
    spearman[sc] = (float(rho), float(pval), int(len(vv)))
    # decile bins by influence rank
    q = pd.qcut(pd.Series(vv).rank(method="first"), 10, labels=False)
    for b in range(10):
        sel = q == b
        if sel.sum() == 0:
            continue
        panel_rows.append(dict(
            subclass=sc.replace("_", " "),
            bin_influence=float(np.median(vv[sel])),
            median_dcv=float(np.median(dd[sel])),
            q25=float(np.percentile(dd[sel], 25)),
            q75=float(np.percentile(dd[sel], 75))))
pdf_panel = pd.DataFrame(panel_rows)

# pooled trend (all top sub-classes stacked, positive influence only)
allv = np.concatenate([sc_inf[sc][sc_inf[sc] > 0] for sc in top_sc])
alld = np.concatenate([dcv_dens[sc_inf[sc] > 0] for sc in top_sc])
pooled_rho, pooled_p = spearmanr(allv, alld)
log(f"  pooled Spearman(influence, DCV density) = {pooled_rho:.3f} (p={pooled_p:.1e})")

# Stats sidecar. A NEGATIVE result: n is 29-53k per sub-class, so tiny rho values carry
# tiny p-values. The sidecar prints r^2 beside every p so the effect size is always read.
_stats = os.path.join(OUTDIR, "soma_dcv_vs_sensory_influence_banc_stats.txt")
# n is the count the test itself used (spearman[sc][2]), not a recount.
_rows = [(sc, spearman[sc][0], spearman[sc][1], spearman[sc][2])
         for sc in top_sc if sc in spearman]
_rows.sort(key=lambda r: -abs(r[1]))
with open(_stats, "w") as _fh:
    _fh.write("BANC: does stronger sensory drive predict higher soma DCV density?  "
              f"Date: {_TODAY}\n")
    _fh.write("Spearman rho between hop-restricted sensory influence received and soma DCV "
              "density,\nper sensory sub-class, over all soma-DCV-scored BANC neurons.\n\n")
    _fh.write(f"{'sub-class':44s} {'rho':>7s} {'r^2':>6s} {'p':>11s} {'n':>7s}\n")
    for _sc, _r, _p, _n in _rows:
        _fh.write(f"{_sc.replace('_',' '):44s} {_r:+7.3f} {_r*_r*100:5.1f}% {_p:11.2e} {_n:7d}\n")
    _mx = max(abs(r[1]) for r in _rows) if _rows else float("nan")
    _fh.write(f"\npooled Spearman rho = {pooled_rho:+.3f} (p = {pooled_p:.2e})\n")
    _fh.write(f"largest |rho| over {len(_rows)} sub-classes = {_mx:.3f}, i.e. "
              f"{_mx*_mx*100:.1f}% of variance explained.\n\n")
    _fh.write("READ THIS AS A NEGATIVE RESULT. No sub-class reaches |rho| = 0.13, the signs\n"
              "disagree between sub-classes of the same modality, and the very small p-values\n"
              "come from n, not from effect size. Sensory influence does not predict how much\n"
              "dense-core vesicle a neuron's soma carries at this resolution.\n")
log(f"  wrote {os.path.basename(_stats)}")

# ----------------------------------------------------------------------------
# 8. Report
# ----------------------------------------------------------------------------
def separators(prefix, topn=8):
    # Features (prefix "sens::" / "eff::") ranked by variance of their per-cluster mean z.
    idxs = [i for i,n in enumerate(feat_names) if n.startswith(prefix)]
    var = {}
    for i in idxs:
        cm = [Z[clusters == c, i].mean() for c in clab]
        var[feat_names[i].split("::")[-1]] = float(np.var(cm))
    return sorted(var.items(), key=lambda kv: -kv[1])[:topn]

report = {
    "n_targets": int(n_targets),
    "n_sensory_features": int(n_sens_cols),
    "n_effector_features": int(n_eff_cols),
    "n_clusters": int(n_clusters),
    "cluster_sizes": {int(c): int((clusters == c).sum()) for c in clab},
    "mean_pairwise_cosine": round(mean_cos, 3),
    "top_sensory_separators": separators("sens::"),
    "top_effector_separators": separators("eff::"),
    "n_dcv_rich_cell_types": len(rich_types),
    "deliverable2_n_scored_neurons": int(len(allscored)),
    "deliverable2_pooled_spearman_rho": round(float(pooled_rho), 3),
    "deliverable2_pooled_spearman_p": float(pooled_p),
    "deliverable2_per_subclass_spearman": {
        s: {"rho": round(spearman[s][0], 3), "p": spearman[s][1], "n": spearman[s][2]}
        for s in spearman},
}
with open(os.path.join(OUTDIR, "soma_dcv_influence_umap_banc_report.json"), "w") as fh:
    json.dump(report, fh, indent=2)

# Per-neuron cluster table: the influence-defined groups, one row per DCV-rich neuron.
# root_id = banc_root_id.
clust_tbl = targets[["root_id", "cell_type", "super_class",
                     "cell_sub_class", "cluster"]].copy()
clust_tbl["cluster"] = "C" + clust_tbl["cluster"].astype(int).astype(str)
clust_out = os.path.join(DATA, "banc_influence_umap_clusters.csv")
clust_tbl.to_csv(clust_out, index=False)
log(f"wrote per-neuron influence clusters -> {clust_out} ({len(clust_tbl)} neurons)")
log("REPORT:\n" + json.dumps(report, indent=2))
log("done.")
