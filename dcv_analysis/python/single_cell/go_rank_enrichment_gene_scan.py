#!/usr/bin/env python3
"""Figure S4e: GO rank enrichment of the nerve-cord hemilineage gene scan (supplement only, ASB 2026-10-20, 2026-11-19).

S4(e) ranks each scanned gene by its Spearman rho with median soma DCV density across hemilineages. Each GO term's
effect size is the AUC, P(member rho > non-member rho), over the scanned genes (the universe is the scanned genes,
never the genome: a genome universe would test which genes the cord expresses, not which track DCV).
The p value is a HEMILINEAGE-PERMUTATION p: density is shuffled across
the 32 hemilineages, every gene's rho is recomputed, and the term's AUC is recomputed on the shuffled rhos;
two-sided p = (1 + #{|AUC_null - 0.5| >= |AUC_obs - 0.5|}) / (N_PERM + 1), BH over all tested terms (10-500 members).
A gene-level Mann-Whitney U is NOT used: it treats 7,290 genes as independent although their rhos come from 32
hemilineages and co-expressed genes move together, so it gave q values down to 1e-26 for terms whose permutation
p is 0.07.
Annotations: FlyBase GAF (date-generated 2026-05-21), propagated up is_a and part_of of go-basic.obo
(data-version releases/2026-07-26), NOT-qualified rows dropped.
In:  data/derived/single_cell/hemilineage_dcv_gene_scan.csv (hemilineage_dcv_gene_scan.py; its rho is re-derived here and
     must agree), data/single_cell/cachero_hemilineage_pseudobulk.csv.gz, data/derived/dcv_appearance/banc_hemilineage_soma_dcv.csv,
     data/derived/single_cell/cachero_banc_hemilineage_metrics_join_pin.csv (the scan's inputs);
     data/reference/go/fb.gaf.gz, go-basic.obo (fetch recipe in data/reference/go/README)
Out: data/derived/single_cell/hemilineage_gene_scan_go_rank.csv, ..._go_rank_stats.txt
"""
import gzip, os, sys, datetime
import numpy as np, pandas as pd
from scipy import sparse
from scipy.stats import rankdata

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SCAN = os.path.join(REPO, "data/derived/single_cell/hemilineage_dcv_gene_scan.csv")
GAF = os.path.join(REPO, "data/reference/go/fb.gaf.gz")
OBO = os.path.join(REPO, "data/reference/go/go-basic.obo")
OUT = os.path.join(REPO, "data/derived/single_cell/hemilineage_gene_scan_go_rank.csv")
STATS = os.path.join(REPO, "data/derived/single_cell/hemilineage_gene_scan_go_rank_stats.txt")
PSEUDO = os.path.join(REPO, "data/single_cell/cachero_hemilineage_pseudobulk.csv.gz")
HEMI_DCV = os.path.join(REPO, "data/derived/dcv_appearance/banc_hemilineage_soma_dcv.csv")
JOIN = os.path.join(REPO, "data/derived/single_cell/cachero_banc_hemilineage_metrics_join_pin.csv")
METRIC, MIN_N, MAX_N = "rho_dcv_density", 10, 500
N_PERM, SEED = 10000, 20261119

for p in (SCAN, GAF, OBO, PSEUDO, HEMI_DCV, JOIN):
    if not os.path.exists(p):
        sys.exit(f"go_rank_enrichment: {p} ABSENT -- see data/reference/go/README")

# ontology: names, namespaces, parents (is_a + part_of); a term is stored at the blank line ending its
# stanza, obsolete terms skipped
name, ns, par, cur = {}, {}, {}, None
for line in open(OBO):
    line = line.rstrip("\n")
    if line == "[Term]": cur = {"par": []}; continue
    if line.startswith("[") : cur = None; continue
    if cur is None: continue
    if line.startswith("id: GO:"): cur["id"] = line[4:]
    elif line.startswith("name: "): cur["name"] = line[6:]
    elif line.startswith("namespace: "): cur["ns"] = line[11:]
    elif line.startswith("is_a: GO:"): cur["par"].append(line[6:16])
    elif line.startswith("relationship: part_of GO:"): cur["par"].append(line[22:32])
    elif line.startswith("is_obsolete: true"): cur["obs"] = True
    if line == "" and "id" in cur and not cur.get("obs"):
        name[cur["id"]], ns[cur["id"]], par[cur["id"]] = cur.get("name"), cur.get("ns"), cur["par"]
anc_cache = {}
def ancestors(t):  # the term plus all its ancestors (true-path rule), memoised
    if t in anc_cache: return anc_cache[t]
    out = {t}
    for p in par.get(t, []): out |= ancestors(p)
    anc_cache[t] = out; return out
sys.setrecursionlimit(10000)

scan = pd.read_csv(SCAN).dropna(subset=[METRIC])
genes = set(scan.gene)
ann = {}
n_rows = n_not = 0
with gzip.open(GAF, "rt") as fh:
    for line in fh:
        if line.startswith("!"): continue
        f = line.split("\t")
        n_rows += 1
        if "NOT" in f[3].split("|"): n_not += 1; continue
        sym, go = f[2], f[4]
        if sym in genes and go in name:
            ann.setdefault(sym, set()).update(ancestors(go))
term_genes = {}
for g, ts in ann.items():
    for t in ts: term_genes.setdefault(t, set()).add(g)
rho = scan.set_index("gene")[METRIC]

# ---- the scan's per-hemilineage expression and density, so rho can be recomputed under permutation ----
# same cohort as hemilineage_dcv_gene_scan.py: join rows with dcv_med and n_mature, and a BANC count
join = pd.read_csv(JOIN, dtype={"hemilineage": str})
join = join[join.dcv_med.notna() & join.n_mature.notna()]
cnt = pd.read_csv(HEMI_DCV, dtype={"hemilineage": str}).dropna(subset=["banc_med_dcv"])
join = join[join.hemilineage.isin(cnt.hemilineage)]
hemis, dens = list(join.hemilineage), join.dcv_med.to_numpy(float)
pb = pd.read_csv(PSEUDO, dtype={"hemilineage": str})
X = pb[pb.gene.isin(rho.index) & pb.hemilineage.isin(hemis)].pivot(index="gene", columns="hemilineage",
                                                                       values="mean_cp10k")
X = X.reindex(index=rho.index, columns=hemis)
if X.isna().any().any():
    sys.exit(f"go_rank_enrichment: {int(X.isna().sum().sum())} missing gene x hemilineage cells in {PSEUDO}")
Rx = np.apply_along_axis(rankdata, 1, X.to_numpy(float))
Rx -= Rx.mean(1, keepdims=True); Rx /= np.linalg.norm(Rx, axis=1, keepdims=True)
def gene_rhos(y):  # Spearman rho of every gene with y (rank, centre, unit-normalise, dot)
    r = rankdata(y); r -= r.mean(); return Rx @ (r / np.linalg.norm(r))
rho_re = gene_rhos(dens)
max_diff = np.max(np.abs(rho_re - rho.to_numpy()))
if max_diff > 1e-3:
    sys.exit(f"go_rank_enrichment: recomputed rho differs from the scan's by up to {max_diff:.3g}; "
             "the inputs here are not the scan's")

# ---- terms, a sparse member matrix, AUC from rank sums ----
tested = [(t, gs) for t, gs in term_genes.items() if MIN_N <= len(gs) <= MAX_N]
gidx = {g: i for i, g in enumerate(rho.index)}
ri, ci = [], []
for k, (t, gs) in enumerate(tested):
    for g in gs: ri.append(k); ci.append(gidx[g])
M = sparse.csr_matrix((np.ones(len(ri)), (ri, ci)), shape=(len(tested), len(gidx)))
n1 = np.asarray(M.sum(1)).ravel(); n2 = len(gidx) - n1
def term_auc(v):
    return (M @ rankdata(v) - n1 * (n1 + 1) / 2) / (n1 * n2)
auc_obs = term_auc(rho.to_numpy())
rng = np.random.default_rng(SEED)
exceed = np.zeros(len(tested))
for i in range(N_PERM):
    exceed += np.abs(term_auc(gene_rhos(rng.permutation(dens))) - 0.5) >= np.abs(auc_obs - 0.5) - 1e-12
p_perm = (1 + exceed) / (N_PERM + 1)

rows = []
for k, (t, gs) in enumerate(tested):
    m = rho[rho.index.isin(gs)]
    rows.append(dict(go_id=t, term=name[t], namespace=ns[t], n_genes=len(gs), auc=auc_obs[k],
                     median_rho_members=np.median(m.values), p_perm=p_perm[k],
                     top_genes=";".join(m.sort_values(ascending=False).index[:8])))
res = pd.DataFrame(rows).sort_values(["p_perm", "auc"])
res["q_BH"] = np.minimum.accumulate((res.p_perm * len(res) / np.arange(1, len(res) + 1))[::-1])[::-1].clip(upper=1)
res.to_csv(OUT, index=False, float_format="%.4g")
sig = res[res.q_BH < 0.05]
ranked = res.sort_values("auc", ascending=False)
with open(STATS, "w") as fh:
    fh.write(f"Date: {datetime.date.today()}\nScript: python/single_cell/go_rank_enrichment_gene_scan.py\n")
    fh.write(f"Metric: {METRIC}; universe = {len(rho):,} scanned genes, {len(ann):,} with a GO annotation; "
             f"{len(hemis)} hemilineages (rho re-derived, max |diff| from the scan {max_diff:.1e})\n")
    fh.write(f"GAF rows {n_rows:,} ({n_not:,} NOT-qualified dropped); terms tested {len(res):,} ({MIN_N}-{MAX_N} genes)\n")
    fh.write(f"Null: density permuted across hemilineages, {N_PERM:,} draws (seed {SEED}); smallest attainable p "
             f"{1 / (N_PERM + 1):.1e}; smallest observed p {res.p_perm.min():.2g}\n")
    fh.write(f"Terms at BH q < 0.05: {len(sig)} ({(sig.auc > 0.5).sum()} at high rho, {(sig.auc < 0.5).sum()} at low rho)\n")
    fh.write(f"Terms at permutation p < 0.05 (uncorrected): {(res.p_perm < 0.05).sum()} "
             f"({((res.p_perm < 0.05) & (res.auc > 0.5)).sum()} high, {((res.p_perm < 0.05) & (res.auc < 0.5)).sum()} low)\n\n")
    for ns_ in ["biological_process", "molecular_function", "cellular_component"]:
        s_ = ranked[ranked.namespace == ns_]
        fh.write(f"## {ns_}: highest AUC (members' rho above the rest)\n")
        for r in s_.head(12).itertuples():
            fh.write(f"  {r.term} ({r.go_id}) n={r.n_genes} AUC={r.auc:.2f} p_perm={r.p_perm:.2g} q={r.q_BH:.2g} | {r.top_genes}\n")
        fh.write(f"## {ns_}: lowest AUC\n")
        for r in s_.tail(6).iloc[::-1].itertuples():
            fh.write(f"  {r.term} ({r.go_id}) n={r.n_genes} AUC={r.auc:.2f} p_perm={r.p_perm:.2g} q={r.q_BH:.2g}\n")
    fh.write("\n## named terms (S4e legend)\n")
    for t in ["GO:0007035", "GO:0006096", "GO:0160041", "GO:0030130", "GO:0000398"]:
        r = res[res.go_id == t]
        if len(r) == 0:
            fh.write(f"  {t} NOT TESTED\n"); continue
        r = r.iloc[0]
        fh.write(f"  {r.term} ({t}) n={r.n_genes} AUC={r.auc:.2f} p_perm={r.p_perm:.2g} q={r.q_BH:.2g}\n")
print(open(STATS).read())
