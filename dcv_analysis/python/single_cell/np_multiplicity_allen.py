#!/usr/bin/env python3
"""How many neuropeptide precursor genes does a neuropeptidergic neuron express? (ASB 2026-11-22)

Supports the Figure 2 Results sentence "Transcriptomics suggests that most neuropeptidergic neurons probably express several
neuropeptides". Adult central brain, Allen et al. 2026, per-cell cache allen_percell_expr_brain.csv.gz (Kenyon cells excluded
by the cache). Genes: the project's neuropeptide precursor panel (data/reference/np_gene_panel.csv). A gene counts as expressed in a
cell at >= 2 reads, the paper's ambient-controlled bar (as np_any_ge2_adult_brain_frac; counts recovered from the log-normalised
value as expm1(x) * nUMI / 1e4). A neuron is neuropeptidergic here if >= 1 panel gene is expressed.

Reported for several arms, so the headline can be read against its sensitivity:
  main            >= 2 reads, all panel genes
  no_Nplp1        >= 2 reads, Nplp1 left out (the most widely detected precursor)
  depth_matched   >= 2 reads after thinning every cell to the cache's common depth (dsexpr_ columns; cells below it dropped)
  one_read        >= 1 read (ambient-dominated; upper bound only)
  depth_q1..q4    the main arm within quartiles of sequencing depth (nUMI), shallowest to deepest: detection is depth-limited
  rule            the main arm among cells passing the manuscript's neuropeptidergic rule (amon AND svr AND Cadps detected,
                  >= 1 read, from allen_percell_brain.csv.gz) with >= 1 precursor at >= 2 reads
  rule_one_read   the same rule cells, but entering on >= 1 precursor at >= 1 READ (the rule as the manuscript states it); the
                  numerator is unchanged (>= 2 different precursors at >= 2 reads). The two rule arms bracket the answer: the
                  entry bar for "has a neuropeptide transcript" moves the share from about half to nearly three in five.
The main arm also carries the share expected if precursor genes were detected independently of one another at a given depth
(each gene's detections permuted across cells within nUMI deciles; 20 permutations, seed 1).

    python3 python/single_cell/np_multiplicity_allen.py
Writes: data/derived/np_multiplicity/np_multiplicity_summary.csv   one row per arm
        data/derived/np_multiplicity/np_multiplicity_hist.csv      arm, n_genes (0..10+), neurons
        data/derived/np_multiplicity/np_multiplicity_by_gene.csv   main arm: per gene, neurons expressing it and the share with another
"""
import csv, os, sys
import numpy as np, pandas as pd

OUTD = os.path.join("data", "derived", "np_multiplicity")
roots = {r["key"]: r["path"] for r in csv.DictReader(open(os.path.join("data", "private", "paths.csv")))}
root = os.environ.get("DCV_ALLEN") or roots.get("allen_root") or roots.get("allen")
f = os.path.join(root, "allen_percell_expr_brain.csv.gz")
if not os.path.exists(f) or os.path.getsize(f) == 0: sys.exit(f"{f} missing or an online-only placeholder")
panel = set()
for r in csv.DictReader(open(os.path.join("data", "reference", "np_gene_panel.csv"))):
    for k in ("gene", "alt"):
        if (r.get(k) or "").strip(): panel.add(r[k].strip())
hdr = pd.read_csv(f, nrows=0).columns.tolist()
genes = sorted(g for g in panel if "expr_" + g in hdr)
if len(genes) < 40: sys.exit(f"only {len(genes)} panel genes in the cache")
d = pd.read_csv(f, usecols=["cell_id", "nUMI", "depth_matched"] + ["expr_" + g for g in genes] + ["dsexpr_" + g for g in genes if "dsexpr_" + g in hdr], low_memory=False)
n = len(d)
raw = np.rint(np.expm1(d[["expr_" + g for g in genes]].to_numpy(float)) * d.nUMI.to_numpy(float)[:, None] / 1e4)
# the cache is rounded to 4 dp, so recovery is exact only for small counts -- which is where the >= 2 bar is decided
dep = np.abs(np.expm1(d[["expr_" + g for g in genes]].to_numpy(float)) * d.nUMI.to_numpy(float)[:, None] / 1e4 - raw)
chk = dep[raw < 20].max()
if chk > 0.05: sys.exit(f"recovered counts below 20 are not integers (max departure {chk:.3f}): the expr_ scale is not log1p(CP10K)")
arms = {"main": (raw >= 2, genes), "one_read": (raw >= 1, genes)}
keep = [i for i, g in enumerate(genes) if g != "Nplp1"]
arms["no_Nplp1"] = (raw[:, keep] >= 2, [genes[i] for i in keep])
dsg = [g for g in genes if "dsexpr_" + g in hdr]
if dsg:
    dm = d.depth_matched.astype(str).str.upper().isin(["TRUE", "1", "T"]).to_numpy() if "depth_matched" in d else np.ones(n, bool)
    ds = np.expm1(d.loc[dm, ["dsexpr_" + g for g in dsg]].to_numpy(float))
    one = np.nanmin(ds[ds > 0])                      # one thinned read = 1e4 / target depth (allen_brain_peptides.R)
    dsc = np.rint(ds / one)
    if np.abs(ds / one - dsc)[dsc < 20].max() > 0.05: sys.exit("thinned counts do not recover as integers")
    print(f"depth-matched arm: {int(dm.sum()):,} of {n:,} cells, target depth {1e4 / one:.0f} UMI")
    arms["depth_matched"] = (dsc >= 2, dsg)
qd = pd.qcut(d.nUMI, 4, labels=False).to_numpy()
for i in range(4): arms[f"depth_q{i + 1}"] = (raw[qd == i] >= 2, genes)
fdet = os.path.join(root, "allen_percell_brain.csv.gz"); mach = ["det_amon", "det_svr", "det_Cadps"]
dd = pd.read_csv(fdet, usecols=["cell_id"] + mach, low_memory=False)
if not (dd.cell_id.to_numpy() == d.cell_id.to_numpy()).all(): sys.exit("the two Allen caches are not row-aligned")
_tf = lambda c: (c if c.dtype == bool else c.astype(str).str.strip().str.upper().isin(["TRUE", "1", "T"])).to_numpy()
rule = _tf(dd[mach[0]]) & _tf(dd[mach[1]]) & _tf(dd[mach[2]])
arms["rule"] = (raw[rule] >= 2, genes)
depth_med = {f"depth_q{i + 1}": float(d.nUMI[qd == i].median()) for i in range(4)}
# independence expectation for the main arm
rng = np.random.default_rng(1); dec = pd.qcut(d.nUMI, 10, labels=False).to_numpy(); M0 = raw >= 2; ex = []
for _ in range(20):
    Sh = np.zeros_like(M0)
    for q in range(10):
        idx = np.where(dec == q)[0]
        for j in range(M0.shape[1]): Sh[idx, j] = M0[rng.permutation(idx), j]
    ks = Sh.sum(1); ex.append((ks >= 2).sum() / (ks >= 1).sum())
S, Hh = [], []
for arm, (M, gl) in arms.items():
    k = M.sum(1); nn = len(k); pos = k >= 1
    S.append(dict(arm=arm, n_genes_panel=len(gl), n_neurons=nn, n_np=int(pos.sum()), frac_np=pos.mean(), n_multi=int((k >= 2).sum()),
                  frac_multi_of_np=(k >= 2).sum() / pos.sum(), frac_multi_of_all=(k >= 2).mean(), frac_three_of_np=(k >= 3).sum() / pos.sum(),
                  median_genes_in_np=float(np.median(k[pos])), mean_genes_in_np=float(k[pos].mean()),
                  median_numi=depth_med.get(arm, float(d.nUMI.median()) if arm in ("main", "one_read", "no_Nplp1") else np.nan),
                  frac_multi_expected_independent=float(np.mean(ex)) if arm == "main" else np.nan))
    kk = np.minimum(k, 10)
    for v in range(11): Hh.append(dict(arm=arm, n_genes=v, neurons=int((kk == v).sum())))
k2r = (raw[rule] >= 2).sum(1); ent = (raw[rule] >= 1).sum(1) >= 1
S.append(dict(arm="rule_one_read", n_genes_panel=len(genes), n_neurons=int(rule.sum()), n_np=int(ent.sum()), frac_np=ent.mean(), n_multi=int((k2r[ent] >= 2).sum()),
              frac_multi_of_np=(k2r[ent] >= 2).mean(), frac_multi_of_all=(k2r >= 2).mean(), frac_three_of_np=(k2r[ent] >= 3).mean(),
              median_genes_in_np=float(np.median(k2r[ent])), mean_genes_in_np=float(k2r[ent].mean()), median_numi=np.nan, frac_multi_expected_independent=np.nan))
pd.DataFrame(S).to_csv(os.path.join(OUTD, "np_multiplicity_summary.csv"), index=False)
pd.DataFrame(Hh).to_csv(os.path.join(OUTD, "np_multiplicity_hist.csv"), index=False)
M, gl = arms["main"]; k = M.sum(1)
bg = pd.DataFrame(dict(gene=gl, neurons=M.sum(0), frac_of_neurons=M.mean(0), frac_with_another=[(k[M[:, i]] >= 2).mean() if M[:, i].any() else np.nan for i in range(len(gl))]))
bg.sort_values("neurons", ascending=False).to_csv(os.path.join(OUTD, "np_multiplicity_by_gene.csv"), index=False)
print(pd.DataFrame(S).drop(columns=["frac_multi_of_all", "mean_genes_in_np"]).round(3).to_string(index=False)); print(bg.sort_values("neurons", ascending=False).head(6).round(3).to_string(index=False))
