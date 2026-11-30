#!/usr/bin/env python3
"""Per-cell peptide score, the figure-2(a) processing trio, and dimm, keyed by BIRTH TIME.

Asks whether primary neurons are more peptidergic. BANC cannot test this (its primary/secondary
labels are confounded with brain vs VNC); the Cachero VNC atlas has a per-cell `birthtime`.
Mature cells only; peptides as log1p cp10k.

  <venv>/python python/single_cell/cachero_birthtime_scores.py
Writes: <cachero_root>/cachero_percell_birthtime.csv.gz
        data/derived/single_cell/cachero_birthtime_nplp1_thinning.csv (primary vs secondary, per stage, per seed)

Nplp1 detection is compared at a COMMON DEPTH. Primary cells are sequenced deeper than secondary cells
within the same hemilineage and stage, so a detection rate at native depth partly reads depth. The
table therefore carries nplp1_detected_2817: binomial thinning to 2,817 UMI, the paper's common depth,
with cells below it excluded (three_region_rule_calibration.thin). The drawn seed is THIN_SEED, the
seed that function's caller uses. Seeds 1-100 are all reported, so the drawn seed cannot be selected.
"""
import h5py, numpy as np, pandas as pd, re
from scipy.stats import wilcoxon
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "python"))
from single_cell.build_single_cell_np_tables import resolve_gene_symbols  # noqa: E402  (the project gene-symbol rule)

# Resolve the external Cachero atlas root exactly as R's dcv_ext("cachero_et_al_2026") does
# (DCV_CACHERO env var, then data/private/paths.csv, then data/single_cell/cachero_et_al_2026), so input and
# output live where the consumers read.
def _cachero(fname=""):
    import csv as _csv
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    repo = os.path.dirname(here)
    p = os.path.join(repo, "data", "private", "paths.csv")
    roots = {}
    if os.path.exists(p):
        for r in _csv.DictReader(open(p)):
            roots[r["key"]] = r["path"]
    root = (os.environ.get("DCV_CACHERO") or roots.get("cachero_root") or roots.get("cachero")
            or os.path.join(repo, "data", "single_cell", "cachero_et_al_2026"))
    return os.path.join(root, fname) if fname else root


LOOM = _cachero("VNC.neurons.loom")
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
THIN_DEPTH = 2817      # the paper's common depth (python/single_cell/three_region_rule_calibration.py)
THIN_SEED = 1          # the seed three_region_rule_calibration.py thins with; chosen for that reason, not by its P
SWEEP_SEEDS = range(1, 101)
MIN_CELLS = 20         # per hemilineage x birth class, as the panel and numbers.R require
# The figure-2(a) rule (python/single_cell/three_region_rule_calibration.py), carried per cell (ASB, 2026-09-21):
# amon (PC2 convertase), Pal2 (amidating enzyme), 7B2 (PC2 chaperone).
#   trio_geo  geometric mean of the three cp10k values; zero if any is undetected. No log1p
#             smoothing, so a cell missing one step keeps a score of zero.
#   trio_n    how many of the three are detected (0-3); the adopted cell-level call is trio_n >= 2.
TRIO = ("amon", "Pal2", "7B2")

PEPS = ["Nplp1", "Arc1", "FMRFa", "ITP", "Lk", "sNPF", "AstA", "AstC", "Mip", "Proc", "Crz", "Dh31",
        "Dh44", "CCHa1", "NPF", "Pdf", "Tk", "Ms", "Eh", "Ccap", "Capa", "burs", "CNMa", "Dsk", "hug",
        "Ilp5", "SIFa", "Trissin"]

f = h5py.File(LOOM, "r"); ca = f["col_attrs"]
dec = lambda k: np.array([x.decode() if isinstance(x, bytes) else str(x) for x in ca[k][:]])
g = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in f["row_attrs"]["Gene"][:]])
matur = dec("maturation")
mask = np.array([bool(re.search("mature", m, re.I)) and not re.search("immature", m, re.I) for m in matur])
lib = np.asarray(ca["nUMI"][:], float)[mask]
# The project gene-symbol rule (exact, then a unique case-insensitive match; ASB 2026-11-04). Until
# then this matched exactly and silently lost Ccap, burs and hug, which this atlas spells CCAP, Burs
# and Hug, so pep_sum summed 25 of the 28 peptides.
res = resolve_gene_symbols(PEPS + ["dimm", "Nplp1"] + list(TRIO), g, context="Cachero VNC loom")
for need in ("dimm", "Nplp1") + TRIO:
    if need not in res:
        raise SystemExit(f"{need} did not resolve in the loom -- refusing to write a partial table")
rows, used = [], []
for p in PEPS:
    if p in res:
        rows.append(np.log1p(f["matrix"][res.index[p], :][mask] / lib * 1e4)); used.append(p)
M = np.vstack(rows)
di = [res.index["dimm"]]
# cp10k (NOT log1p) for the trio, because the geometric mean is defined on the raw rate.
trio_cp = np.vstack([f["matrix"][res.index[t], :][mask] / lib * 1e4 for t in TRIO])
with np.errstate(divide="ignore", invalid="ignore"):
    trio_geo = np.exp(np.mean(np.log(np.maximum(trio_cp, 0.0)), axis=0))
trio_geo[~np.isfinite(trio_geo)] = 0.0
trio_n = (trio_cp > 0).sum(axis=0)
nplp1_umi = np.rint(f["matrix"][res.index["Nplp1"], :][mask]).astype(np.int64)
nplp1_cp = nplp1_umi / lib * 1e4
d = pd.DataFrame({
    "hemilineage": dec("hemilineage")[mask], "birthtime": dec("birthtime")[mask],
    "Stage": dec("Stage")[mask], "nUMI": lib,
    "pep_sum": M.sum(axis=0), "pep_max": M.max(axis=0), "n_pep": (M > 0).sum(axis=0),
    "dimm": np.log1p(f["matrix"][int(di[0]), :][mask] / lib * 1e4),
    "trio_geo": trio_geo, "trio_n": trio_n,
    # Nplp1 detection is the paper's regional NP rule: >= 1 UMI in the cell.
    "nplp1_cp10k": nplp1_cp, "nplp1_detected": (nplp1_cp > 0).astype(int), "nplp1_umi": nplp1_umi,
})
d = d[~d.hemilineage.isin(["NA", "nan", "", "Unclassified"])].reset_index(drop=True)


def thin_detected(frame, seed):
    """Nplp1 detected after binomial thinning to THIN_DEPTH; NaN for cells below that depth."""
    keep = frame.nUMI.values >= THIN_DEPTH
    p = np.where(keep, THIN_DEPTH / np.maximum(frame.nUMI.values, 1), 0.0)
    thinned = np.random.default_rng(seed).binomial(frame.nplp1_umi.values, p)
    return np.where(keep, (thinned > 0).astype(float), np.nan)


def paired_row(frame, col):
    """Signed-rank test of primary vs secondary across hemilineages, with R's wilcox.test settings
    (continuity correction; exact only when n < 50 and there are no ties or zeros)."""
    x = frame[frame.birthtime.isin(["primary", "secondary"]) & frame[col].notna()]
    g = x.groupby(["hemilineage", "birthtime"])[col].agg(["mean", "count"]).reset_index()
    g = g[g["count"] >= MIN_CELLS].pivot(index="hemilineage", columns="birthtime", values="mean").dropna()
    row = {"n_hemilineages": len(g), "median_primary": np.nan, "median_secondary": np.nan,
           "share_primary_higher": np.nan, "p": np.nan,
           "pooled_primary": x.loc[x.birthtime == "primary", col].mean(),
           "pooled_secondary": x.loc[x.birthtime == "secondary", col].mean()}
    if len(g) >= 5:
        diff = (g.primary - g.secondary).values
        nz = diff[diff != 0]
        exact = len(nz) < 50 and len(nz) == len(diff) and len(np.unique(np.abs(nz))) == len(nz)
        p = wilcoxon(diff, method="exact" if exact else "approx", correction=not exact).pvalue
        row.update(median_primary=g.primary.median(), median_secondary=g.secondary.median(),
                   share_primary_higher=(diff > 0).mean(), p=p)
    return row


d["nplp1_detected_2817"] = thin_detected(d, THIN_SEED)
sweep = []
scopes = [("all stages", d.index.values)] + [(s, d.index[d.Stage == s].values) for s in sorted(d.Stage.unique())]
for scope, idx in scopes:
    sweep.append({"scope": scope, "depth": "native", "seed": np.nan, **paired_row(d.loc[idx], "nplp1_detected")})
for seed in SWEEP_SEEDS:
    d["_thin"] = thin_detected(d, seed)
    for scope, idx in scopes:
        sweep.append({"scope": scope, "depth": str(THIN_DEPTH), "seed": seed, **paired_row(d.loc[idx], "_thin")})
d = d.drop(columns="_thin")
sweep = pd.DataFrame(sweep)
out_sweep = os.path.join(REPO, "data", "derived", "single_cell", "cachero_birthtime_nplp1_thinning.csv")
sweep.to_csv(out_sweep, index=False, float_format="%.6g", lineterminator="\n")
t = sweep[sweep.depth == str(THIN_DEPTH)]
print(sweep[sweep.depth == "native"].round(4).to_string())
print(t[t.seed == THIN_SEED].round(4).to_string())
print(t.groupby("scope").p.describe(percentiles=[0.5]).round(4).to_string())
d.to_csv(_cachero("cachero_percell_birthtime.csv.gz"), index=False)
print(f"peptides used: {len(used)}/{len(PEPS)}; wrote {len(d)} mature cells")
print(d.groupby("birthtime").agg(n=("pep_sum","size"), med_pep=("pep_sum","median"),
      mean_pep=("pep_sum","mean"), mean_dimm=("dimm","mean"),
      med_trio=("trio_geo","median"), frac_rule=("trio_n", lambda x: (x >= 2).mean())
      ).round(4).to_string())
