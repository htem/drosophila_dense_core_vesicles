#!/usr/bin/env python3
"""Figure 2(a): per-region detection rates for every candidate transcriptomic rule.

Rules (ASB, 2026-09-28): fate (dimm, CrebA), cargo (any neuropeptide, Nplp1), processing (amon, svr, Phm,
Pal1, Pal2, 7B2), vesicle (IA-2), release (Cadps). Every rate is computed here, from each region's own
per-cell cache, thinned to one DEPTH_TARGET (2,817 UMI), with cell count and source file recorded per row,
so the rules are one statistic at one depth.
Optic lobe: Kurmangaliyev per-cell counts, latest pupal stage. Central brain: Allen, counts recovered from
log1p(cp10k). Nerve cord: Cachero; no single cache holds every rule, so Nplp1 comes from
cord_percell_scored_genes (a DIFFERENT cell set, not joinable per cell; declared in `source`/`n_cells`/
`note`) and any-neuropeptide from cachero_percell_peptides.csv.gz (latest stage, mature cells). Where both
cord caches can compute a rate (amon) they agree, so the caveat is about provenance, not the numbers.

Usage:  python3 python/dcv_appearance/rule_candidate_rates.py      (from the repo root)
Writes: data/derived/single_cell/rule_candidate_rates.csv
"""
import csv
import gzip
import os
import sys

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(REPO, "data/derived", "single_cell/rule_candidate_rates.csv")
DEPTH_TARGET = 2817          # the paper's common depth; see three_region_rule_calibration.py
SEED = 11

PATHS = {r["key"]: r["path"] for r in csv.DictReader(
    open(os.path.join(REPO, "data", "private", "paths.csv")))}

# Any-neuropeptide uses ONE gene set in all three arms: the genes tagged family == "neuropeptide" in
# np_celltype_expr_fold.csv (machinery and fate genes excluded). Each arm aborts at runtime if a panel
# gene is missing, rather than quietly dropping it.
_fold = list(csv.DictReader(open("data/single_cell/np_celltype_expr_fold.csv")))
PANEL = sorted({r["gene"] for r in _fold if r.get("family") == "neuropeptide"})
if len(PANEL) < 40:
    sys.exit(f"only {len(PANEL)} neuropeptide genes in np_celltype_expr_fold.csv -- refusing to "
             f"build an any-neuropeptide row on a truncated panel")
print(f"canonical neuropeptide panel: {len(PANEL)} genes")

# The single-gene rules, in ONE list so the three arms cannot diverge.
# svr and Phm added (ASB, 2026-09-28): with amon they complete proPDF maturation (Lee et al. 2023,
# PMID 37364299: Amon makes the dibasic cut, SVR trims the basic residues, PHM amidates), so the panel
# reports whether a cell can FINISH processing a precursor, not just start.
# Cadps, IA-2 and Pal1 are the only genes in all three caches that are neither a peptide nor already scored;
# each covers another pathway stage: IA-2 (a dense-core granule membrane protein: vesicle presence, the
# quantity closest to the EM bar), Cadps (DCV priming and regulated exocytosis: release), Pal1 (the lyase
# partnering Phm; fly amidation needs Phm AND Pal1/Pal2).
# The panel reads as the pathway in order: fate (dimm, CrebA) -> cargo (any neuropeptide, Nplp1) ->
# processing (amon, svr, Phm, Pal1, Pal2, 7B2) -> vesicle (IA-2) -> release (Cadps).
RULE_GENES = ["dimm", "CrebA", "amon", "svr", "Phm", "Pal1", "Pal2", "7B2",
              "IA-2", "Cadps", "Nplp1"]

rng = np.random.default_rng(SEED)


def thin(counts, totals, target):
    """Binomial down-sample to `target` UMI. Cells too shallow are EXCLUDED, never zeroed:
    a thinned call on a cell that cannot be thinned does not exist."""
    counts = np.asarray(counts, dtype=np.int64)
    totals = np.asarray(totals, dtype=np.float64)
    keep = totals >= target
    p = np.where(keep, target / np.maximum(totals, 1.0), 0.0)
    return rng.binomial(counts, p), keep


def counts_from_log1p_cp10k(vals, numi):
    """Recover integer counts from log1p(counts-per-10k). Exact up to rounding, and the only
    reason any of these arms can be put on a common depth at all: the caches store a normalised
    value, but normalisation is invertible given nUMI."""
    return np.rint(np.expm1(np.asarray(vals, dtype=float)) * np.asarray(numi, dtype=float) / 1e4)


rows = []


def emit(region, rule, kind, hits, keep, source, depth_umi, note=""):
    """Append one output row. `depth_umi` is REQUIRED (no default): each caller states the depth its numbers
    are at, so a row at the wrong depth cannot pass as thinned, and the panel refuses rows that disagree."""
    n = int(keep.sum())
    rows.append(dict(
        region=region, rule=rule, kind=kind,
        pct=round(100.0 * float(hits[keep].mean()), 4) if n else np.nan,
        n_cells_depth_matched=n, depth_umi=int(depth_umi), source=source, note=note))


# ---- optic lobe (Kurmangaliyev): one cache carries every quantity as a raw count -------------
KP = os.path.join(PATHS["singlecell_root"], "GSE156455_kurmangaliyev_2020_et_al",
                  "kurmangaliyev_percell_np.csv.gz")
with gzip.open(KP, "rt") as fh:
    hdr = next(csv.reader(fh))
n_cols = [c for c in hdr if c.startswith("n_")]
# PUPAL, and the LATEST stage only. Optic dimm falls 15-fold from 24 h to 96 h,
# so pooling stages would flatter every fate-factor row. An adult optic atlas would replace this.
use = ["nUMI", "time", "class"] + n_cols
O = pd.read_csv(KP, usecols=[c for c in use if c in hdr])
O = O[(O["class"].astype(str) == "N") & (O["time"].astype(str) == "96h")]
pep_n = ["n_" + g for g in PANEL if "n_" + g in n_cols]
if len(pep_n) != len(PANEL):
    sys.exit(f"optic: only {len(pep_n)} of {len(PANEL)} panel peptides present -- the any-NP row "
             f"would not be the same quantity as the other arms. Missing: "
             f"{[g for g in PANEL if 'n_' + g not in n_cols]}")
print(f"optic: {len(O):,} 96h neurons | {len(pep_n)} neuropeptide count columns")
o_keep = None
o_any = np.zeros(len(O), dtype=bool)
for g in RULE_GENES:
    col = "n_" + g
    if col not in O.columns:
        print(f"  optic: {col} ABSENT -- row omitted, not drawn as zero", file=sys.stderr)
        continue
    t, k = thin(O[col].values, O["nUMI"].values, DEPTH_TARGET)
    o_keep = k
    emit("optic lobe", g, "detected", t > 0, k, os.path.basename(KP), DEPTH_TARGET)
for c in pep_n:
    t, k = thin(O[c].values, O["nUMI"].values, DEPTH_TARGET)
    o_any |= (t > 0)
    o_keep = k
emit("optic lobe", "any neuropeptide", f"any of {len(pep_n)} detected", o_any, o_keep,
     os.path.basename(KP), DEPTH_TARGET)

# ---- central brain (Allen): counts recovered from log1p(cp10k) -------------------------------
AE = os.path.join(PATHS["allen_root"], "allen_percell_expr_brain.csv.gz")
AP = os.path.join(PATHS["allen_root"], "allen_percell_brain.csv.gz")
meta = pd.read_csv(AP, usecols=["cell_id", "tissue", "nUMI"])
cb = set(meta.loc[meta.tissue == "central_brain", "cell_id"])
with gzip.open(AE, "rt") as fh:
    ehdr = next(csv.reader(fh))
e_cols = [c for c in ehdr if c.startswith("expr_")]
pep_e = ["expr_" + g for g in PANEL if "expr_" + g in e_cols]
if len(pep_e) != len(PANEL):
    sys.exit(f"brain: only {len(pep_e)} of {len(PANEL)} panel peptides present. Missing: "
             f"{[g for g in PANEL if 'expr_' + g not in e_cols]}")
need = ["cell_id", "nUMI"] + [c for c in e_cols
                              if c[5:] in set(RULE_GENES)
                              or c in pep_e]
E = pd.read_csv(AE, usecols=[c for c in need if c in ehdr])
E = E[E.cell_id.isin(cb)]
print(f"brain: {len(E):,} central-brain cells | {len(pep_e)} neuropeptide expr columns")
# expr_ is log1p(cp10k); counts are exactly recoverable as (exp(x)-1) * nUMI / 1e4
def counts_from_expr(col):
    return counts_from_log1p_cp10k(E[col].values, E["nUMI"].values)
b_keep = None
b_any = np.zeros(len(E), dtype=bool)
for g in RULE_GENES:
    col = "expr_" + g
    if col not in E.columns:
        print(f"  brain: {col} ABSENT -- row omitted", file=sys.stderr)
        continue
    t, k = thin(counts_from_expr(col), E["nUMI"].values, DEPTH_TARGET)
    b_keep = k
    emit("central brain", g, "detected", t > 0, k, os.path.basename(AE), DEPTH_TARGET,
         note="ALLEN, per ASB 2026-09-25: the central-brain bar should be a high-coverage central-brain atlas, not a subset of Elkahlah GSE298900")
for c in [c for c in pep_e if c in E.columns]:
    t, k = thin(counts_from_expr(c), E["nUMI"].values, DEPTH_TARGET)
    b_any |= (t > 0)
    b_keep = k
emit("central brain", "any neuropeptide", f"any of {len(pep_e)} detected", b_any, b_keep,
     os.path.basename(AE), DEPTH_TARGET)

# ---- nerve cord (Cachero): five rules plus any-NP here, Nplp1 from the second cache ----------
CS = os.path.join(PATHS["cachero_root"], "cachero_percell_scores.csv.gz")
C = pd.read_csv(CS)
# Neither form in this cache is at 2,817 UMI (bare columns are log1p(cp10k) at native depth, `_ds` columns
# are the cache's own 6,546 UMI), so counts are recovered and re-thinned here; as-is, depth alone would
# raise the cord bars.
print(f"cord: {len(C):,} cells | native median nUMI {C.nUMI.median():,.0f}; "
      f"cache's own _ds target 6,546 -- BOTH re-thinned to {DEPTH_TARGET} here")
for g in [g for g in RULE_GENES if g != "Nplp1"]:  # Nplp1 comes from the other cache below
    if g not in C.columns:
        print(f"  cord: {g} ABSENT -- row omitted", file=sys.stderr)
        continue
    t, k = thin(counts_from_log1p_cp10k(C[g].values, C.nUMI.values), C.nUMI.values, DEPTH_TARGET)
    emit("nerve cord", g, "detected", t > 0, k, os.path.basename(CS), DEPTH_TARGET,
         note="recovered from log1p(cp10k) and thinned here; the cache's own _ds is 6,546 UMI")
# The cachero_percell_scores aggregate any-NP cannot be re-thinned, so it is NOT used (see the loom block).
print("  cord: any-neuropeptide OMITTED -- aggregate-only in this cache, cannot reach "
      f"{DEPTH_TARGET} UMI", file=sys.stderr)
# Nplp1: from the OTHER cord cache, a different cell set (declared in `note`).
CG = pd.read_csv(os.path.join(REPO, "data", "single_cell", "cord_percell_scored_genes.csv.gz"),
                 usecols=["nUMI", "Nplp1"])
t, k = thin(np.rint(CG.Nplp1.values * CG.nUMI.values / 1e4), CG.nUMI.values, DEPTH_TARGET)
emit("nerve cord", "Nplp1", "detected", t > 0, k, "cord_percell_scored_genes.csv.gz",
     DEPTH_TARGET,
     note=f"DIFFERENT CELL SET from the other cord rows ({len(CG):,} vs {len(C):,} rows); "
          f"the two caches cannot be joined per cell")

# ---- nerve cord: ANY NEUROPEPTIDE, from the loom ------------------------------------------
# cachero_percell_scores holds only non-integer peptide aggregates that cannot be re-thinned to 2,817 UMI,
# so python/single_cell/cachero_percell_peptides.py streams RAW per-peptide counts from the VNC loom and this block
# thins them exactly as the other arms are.
CP = "data/single_cell/cachero_percell_peptides.csv.gz"
if not os.path.exists(CP):
    print(f"  nerve cord: {CP} absent -- any-neuropeptide row OMITTED rather than approximated "
          f"from the cache's aggregates, which sit at the wrong depth. Run "
          f"python/single_cell/cachero_percell_peptides.py.", file=sys.stderr)
else:
    # Latest stage only, matching the optic arm: the cord rate rises with pupal stage, so pooling mixes in
    # cells that have not yet switched their peptides on. The other cord rows stay stage-pooled (their
    # cache has no Stage column), which slightly understates their mature rate.
    want = ["pep_" + g for g in PANEL]
    CPD = pd.read_csv(CP, usecols=["cell", "Stage", "nUMI"] + want)
    _st = CPD["Stage"].astype(str)
    LATEST = "48"
    if LATEST not in set(_st):
        sys.exit(f"cord: stage {LATEST!r} absent from {CP} (stages present: {sorted(set(_st))}) -- "
                 f"refusing to fall back to pooling, which an audit already caught once.")
    CPD = CPD[_st == LATEST].reset_index(drop=True)
    # mature neurons only, matching the other cord rows and the paper's "mature cells"
    MATF = "data/single_cell/cachero_maturation.csv.gz"
    if os.path.exists(MATF):
        mm = pd.read_csv(MATF).set_index("cell")["maturation"]
        n0 = len(CPD)
        CPD = CPD[CPD["cell"].map(mm).fillna("mature") == "mature"].reset_index(drop=True)
        print(f"cord any-NP: {len(CPD):,} MATURE of {n0:,} at stage {LATEST}h")
    else:
        print(f"  WARNING: {MATF} absent -- cord any-NP row includes precursors, unlike the "
              f"other cord rows. NO SCRIPT REGENERATES IT (checked 2026-09-29, grepped the "
              f"whole tree): it is the Cachero loom's `maturation` col_attr, 302,765 rows of "
              f"(cell, maturation), extracted by hand. This line used to name "
              f"python/single_cell/cachero_percell_peptides.py, which writes a DIFFERENT file and would "
              f"not have regenerated this one. See data/PROVENANCE.tsv.",
              file=sys.stderr)
    print(f"cord any-NP: {len(CPD):,} cells at stage {LATEST}h (latest), of "
          f"{len(_st):,} pooled -- pooling would read 6.6 points lower")
    c_any = np.zeros(len(CPD), dtype=bool)
    c_keep = None
    for c in want:
        t, k = thin(CPD[c].values, CPD["nUMI"].values, DEPTH_TARGET)
        c_any |= (t > 0)
        c_keep = k
    emit("nerve cord", "any neuropeptide", f"any of {len(want)} detected", c_any, c_keep,
         os.path.basename(CP), DEPTH_TARGET,
         note=f"per-peptide counts streamed from VNC.neurons.loom, LATEST PUPAL STAGE (48h) "
              f"only as the optic arm is; pooling all four stages reads 53.37% vs 59.94%. The "
              f"other cord rows stay stage-pooled: their cache has no Stage column")

D = pd.DataFrame(rows)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
D.to_csv(OUT, index=False)
print(f"\nwrote {os.path.relpath(OUT, REPO)} ({len(D)} rows)")
print(D.pivot_table(index="rule", columns="region", values="pct").round(2).to_string())
