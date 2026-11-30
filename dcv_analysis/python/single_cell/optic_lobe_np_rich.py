#!/usr/bin/env python3
"""Peptidergic prevalence in the OPTIC LOBE (Kurmangaliyev et al. 2020, GSE156455), under the
same rules and the same depth-matching recipe as the adult brain (R/analysis/
allen_brain_peptides.R) and the pupal nerve cord (R/analysis/np_rich_developmental_trajectory.R).

Supplies the optic-lobe row of "the % of neurons ... peptidergic according to the transcriptome".

Computed per cell, as the Allen script does it:
  * detection = at least one read of the gene (raw);
  * depth-matched detection = binomial thinning of every cell's counts to a common library
    size, target = the 10th percentile of nUMI (cells shallower than the target are excluded,
    never counted as negatives; seed fixed);
  * the same rules, by the same names, so numbers.R can select rows BY RULE:
      ">=k of 4 processing genes + Cadps"          (k = 1..4; processing = manuscript_rule tier)
      "manuscript rule: >=1 processing gene + Cadps + (dimm or CrebA)" and its two variants
      "broad peptidergic panel: amon & svr & Cadps" and "+ Pal1"
    each with frac_np_rich, frac_np_rich_ds, frac_also_any_peptide (>= 1 of the curated peptide
    genes among the cells the rule selects).
  * frac_np_rich_ds_allen also thins to Allen's target depth (1,071 UMI), so the value is
    like-for-like with the adult-brain atlas.

Cohort: class "N" (neurons) is the headline; glia (G), photoreceptors (R) and unannotated (C) get
their own rows. The atlas is pupal (24-96 h APF), so stage rows are given; numbers.R quotes "all".
Genes: exact-symbol matching only (case-folding turns Caps into caps); peptide list is
data/reference/np_gene_panel.csv, read at run time. Arc1/Arc2 are carried but are not peptides.

Inputs (GEO, public): GSE156455_{features,barcodes,metadata}_main.tsv.gz, GSE156455_matrix_main.mtx.gz
under <singlecell_root>/GSE156455_kurmangaliyev_2020_et_al/ (env DCV_SINGLECELL_ROOT or
data/private/paths.csv `singlecell_root`).
Outputs:
  data/derived/optic_lobe/kurmangaliyev_np_rich.csv                       (tracked, ~60 rows; numbers.R reads it)
  <root>/GSE156455_kurmangaliyev_2020_et_al/kurmangaliyev_percell_np.csv.gz   (per-cell cache, external)

  .venv-umap/bin/python python/single_cell/optic_lobe_np_rich.py
"""
from __future__ import annotations
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import csv
import collections
import gzip
import os
import sys
import time

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from single_cell.build_single_cell_np_tables import gene_panel, resolve_gene_symbols, singlecell_root  # noqa: E402

# Peptide panel: data/reference/np_gene_panel.csv (ASB, 2026-08-31), the `gene` column only. Do NOT
# union in the `alt` column: `symbol_of` below handles aliases, and a union creates duplicate,
# all-zero columns for the aliased genes.
with open("data/reference/np_gene_panel.csv") as _f:
    _np52 = list(csv.DictReader(_f))
PEPTIDE_GENES = sorted({r["gene"] for r in _np52})
MACHINERY = gene_panel("all")                 # dimm, CrebA, amon, Fur1, Fur2, 7B2, svr, Phm, Pal1, Pal2, Cadps, IA-2
# Carried for the heatmaps but kept OUT of PEPTIDE_GENES: Arc1/2 capsids look like DCVs but are
# not peptides (ASB, 2026-08-28); SIFaR backs the Doc's optic-lobe SIFaR claim.
EXTRA_GENES = ["Arc1", "Arc2", "SIFaR"]
# Monoamine markers (figure-S6 aminergic arm and amine-class calls). Must stay LAST in `wanted`:
# thin() draws them from a separate random stream so the other columns stay bit-identical.
# Case-sensitive: `Trh` (tryptophan hydroxylase) and `trh` (trachealess) are different genes.
AMINERGIC = ["Vmat", "Trh", "Tbh", "Tdc2", "ple", "Hdc", "Ddc", "SerT", "DAT"]
PROCESSING = gene_panel("manuscript_rule")    # amon, svr, Phm, Pal2
BROAD = gene_panel("core")                    # amon, svr, Cadps
DEPTH_MATCH_QUANTILE = 0.10
ALLEN_TARGET_DEPTH = 1071.0   # 10th percentile of nUMI in allen_percell_brain.csv.gz (288,018 cells)
SEED = 1
CHUNK = 20_000_000


def main() -> None:
    root = singlecell_root()
    d = os.path.join(root, "GSE156455_kurmangaliyev_2020_et_al")
    feats = os.path.join(d, "GSE156455_features_main.tsv.gz")
    bcs = os.path.join(d, "GSE156455_barcodes_main.tsv.gz")
    meta_f = os.path.join(d, "GSE156455_metadata_main.tsv.gz")
    mtx = os.path.join(d, "GSE156455_matrix_main.mtx.gz")
    for f in (feats, bcs, meta_f, mtx):
        if not os.path.exists(f):
            sys.exit(f"missing {f}; fetch GSE156455 from GEO into {d}")

    wanted = list(dict.fromkeys(MACHINERY + PEPTIDE_GENES + EXTRA_GENES + AMINERGIC))
    # The project gene-symbol rule (resolve_gene_symbols): exact, incl. an explicit alias table for
    # three peptides spelled differently across atlases, then a UNIQUE case-insensitive match (exact
    # first is what keeps Caps apart from caps). Keys use the panel's spelling.
    aliases = {"Burs": ["burs"], "CCAP": ["Ccap"], "Hug": ["hug"]}
    assert all(k in wanted for k in aliases), \
        "the alias keys must exist in `wanted`; if np_gene_panel.csv re-spells them, re-key here"
    symbols = []
    with gzip.open(feats, "rt") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            symbols.append(parts[1] if len(parts) > 1 else "")
    dup = sorted(x for x, n in collections.Counter(symbols).items() if x and n > 1)
    if dup:
        sys.exit(f"duplicate feature symbol(s) {dup} -- refusing to guess")
    resolved = resolve_gene_symbols(wanted, symbols, aliases=aliases,
                                    context="Kurmangaliyev GSE156455 features")
    row_of: dict[int, str] = {resolved.index[g] + 1: g for g in resolved}   # mtx rows are 1-indexed
    found = [g for g in wanted if g in resolved]
    gene_idx = {g: k for k, g in enumerate(found)}
    row_to_k = {r: gene_idx[g] for r, g in row_of.items()}
    # The aminergic genes must be the TRAILING columns (see thin()).
    n_orig = sum(1 for g in found if g not in AMINERGIC)
    assert all(g in AMINERGIC for g in found[n_orig:]), \
        "aminergic genes must be the trailing columns -- keep AMINERGIC last in `wanted`"

    barcodes = [l.strip() for l in gzip.open(bcs, "rt")]
    meta = pd.read_csv(meta_f, sep="\t", dtype=str).set_index("barcode")
    meta = meta.reindex(barcodes)
    n_cells = len(barcodes)

    with gzip.open(mtx, "rt") as fh:
        fh.readline()
        dims = fh.readline().split()
    n_rows, n_cols, nnz = (int(x) for x in dims)
    assert n_cols == n_cells, (n_cols, n_cells)
    print(f"matrix {n_rows} x {n_cols}, {nnz:,} nonzeros; streaming in {CHUNK:,}-row chunks", flush=True)

    n_umi = np.zeros(n_cells, dtype=np.int64)
    counts = np.zeros((n_cells, len(found)), dtype=np.int32)
    # dense lookup matrix row -> target gene index (or -1), faster than a dict per line
    lut = np.full(n_rows + 1, -1, dtype=np.int64)
    for r, k in row_to_k.items():
        lut[r] = k

    t0 = time.time()
    seen = 0
    reader = pd.read_csv(mtx, sep=" ", header=None, names=["r", "c", "v"], skiprows=2,
                         dtype={"r": np.int32, "c": np.int32, "v": np.int32},
                         chunksize=CHUNK, engine="c")
    for ch in reader:
        r = ch["r"].to_numpy(); c = ch["c"].to_numpy() - 1; v = ch["v"].to_numpy()
        n_umi += np.bincount(c, weights=v, minlength=n_cells).astype(np.int64)
        k = lut[r]
        m = k >= 0
        if m.any():
            np.add.at(counts, (c[m], k[m]), v[m])
        seen += len(ch)
        print(f"  {seen:,}/{nnz:,} ({100*seen/nnz:.0f}%), {time.time()-t0:.0f}s", flush=True)
    assert seen == nnz, (seen, nnz)

    # --- detection, raw and depth-matched (two targets) ---------------------------------
    rng = np.random.default_rng(SEED)
    # The aminergic columns get their OWN random stream, so adding them did not shift the draws
    # (and so the depth-matched fractions numbers.R quotes) for the original columns.
    rng_amin = np.random.default_rng(SEED + 1)
    det = counts > 0
    own_target = float(np.quantile(n_umi[n_umi > 0], DEPTH_MATCH_QUANTILE))

    def thin(target: float):
        """Binomially thin every cell to `target` UMI -> (detected after thinning, cell deep enough)."""
        deep = n_umi >= target
        p = np.where(deep, target / np.maximum(n_umi, 1), 0.0)
        th = np.concatenate([rng.binomial(counts[:, :n_orig], p[:, None]),
                             rng_amin.binomial(counts[:, n_orig:], p[:, None])], axis=1)
        ds = th > 0
        ds[~deep, :] = False
        return ds, deep

    ds_own, deep_own = thin(own_target)
    ds_allen, deep_allen = thin(ALLEN_TARGET_DEPTH)
    print(f"own target depth {own_target:.0f} UMI ({deep_own.mean():.1%} of cells deep enough); "
          f"Allen target {ALLEN_TARGET_DEPTH:.0f} ({deep_allen.mean():.1%})", flush=True)

    def g(name, arr):
        """Column of `arr` for gene `name`, or None if the atlas lacks it."""
        return arr[:, gene_idx[name]] if name in gene_idx else None

    peps = [p for p in PEPTIDE_GENES if p in gene_idx]
    proc = [p for p in PROCESSING if p in gene_idx]

    def rules(arr):
        """Dict rule-name -> boolean vector, on one detection matrix (raw or thinned)."""
        any_pep = np.any(np.stack([g(p, arr) for p in peps], 1), 1)
        n_proc = np.sum(np.stack([g(p, arr) for p in proc], 1), 1)
        cadps, dimm, creba = g("Cadps", arr), g("dimm", arr), g("CrebA", arr)
        out = {}
        for k in range(1, len(proc) + 1):
            out[f">={k} of {len(proc)} processing genes + Cadps"] = (n_proc >= k) & cadps
        out["manuscript rule: >=1 processing gene + Cadps + (dimm or CrebA)"] = (n_proc >= 1) & cadps & (dimm | creba)
        out["manuscript rule variant: identity = dimm only"] = (n_proc >= 1) & cadps & dimm
        out["manuscript rule variant: identity = CrebA only"] = (n_proc >= 1) & cadps & creba
        broad = np.all(np.stack([g(p, arr) for p in BROAD], 1), 1)
        out["broad peptidergic panel: amon & svr & Cadps"] = broad
        if "Pal1" in gene_idx:
            out["broad peptidergic panel + Pal1: amon & svr & Cadps & Pal1"] = broad & g("Pal1", arr)
        return out, any_pep

    R_raw, any_raw = rules(det)
    R_own, _ = rules(ds_own)
    R_allen, _ = rules(ds_allen)

    cls = meta["class"].to_numpy()
    stage = meta["time"].to_numpy()
    rows = []
    cohorts = [("neurons (class N)", cls == "N"),
               ("neurons + photoreceptors (N, R)", np.isin(cls, ["N", "R"])),
               ("glia (class G)", cls == "G"),
               ("photoreceptors (class R)", cls == "R"),
               ("unannotated (class C)", cls == "C"),
               ("all cells", np.ones(n_cells, bool))]
    stages = [("all", np.ones(n_cells, bool))] + [(s, stage == s) for s in sorted(set(stage))]
    for cname, cm in cohorts:
        for sname, sm in stages:
            if cname != "neurons (class N)" and sname != "all":
                continue
            sel = cm & sm
            if sel.sum() == 0:
                continue
            for rule in R_raw:
                r_raw = R_raw[rule][sel]
                own = sel & deep_own; al = sel & deep_allen
                rows.append({
                    "region": "optic lobe", "atlas": "Kurmangaliyev et al. 2020 (GSE156455)",
                    "cohort": cname, "stage": sname, "rule": rule,
                    "n_cells": int(sel.sum()), "n_cells_ds": int(own.sum()), "n_cells_ds_allen": int(al.sum()),
                    "med_nUMI": float(np.median(n_umi[sel])), "target_depth": own_target,
                    "target_depth_allen": ALLEN_TARGET_DEPTH,
                    "frac_np_rich": float(r_raw.mean()),
                    "frac_np_rich_ds": float(R_own[rule][own].mean()) if own.any() else np.nan,
                    "frac_np_rich_ds_allen": float(R_allen[rule][al].mean()) if al.any() else np.nan,
                    "frac_also_any_peptide": float(any_raw[sel][r_raw].mean()) if r_raw.any() else np.nan,
                    "n_peptide_genes": len(peps), "n_processing_genes": len(proc),
                })
    out = os.path.join(REPO, "data", "derived", "optic_lobe", "kurmangaliyev_np_rich.csv")
    pd.DataFrame(rows).to_csv(out, index=False, float_format="%.6g")
    print("wrote", out, f"({len(rows)} rows)", flush=True)

    # Per-cell cache, beside the atlas. Columns:
    #   nUMI            the cell's own library size, unchanged
    #   depth_matched   ELIGIBILITY only: nUMI >= own_target (the atlas's 10th percentile);
    #                   `depth_matched_allen` is the same test against ALLEN_TARGET_DEPTH
    #   n_<gene>        raw counts; det_<gene> raw detection (n > 0)
    #   ds_<gene>       detection after thinning to own_target (False for cells not deep enough)
    # `depth_matched` pairs with `ds_`: filtering on it and reading n_/det_ is NOT depth-matched.
    pc = pd.DataFrame({"barcode": barcodes, "class": cls, "time": stage, "type": meta["type"].to_numpy(),
                       "nUMI": n_umi, "depth_matched": deep_own, "depth_matched_allen": deep_allen})
    for gname, k in gene_idx.items():
        pc[f"n_{gname}"] = counts[:, k]
        pc[f"det_{gname}"] = det[:, k]
        pc[f"ds_{gname}"] = ds_own[:, k]
    pc_out = os.path.join(d, "kurmangaliyev_percell_np.csv.gz")
    pc.to_csv(pc_out, index=False)
    print("wrote", pc_out, flush=True)

    # headline to the log, so the run record carries the answer
    h = [r for r in rows if r["cohort"] == "neurons (class N)" and r["stage"] == "all"]
    for r in h:
        print(f"  {r['rule']:<70s} raw {100*r['frac_np_rich']:5.1f}%  ds(own) {100*r['frac_np_rich_ds']:5.1f}%  "
              f"ds(allen) {100*r['frac_np_rich_ds_allen']:5.1f}%  pep+ {100*r['frac_also_any_peptide']:5.1f}%")


if __name__ == "__main__":
    main()
