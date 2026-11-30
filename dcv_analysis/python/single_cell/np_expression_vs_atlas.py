#!/usr/bin/env python3
"""Per-cell-type peptide detection and whole-atlas fold change, for atlases sharing named cell types with FAFB.

Inputs to the single-cell supplement panels (c)-(f):
  * x axis = the paper's own rule: fraction of a type's cells with >= 1 read of >= 1 curated neuropeptide
    gene (PEPTIDE_GENES of np_rich_rule_prevalence.py, Arc1 excluded), from per-cell data.
  * fold = log2 fold change of the type's mean over the WHOLE-ATLAS mean (Seurat avg_log2FC:
    log2(mean(cp10k) + 1) type minus atlas). Every atlas is put on counts-per-10k first: the ORN and PN
    h5ads hold log2(CPM + 1), so cp10k = (2**X - 1) / 100. Measured on O2, 2026-11-04: sum(2**X - 1) is
    1e6 per cell in both, and in PN CPM * n_counts / 1e6 is an integer for every gene.
Atlases and their backgrounds (the denominator):
  ORN    GSE162121_ORN.h5ad (McLaughlin et al.): adult cells by `matched_decoded` glomerulus; background
         = all cells of the file.
  PN     GSE161228 (Xie et al. 2021): adult cells with one clean PN_type, >= 5 cells; background = all cells.
  CX     Allen et al. 2026 type-II object (cache from R/analysis/allen_typeII_percell.R); background = all
         central-brain neurons, KCs excluded (allen_percell_expr_brain.csv.gz); the type-II-wide mean is a
         second column.
  optic  Kurmangaliyev et al. 2020 per-cell cache; MB  Aso et al. 2019 bulk (see the arm functions).
  PI     Allen et al. 2026 central brain: four neurosecretory classes selected per cell by marker level
         (arm_pi); background = all central-brain neurons, as CX. Writes data/derived/single_cell/pi_nsc_allen_selection.csv.
The `added` family (data/derived/single_cell/expression_added_genes.csv) is measured wherever an atlas carries the gene; the
Allen arms read it from the companion caches of R/process/allen_added_genes_percell.R.
Detection is value > 0. Gene families in the fold table: neuropeptide, machinery
(np_gene_families.csv), discovered (np_gene_discovery_heldout.csv selected_top), aminergic, arc_capsid,
glycogen and mevalonate (data/reference/control_gene_sets.csv), census_other (written, not drawn).
Outputs (read by R/figures/panels_*):
  data/derived/single_cell/np_celltype_peptide_fraction.csv  one row per (arm, cell_type)
  data/single_cell/np_celltype_expr_fold.csv         one row per (arm, cell_type, gene)

  python3 python/single_cell/np_expression_vs_atlas.py                  (from the repo root; all five arms)
  python3 python/single_cell/np_expression_vs_atlas.py --arms ORN,PN    (re-reads those arms; every other arm's
      rows in the existing tables are kept byte for byte, for an atlas this machine does not hold)
"""
from __future__ import annotations
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import argparse
import csv
import os
import re
import sys

import h5py
import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from single_cell.build_single_cell_np_tables import (cfg_path, census_peptides, control_gene_sets,  # noqa: E402
                                         resolve_gene_symbols, singlecell_root)
from single_cell.np_rich_rule_prevalence import ALIASES, MACHINERY as RULE_MACHINERY, PEPTIDE_GENES, resolve  # noqa: E402

MIN_CELLS_PN = 5
# The aminergic markers. One tuple because gene_table() families the three not already carried and
# arm_mb() must keep all five out of its `mean_log_peptides` summary.
AMINERGIC = ("Vmat", "Trh", "Tbh", "Tdc2", "ple")
# The control-set families (data/reference/control_gene_sets.csv): written to the fold table, kept out of peptide summaries.
CONTROL_FAMILIES = tuple(dict.fromkeys(s for _, s, _ in control_gene_sets()))
OUT_FRAC = os.path.join(REPO, "data", "derived", "single_cell", "np_celltype_peptide_fraction.csv")
OUT_FOLD = os.path.join(REPO, "data", "single_cell", "np_celltype_expr_fold.csv")


ADDED_GENES = os.path.join(REPO, "data", "derived", "single_cell", "expression_added_genes.csv")


def added_genes():  # the genes figure S6 adds beyond the panel families, in file order
    return pd.read_csv(ADDED_GENES).gene.tolist()


def with_allen_added(df, cache_path):
    """Join the companion cache of added genes (R/process/allen_added_genes_percell.R) onto an Allen
    per-cell table by cell_id. Absent cache: WARN and return the table unchanged, so the added genes are
    absent from this arm (gray on the panel), never zero."""
    added = cache_path.replace(".csv.gz", "_added.csv.gz")
    if not os.path.exists(added) or os.path.getsize(added) == 0:
        print(f"  WARNING: {added} absent or an online-only placeholder -- the S6 added genes are NOT "
              f"measured in this arm (run Rscript R/process/allen_added_genes_percell.R)")
        return df
    a = pd.read_csv(added, low_memory=False)
    a = a[["cell_id"] + [c for c in a.columns if c.startswith("expr_") and c not in df.columns]]
    out = df.merge(a, on="cell_id", how="left")
    if out[a.columns[1:]].isna().all(axis=1).mean() > 0.01:
        sys.exit(f"with_allen_added: >1% of cells in {cache_path} have no row in {added}")
    return out


def families():  # gene -> family label from data/derived/dcv_appearance/np_gene_families.csv
    fam = pd.read_csv(os.path.join(REPO, "data", "derived", "dcv_appearance", "np_gene_families.csv"))
    disc = pd.read_csv(os.path.join(REPO, "data", "derived", "dcv_appearance", "np_gene_discovery_heldout.csv"))
    machinery = fam.gene[fam.family == "machinery"].tolist()
    discovered = disc.gene[disc.selected_top.astype(bool)].tolist()
    return machinery, discovered


def decode_obs(f, key):  # an obs column of an h5ad as strings (decoding categorical codes)
    o = f["obs"][key]
    if isinstance(o, h5py.Group) and "categories" in o:
        cats = [x.decode() if isinstance(x, bytes) else str(x) for x in o["categories"][:]]
        codes = o["codes"][:]
    else:
        cats = [x.decode() if isinstance(x, bytes) else str(x) for x in f["obs"]["__categories"][key][:]]
        codes = o[:]
    return np.array([cats[c] if c >= 0 else "nan" for c in codes])


def gene_table(symbols_available: set[str]):
    """(gene, family, atlas_symbol) for every gene any consumer wants, resolved per atlas under the
    project gene-symbol rule (resolve_gene_symbols: exact incl. aliases, then a unique
    case-insensitive match; ambiguous and absent genes are named in the log)."""
    machinery, discovered = families()
    avail = sorted(symbols_available)
    peps, used = resolve(symbols_available, PEPTIDE_GENES)
    rows = [(g, "neuropeptide", used.get(g, g)) for g in peps]

    def add(genes, family, context, aliases=None):
        have = {r[0] for r in rows}
        want = [g for g in dict.fromkeys(genes) if g not in have]
        if want:
            res = resolve_gene_symbols(want, avail, aliases=aliases, context=context)
            rows.extend((g, family, res[g]) for g in want if g in res)

    add(machinery, "machinery", "machinery")
    add(discovered, "discovered", "discovered genes")
    # dARC1/dARC2 (ASB, 2026-08-28): Gag capsid proteins released in extracellular vesicles that the
    # detector could mistake for DCVs, so a candidate false-positive source. They get their own family;
    # Arc1 is deliberately excluded from the curated peptides.
    add(("Arc1", "Arc2"), "arc_capsid", "Arc capsid genes")
    # Aminergic markers: Vmat plus Trh, Tbh, Tdc2, ple. Tbh and ple already sit in `discovered` and keep
    # that family (a gene has one family), so the R side selects the five BY NAME.
    add(AMINERGIC, "aminergic", "aminergic markers")
    # Control sets from data/reference/control_gene_sets.csv, each its own family (ASB 2026-11-24): `glycogen` (GlyS, GlyP,
    # Glycogenin; the Doc argues DCV detections are not glycogen granules) and `mevalonate` (Hmgs). Aliases carry the
    # older symbols an atlas may use (Glycogenin is Gyg in Cachero et al. 2026).
    for cset in dict.fromkeys(s for _, s, _ in control_gene_sets()):
        members = [(g, alt) for g, s, alt in control_gene_sets() if s == cset]
        add([g for g, _ in members], cset, f"{cset} control genes", aliases={g: alt for g, alt in members})
    # Genes figure S6 adds (ASB 2026-11-09): the S4e volcano labels plus Rab2, Sytbeta, unc-13, one block.
    # After the families above, so a gene already drawn keeps its family (Nplp1 stays a neuropeptide).
    add(added_genes(), "added", "S6 added genes")
    add(census_peptides(), "census_other", "census peptides")
    missing_pep = [g for g in PEPTIDE_GENES if g not in peps]
    return rows, missing_pep


def summarise(arm, atlas, types, type_of_cell, X, lin, gsyms, bg_masks, gene_rows, missing_pep,
              frac_out, fold_out, totals=None):
    """X: cells x genes, the atlas's own log-normalised values (detection is X > 0);
    lin: the same cells x genes as counts-per-10k; gsyms: the column symbols; type_of_cell:
    per-row type label or ''; bg_masks: dict of background name -> boolean mask over rows."""
    gi = {g: k for k, g in enumerate(gsyms)}
    pep_cols = [gi[sym] for g, fam, sym in gene_rows if fam == "neuropeptide"]
    mach3 = list(resolve_gene_symbols(RULE_MACHINERY, gsyms, context=f"{atlas} rule machinery").index.values())
    if len(mach3) < 3:
        print(f"  {arm}: rule machinery incomplete ({len(mach3)}/3) -- frac_rule written as NaN")
    det = X > 0
    # backgrounds: mean normalised expression and detection fraction per gene, per scope
    bg = {}
    for name, m in bg_masks.items():
        # the background gets the SAME two estimators as the type, so a pseudobulk fold change is
        # pseudobulk on both sides of the ratio
        pbg = (((lin[m] * totals[m][:, None]).sum(0) / totals[m].sum())
               if totals is not None else lin[m].mean(0))
        bg[name] = (lin[m].mean(0), det[m].mean(0), int(m.sum()), pbg)
    primary = next(iter(bg_masks))
    for t in types:
        m = type_of_cell == t
        n = int(m.sum())
        any_pep = det[m][:, pep_cols].any(1)
        rule = any_pep & det[m][:, mach3].all(1) if len(mach3) == 3 else np.full(n, np.nan)
        frac_out.append({
            "arm": arm, "atlas": atlas, "cell_type": t, "n_cells": n,
            "n_peptide_genes": len(pep_cols),
            "peptide_genes_missing": ";".join(missing_pep),
            "frac_any_peptide": float(any_pep.mean()),
            "frac_rule_amon_svr_cadps_peptide": float(np.nanmean(rule)) if len(mach3) == 3 else np.nan,
            "sum_frac_pos_peptides": float(det[m][:, pep_cols].mean(0).sum()),
            "mean_log_peptides": float(X[m][:, pep_cols].mean()),
        })
        mt = lin[m].mean(0); ft = det[m].mean(0)
        # PSEUDOBULK: pool the type's transcripts, then normalise once (weights cells by depth, what a
        # bulk experiment would measure). `mt` is the mean of per-cell cp10k (every cell equal). Both are
        # written so a panel states which it uses.
        pb = ((lin[m] * totals[m][:, None]).sum(0) / totals[m].sum()) if totals is not None else mt
        for g, fam, sym in gene_rows:
            k = gi[sym]
            row = {"arm": arm, "atlas": atlas, "cell_type": t, "gene": g, "family": fam,
                   "atlas_symbol": sym, "n_cells": n,
                   "mean_norm_type": float(mt[k]), "pseudobulk_type": float(pb[k]),
                   "frac_pos_type": float(ft[k]),
                   "background_scope": primary,
                   "mean_norm_atlas": float(bg[primary][0][k]),
                   "frac_pos_atlas": float(bg[primary][1][k]),
                   "n_cells_atlas": bg[primary][2],
                   "log2_fc": float(np.log2(mt[k] + 1) - np.log2(bg[primary][0][k] + 1)),
                   "log2_fc_pb": float(np.log2(pb[k] + 1) - np.log2(bg[primary][3][k] + 1))}
            for name, (mb, fb, nb, pbb) in bg.items():
                if name == primary:
                    continue
                row[f"mean_norm_{name}"] = float(mb[k]); row[f"n_cells_{name}"] = nb
                row[f"log2_fc_{name}"] = float(np.log2(mt[k] + 1) - np.log2(mb[k] + 1))
                row[f"log2_fc_pb_{name}"] = float(np.log2(pb[k] + 1) - np.log2(pbb[k] + 1))
            fold_out.append(row)
    print(f"  {arm}: {len(types)} types; backgrounds " +
          ", ".join(f"{k}={v[2]:,} cells" for k, v in bg.items()))


def h5ad_cp10k(f, genes, gene_rows):
    """The wanted columns of a dense log2(CPM + 1) h5ad X, plus the same columns on counts-per-10k.
    Stops if a cell's total is not near 1e6 CPM (genes filtered after normalization leave up to 1.5% short
    in PN), since then X is not on that scale. Returns the raw library
    size (`n_counts`) for pseudobulk when the atlas stores one (PN), and None when it does not (ORN):
    a type's pooled value then is the equal-cell mean."""
    cols = sorted({genes.index(sym) for _, _, sym in gene_rows})
    full = f["X"][:].astype(np.float64)            # dense, ~270 MB as float32: fine
    cpm_total = (2.0 ** full - 1).sum(1)
    if np.abs(cpm_total / 1e6 - 1).max() > 0.05:
        sys.exit(f"h5ad_cp10k: X is not log2(CPM + 1): per-cell totals span "
                 f"{cpm_total.min():.4g}-{cpm_total.max():.4g}, expected 1e6")
    X = f["X"][:, cols]                            # the atlas's own float32 values, for detection
    lin = (2.0 ** full[:, cols] - 1) / 100
    # `total` (per-cell library size) is returned for pseudobulk: sum counts, divide once by summed
    # depth; a mean of cp10k cannot be turned back into that.
    total = f["obs"]["n_counts"][:].astype(np.float64) if "n_counts" in f["obs"] else None
    print(f"  per-cell CPM total {cpm_total.min():.4g}-{cpm_total.max():.4g}; pooling " +
          ("by n_counts" if total is not None else "as an equal-cell mean (no raw library column)"))
    return X, lin, [genes[c] for c in cols], total


def arm_orn(frac_out, fold_out):  # olfactory receptor neurons: GSE162121 (McLaughlin et al.)
    p = os.path.join(singlecell_root(), "GSE162121_mclaughlin_2021_et_al", "GSE162121_ORN.h5ad")
    if not os.path.exists(p):
        sys.exit(f"ORN: missing {p}")
    f = h5py.File(p, "r")
    genes = [x.decode() if isinstance(x, bytes) else str(x) for x in f["var"]["_index"][:]]
    gene_rows, missing = gene_table(set(genes))
    stage = decode_obs(f, "stage"); glom = decode_obs(f, "matched_decoded")
    lab = np.array([re.sub(r"\*$", "", g) for g in glom])
    ok = (stage == "adult") & ~np.isin(lab, ["unmatched_or_unannotated", "nan"]) & \
         ~np.char.startswith(lab.astype(str), "MARS_")
    type_of = np.where(ok, lab, "")
    X, lin, gsyms, tot = h5ad_cp10k(f, genes, gene_rows)
    types = sorted(set(type_of[ok]))
    summarise("ORN", "GSE162121 (McLaughlin et al.)", types, type_of, X, lin, gsyms,
              {"atlas_all": np.ones(len(stage), bool), "atlas_adult": stage == "adult"},
              gene_rows, missing, frac_out, fold_out, totals=tot)


def arm_pn(frac_out, fold_out):  # projection neurons: GSE161228 (Xie et al. 2021)
    p = os.path.join(singlecell_root(), "GSE161228_xie_2021_et_al", "GSE161228_adata_all_panPN_annotated_final.h5ad")
    if not os.path.exists(p):
        sys.exit(f"PN: missing {p}")
    f = h5py.File(p, "r")
    genes = [x.decode() if isinstance(x, bytes) else str(x) for x in f["var"]["_index"][:]]
    gene_rows, missing = gene_table(set(genes))
    stage = decode_obs(f, "stage"); pn = decode_obs(f, "PN_type")
    bad = re.compile(r"^MARS_| or | and ")
    ok = (stage == "adult") & (pn != "nan") & np.array([not bad.search(t) for t in pn])
    type_of = np.where(ok, pn, "")
    counts = pd.Series(type_of[ok]).value_counts()
    types = sorted(counts.index[counts >= MIN_CELLS_PN])
    X, lin, gsyms, tot = h5ad_cp10k(f, genes, gene_rows)
    summarise("PN", "GSE161228 (Xie et al. 2021)", types, type_of, X, lin, gsyms,
              {"atlas_all": np.ones(len(stage), bool), "atlas_adult": stage == "adult"},
              gene_rows, missing, frac_out, fold_out, totals=tot)


def arm_cx(frac_out, fold_out):  # central complex: Allen et al. 2026 type-II cells vs all central-brain neurons
    root = cfg_path("allen_root")
    tp = os.path.join(root, "allen_typeII_percell_expr.csv.gz")
    bp = os.path.join(root, "allen_percell_expr_brain.csv.gz")
    for q in (tp, bp):
        if not os.path.exists(q):
            sys.exit(f"CX: missing {q} (R/analysis/allen_typeII_percell.R / allen_brain_peptides.R)")
    t2 = with_allen_added(pd.read_csv(tp, low_memory=False), tp)
    # per-cell library size, for the pseudobulk column
    n_umi_t2 = t2["nUMI"].to_numpy(np.float64) if "nUMI" in t2.columns else None
    tsyms = [c[5:] for c in t2.columns if c.startswith("expr_")]
    gene_rows, missing = gene_table(set(tsyms))
    # whole-atlas background: every central-brain neuron, only the expr_ columns we need
    need = ["expr_" + sym for _, _, sym in gene_rows]
    hdr = pd.read_csv(bp, nrows=0).columns.tolist()
    # nUMI too: without library sizes the background's pseudobulk is NaN and the whole CX block draws grey
    brain = pd.read_csv(bp, usecols=["cell_id"] + [c for c in need if c in hdr] +
                        (["nUMI"] if "nUMI" in hdr else []), low_memory=False)
    brain = with_allen_added(brain, bp).drop(columns="cell_id")
    have = [c for c in need if c in brain.columns]
    print(f"  CX: {len(have)} of {len(need)} genes have a whole-brain background column")
    n_umi_brain = (brain.pop("nUMI").to_numpy(np.float64) if "nUMI" in brain.columns
                   else np.full(len(brain), np.nan))
    ct = t2["cell_type"].fillna("").astype(str).to_numpy()
    # A trailing "*" is Allen's own uncertain-identity mark (EL*, PFGs* ...); such types are KEPT (ASB, 2026-08-28).
    ok = ~np.char.startswith(ct.astype(str), "unknown_") & (ct != "") & (ct != "Vmat/VAChT") & (ct != "nan")
    types = sorted(set(ct[ok]))
    type_of = np.where(ok, ct, "")
    X = t2[need].to_numpy(np.float32)
    gsyms = [c[5:] for c in need]
    # stack the brain atlas under the type-II cells so one code path makes both backgrounds; genes absent
    # from the brain cache get NaN there
    Xb = np.full((len(brain), len(need)), np.nan, np.float32)
    for j, c in enumerate(need):
        if c in brain:
            Xb[:, j] = brain[c].to_numpy(np.float32)
    Xall = np.vstack([X, Xb])
    type_all = np.concatenate([type_of, np.full(len(brain), "")])
    is_t2 = np.concatenate([np.ones(len(X), bool), np.zeros(len(brain), bool)])
    summarise("CX", "Allen et al. 2026 type II (adult central brain)", types, type_all, Xall,
              np.expm1(Xall), gsyms,
              {"atlas_all": ~is_t2, "typeII_object": is_t2},
              gene_rows, missing, frac_out, fold_out,
              totals=(np.concatenate([n_umi_t2, n_umi_brain])
                      if n_umi_t2 is not None else None))


def arm_optic(frac_out, fold_out):
    """Optic lobe, Kurmangaliyev et al. 2020 (GSE156455).

    The per-cell cache has raw counts (`n_<gene>`) and `nUMI`, so cp10k is exact (n / nUMI * 1e4).
    Background = all optic-lobe NEURONS (class N); glia and cone cells are excluded because no EM type
    corresponds to them.
    """
    p = os.path.join(singlecell_root(), "GSE156455_kurmangaliyev_2020_et_al",
                     "kurmangaliyev_percell_np.csv.gz")
    if not os.path.exists(p):
        print("  OPTIC SKIPPED: %s absent (python/single_cell/optic_lobe_np_rich.py writes it)" % p)
        return
    df = pd.read_csv(p, low_memory=False)
    # Companion cache of the genes S6 draws beyond the main cache (python/single_cell/kurmangaliyev_percell_added.py; ASB
    # 2026-11-14). Absent: WARN, and those genes stay absent from this arm (striped on the panel), never zero.
    pa = p.replace(".csv.gz", "_added.csv.gz")
    if os.path.exists(pa) and os.path.getsize(pa) > 0:
        a = pd.read_csv(pa, low_memory=False)
        a = a[["barcode"] + [c for c in a.columns if c.startswith("n_") and c not in df.columns]]
        df = df.merge(a, on="barcode", how="left", validate="one_to_one")
        if df[a.columns[1:]].isna().any(axis=1).mean() > 0.01:
            sys.exit(f"OPTIC: >1% of cells in {p} have no row in {pa}")
    else:
        print(f"  WARNING: {pa} absent or an online-only placeholder -- the S6 discovered genes are NOT measured "
              f"in the optic arm (run python/single_cell/kurmangaliyev_percell_added.py)")
    df = df[df["class"].astype(str) == "N"]
    genes = [c[2:] for c in df.columns if c.startswith("n_")]
    gene_rows, missing = gene_table(set(genes))
    umi = df["nUMI"].to_numpy(np.float64)
    syms = [sym for _, _, sym in gene_rows]
    lin = np.column_stack([df["n_" + g].to_numpy(np.float64) / umi * 1e4 for g in syms])
    X = np.log1p(lin)                     # the same log1p(cp10k) the other arms' X carries
    t = df["type"].astype(str).to_numpy()
    n_type = pd.Series(t).value_counts()
    types = sorted(n_type.index[n_type >= 50])
    print("  OPTIC: %d neurons, %d genes, %d types with >= 50 cells" % (len(df), len(syms), len(types)))
    summarise("OPTIC", "Kurmangaliyev et al. 2020 (GSE156455)", types, t, X, lin, syms,
              {"atlas_all": np.ones(len(df), bool)}, gene_rows, missing, frac_out, fold_out,
              totals=umi)


def arm_mb(frac_out, fold_out):
    """Mushroom body, Aso et al. 2019 (GSE139889) -- BULK RNA-seq of split-GAL4-sorted types.

    There are no cells: 20 sorted bulk samples, so the background is the mean across the MB types
    themselves (`background_scope` = `mb_panel_mean`), i.e. a fold change is "against the rest of the
    mushroom body", not "against the brain". `frac_pos` is undefined for bulk and is written as NaN.
    """
    p = os.path.join(REPO, "data", "single_cell", "mb_aso2019_np_per_gene.csv")
    if not os.path.exists(p):
        print("  MB SKIPPED: %s absent" % p)
        return
    d = pd.read_csv(p)
    gene_rows, missing = gene_table(set(d.gene.unique()))
    # Key on the ATLAS symbol and carry the panel name, as the other arms do. Keying `fam` on the
    # panel name and filtering the atlas's `gene` column against it silently dropped every gene the
    # table spelled differently (Burs/CCAP/Hug against burs/Ccap/hug).
    fam = {sym: f for _, f, sym in gene_rows}
    panel_name = {sym: g for g, _, sym in gene_rows}
    d = d[d.gene.isin(fam)].copy()
    d["atlas_symbol"] = d.gene
    d["gene"] = d.atlas_symbol.map(panel_name)
    fam = {panel_name[sym]: f for sym, f in fam.items()}
    bg = d.groupby("gene").expr_mean.mean()
    n_types = d.aso_type.nunique()
    print("  MB: %d bulk types, %d genes (background = the MB panel mean, not an atlas)"
          % (n_types, d.gene.nunique()))
    for t, sub in d.groupby("aso_type"):
        for _, r in sub.iterrows():
            fold_out.append({
                "arm": "MB", "atlas": "Aso et al. 2019 (GSE139889, bulk)", "cell_type": t,
                "gene": r.gene, "family": fam[r.gene], "atlas_symbol": r.atlas_symbol,
                "n_cells": np.nan, "mean_norm_type": float(r.expr_mean),
                # already bulk, so the mean and pseudobulk columns are the same value
                "pseudobulk_type": float(r.expr_mean),
                "frac_pos_type": np.nan, "background_scope": "mb_panel_mean",
                "mean_norm_atlas": float(bg[r.gene]), "frac_pos_atlas": np.nan,
                "n_cells_atlas": np.nan,
                "log2_fc": float(np.log2((r.expr_mean + 1) / (bg[r.gene] + 1))),
                "log2_fc_pb": float(np.log2((r.expr_mean + 1) / (bg[r.gene] + 1))),
            })
        frac_out.append({"arm": "MB", "atlas": "Aso et al. 2019 (GSE139889, bulk)",
                         "cell_type": t, "n_cells": np.nan,
                         "n_peptide_genes": sum(1 for g in fam.values() if g == "neuropeptide"),
                         "peptide_genes_missing": ";".join(missing),
                         "frac_any_peptide": np.nan,
                         "frac_rule_amon_svr_cadps_peptide": np.nan,
                         "sum_frac_pos_peptides": np.nan,
                         # aminergic markers stay OUT of this summary so it matches the tracked
                         # fraction table, which predates them
                         # (and so do the machinery-tracking genes added 2026-11-14)
                         # (and so do the control sets of data/reference/control_gene_sets.csv, 2026-11-24)
                         "mean_log_peptides": float(sub.expr_mean[~sub.gene.isin(AMINERGIC) &
                                                                  ~sub.gene.map(fam).eq("discovered") &
                                                                  ~sub.gene.map(fam).isin(CONTROL_FAMILIES)].mean())})


# Neurosecretory cells: the medial NSC classes of McKim et al. 2025 (eLife 102684) plus the lateral ITP class,
# taken as CLUSTERS of the atlas's neuroendocrine object (GSE296540_endo.rds), as McKim et al. identify NSC
# transcriptomes (Meet Zandawala's cluster choices, 2026-11-11; R/process/allen_endo_nsc_clusters.R writes the
# cell list, each class the cluster scoring highest on its markers in data/reference/allen_nsc_markers.csv; DH44 uses
# Dh44 + CG13248, CG13743, Lkr, Phm since 2026-11-25). Label = the connectome cell type the class maps to, so the DCV join is on `cell_type`. Until
# 2026-11-11 each class was inferred per cell from its marker level (log1p cp10k >= 5, top of four, no other
# NSC peptide); the clusters replace that rule.
PI_CLASSES = ("m_NSC_DILP", "m_NSC_DMS", "l_NSC_ITP", "m_NSC_DH44")
PI_CELLS = os.path.join(REPO, "data", "single_cell", "allen_endo_nsc_cells.csv")
OUT_PI_SELECTION = os.path.join(REPO, "data", "derived", "single_cell", "pi_nsc_allen_selection.csv")


def arm_pi(frac_out, fold_out):
    """Neurosecretory cells from the Allen et al. 2026 central-brain atlas (GSE296540), whole-atlas background.

    Selection: the cells of one cluster of the atlas's neuroendocrine object per class (PI_CELLS: c03 DILP,
    c08 DMS, c06 ITP, c19 DH44), joined to the per-cell table on the barcode. Background = every central-brain
    neuron of the atlas (KCs excluded), the CX arm's `atlas_all`. dimm detection in each class is written to
    OUT_PI_SELECTION as a check.
    """
    bp = os.path.join(cfg_path("allen_root"), "allen_percell_expr_brain.csv.gz")
    if not os.path.exists(bp):
        sys.exit(f"PI: missing {bp} (R/analysis/allen_brain_peptides.R)")
    if not os.path.exists(PI_CELLS):
        sys.exit(f"PI: missing {PI_CELLS} (Rscript R/process/allen_endo_nsc_clusters.R)")
    d = with_allen_added(pd.read_csv(bp, low_memory=False), bp)
    cells = pd.read_csv(PI_CELLS, dtype=str)
    syms = [c[5:] for c in d.columns if c.startswith("expr_")]
    gene_rows, missing = gene_table(set(syms))
    type_of = d["cell_id"].map(dict(zip(cells.cell_id, cells.cell_type))).fillna("").to_numpy(dtype=object)
    sel_rows = []
    for t in PI_CLASSES:
        m = type_of == t
        want = int((cells.cell_type == t).sum())
        if m.sum() != want:
            sys.exit(f"PI: {t} has {want} cells in {PI_CELLS} but {int(m.sum())} join the per-cell table")
        sel_rows.append({"cell_type": t, "endo_cluster": cells.endo_cluster[cells.cell_type == t].iloc[0],
                         "n_cells": int(m.sum()), "frac_dimm_detected": float((d["expr_dimm"][m] > 0).mean()),
                         "frac_dimm_detected_atlas": float((d["expr_dimm"] > 0).mean()), "n_cells_atlas": len(d)})
    pd.DataFrame(sel_rows).to_csv(OUT_PI_SELECTION, index=False, float_format="%.4g")
    print(pd.DataFrame(sel_rows).to_string(index=False))
    X = d[["expr_" + s for _, _, s in gene_rows]].to_numpy(np.float32)
    summarise("PI", "Allen et al. 2026 central brain, NSC classes from the neuroendocrine clusters", list(PI_CLASSES),
              type_of.astype(str), X, np.expm1(X), [s for _, _, s in gene_rows],
              {"atlas_all": np.ones(len(d), bool)}, gene_rows, missing, frac_out, fold_out,
              totals=d["nUMI"].to_numpy(np.float64))


ARMS = {"ORN": arm_orn, "PN": arm_pn, "CX": arm_cx, "OPTIC": arm_optic, "MB": arm_mb,
        "PI": arm_pi}   # file order


def write_table(rows, path, arms):
    """All arms: write the table. A subset: replace those arms' rows in the existing file in place, so
    the other arms stay byte-identical. The file's own column order and arm order are kept."""
    new = pd.DataFrame(rows)
    if set(arms) == set(ARMS):
        new.to_csv(path, index=False, float_format="%.6g")
        return
    with open(path) as fh:
        header, *old = fh.readlines()
    cols = header.rstrip("\n").split(",")
    unknown = set(new.columns) - set(cols)
    if unknown:
        sys.exit(f"write_table: {path} has no column for {sorted(unknown)}; run all arms")
    text = new.reindex(columns=cols).to_csv(index=False, header=False, float_format="%.6g", lineterminator="\n")
    fresh = text.splitlines(keepends=True)
    missing = set(arms) - {ln.split(",", 1)[0] for ln in fresh}
    if missing:
        sys.exit(f"write_table: no rows produced for {sorted(missing)}, so {path} is left unchanged")
    with open(path, "w") as fh:
        fh.write(header)
        for arm in ARMS:
            src = fresh if arm in arms else old
            fh.writelines(ln for ln in src if ln.split(",", 1)[0] == arm)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arms", default=",".join(ARMS), help="comma-separated subset of " + ",".join(ARMS))
    arms = ap.parse_args().arms.split(",")
    if set(arms) - set(ARMS):
        sys.exit(f"unknown arm(s): {sorted(set(arms) - set(ARMS))}")
    frac_out, fold_out = [], []
    for arm in ARMS:
        if arm in arms:
            ARMS[arm](frac_out, fold_out)
    write_table(frac_out, OUT_FRAC, arms)
    write_table(fold_out, OUT_FOLD, arms)
    print("wrote", OUT_FRAC, "and", OUT_FOLD)
    df = pd.DataFrame(frac_out)
    print(df[["arm", "cell_type", "n_cells", "frac_any_peptide", "frac_rule_amon_svr_cadps_peptide", "sum_frac_pos_peptides"]].to_string(index=False))


if __name__ == "__main__":
    main()
