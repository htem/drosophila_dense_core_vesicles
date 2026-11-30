#!/usr/bin/env python3
"""Per-optic-cell-type pseudobulk (mean cp10k) for figure 3(c)'s gene-gene correlation panel.

Kurmangaliyev GSE156455, streamed from the raw matrix. The unit is the cell type, renamed to
connectome nomenclature via cell_types_V1.1a.tsv (Matsliah first, as percell_machinery_brain_optic.R
does), so a per-type DCV column can join. Genes = np_gene_families.csv plus expression_added_genes.csv (2026-11-14).

Inputs : <singlecell_root>/GSE156455_kurmangaliyev_2020_et_al/GSE156455_{matrix,features,barcodes,metadata}_main*
         data/derived/dcv_appearance/np_gene_families.csv
         data/single_cell/cachero_hemilineage_gene_expression.csv   (for the shared gene set)
Output : data/single_cell/optic_type_gene_pseudobulk.csv
Run    : /opt/miniconda3/bin/python3 -u python/single_cell/optic_type_pseudobulk.py    (~1 min)
"""
from __future__ import annotations
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import csv
import gzip
import os
import sys
import time

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from single_cell.build_single_cell_np_tables import resolve_gene_symbols, singlecell_root  # noqa: E402

DIR = os.path.join(singlecell_root(), "GSE156455_kurmangaliyev_2020_et_al")
FAM = os.path.join(REPO, "data", "derived", "dcv_appearance", "np_gene_families.csv")
CORD = os.path.join(REPO, "data", "single_cell", "cachero_hemilineage_gene_expression.csv")
ADDED = os.path.join(REPO, "data", "derived", "single_cell", "expression_added_genes.csv")
OUT = os.path.join(REPO, "data", "single_cell", "optic_type_gene_pseudobulk.csv")
CHUNK = 20_000_000
MIN_CELLS = 20


def gene_set():
    """The genes the co-expression grid (S7b) draws: the family table, plus the genes added to it
    (data/derived/single_cell/expression_added_genes.csv: the S4e volcano hits and the other added rows). Until 2026-11-14 this
    was the family table AND the cord arm only, so the S4e block and CtsB1/Rab3 were never measured here and
    drew as hatched 'not measured' cells in the optic-lobe facet (ASB 2026-11-14). A gene the atlas does not
    carry is named by the resolver and left out."""
    fam = {r["gene"] for r in csv.DictReader(open(FAM))}
    added = {r["gene"] for r in csv.DictReader(open(ADDED))}
    return sorted(fam | added)


def type_map():
    """Kurmangaliyev cluster name -> connectome type, first non-empty of Matsliah/Schlegel/Nern/type2."""
    for root, _, files in os.walk(singlecell_root()):
        if "cell_types_V1.1a.tsv" in files:
            df = pd.read_csv(os.path.join(root, "cell_types_V1.1a.tsv"), sep="\t", dtype=str)
            out = {}
            for _, r in df.iterrows():
                for c in ("Matsliah_type", "Schlegel_type", "Nern_type", "type2"):
                    v = str(r.get(c, "") or "").strip()
                    if v and v.lower() != "nan":
                        out[str(r["type2"])] = v
                        break
            return out
    print("  cell_types_V1.1a.tsv NOT FOUND -- types stay as raw cluster names, and most will "
          "NOT join the connectome's DCV column", file=sys.stderr)
    return {}


def main() -> int:
    global OUT
    # --genes a,b,c --out path: a one-off gene set written elsewhere (e.g. the optic-lobe exosome check);
    # without them, the S7 table above.
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes", default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    genes = a.genes.split(",") if a.genes else gene_set()
    if a.out:
        OUT = a.out
    print(f"{len(genes)} genes in the family table and the added genes", flush=True)

    feats = os.path.join(DIR, "GSE156455_features_main.tsv.gz")
    sym = [l.rstrip("\n").split("\t")[1] for l in gzip.open(feats, "rt")]
    # The project gene-symbol rule (exact, then a unique case-insensitive match). Genes that do not
    # resolve are named by the resolver and left out, never zero-filled: a zero column would
    # calibrate to "nobody is peptidergic". row_of is keyed by OUR spelling.
    res = resolve_gene_symbols(genes, sym, context="Kurmangaliyev GSE156455 features")
    row_of = {g: res.index[g] + 1 for g in res}   # MatrixMarket rows are 1-based
    found = [g for g in genes if g in row_of]

    barcodes = [l.strip() for l in gzip.open(os.path.join(DIR, "GSE156455_barcodes_main.tsv.gz"), "rt")]
    meta = pd.read_csv(os.path.join(DIR, "GSE156455_metadata_main.tsv.gz"), sep="\t",
                       dtype=str).set_index("barcode").reindex(barcodes)
    mtx = os.path.join(DIR, "GSE156455_matrix_main.mtx.gz")
    with gzip.open(mtx, "rt") as fh:
        fh.readline()
        n_rows, n_cols, nnz = (int(x) for x in fh.readline().split())
    if n_cols != len(barcodes):
        sys.exit("matrix columns do not match barcodes -- refusing to guess")

    lut = np.full(n_rows + 1, -1, dtype=np.int64)
    for k, g in enumerate(found):
        lut[row_of[g]] = k
    n_umi = np.zeros(n_cols, dtype=np.int64)
    counts = np.zeros((n_cols, len(found)), dtype=np.int32)
    t0, seen = time.time(), 0
    for ch in pd.read_csv(mtx, sep=" ", header=None, names=["r", "c", "v"], skiprows=2,
                          dtype={"r": np.int32, "c": np.int32, "v": np.int32},
                          chunksize=CHUNK, engine="c"):
        r = ch["r"].to_numpy(); c = ch["c"].to_numpy() - 1; v = ch["v"].to_numpy()
        n_umi += np.bincount(c, weights=v, minlength=n_cols).astype(np.int64)
        k = lut[r]
        m = k >= 0
        if m.any():
            np.add.at(counts, (c[m], k[m]), v[m])
        seen += len(ch)
        print(f"  {seen:,}/{nnz:,} ({100*seen/nnz:.0f}%), {time.time()-t0:.0f}s", flush=True)
    if seen != nnz:
        sys.exit(f"read {seen:,} nonzeros, header declares {nnz:,} -- refusing to write")

    cp10k = counts / np.maximum(n_umi, 1)[:, None] * 1e4
    tm = type_map()
    raw = meta["type"].to_numpy()
    unit = np.array([tm.get(str(t), str(t)) for t in raw])
    keep = (n_umi > 0) & (unit != "nan") & (unit != "None")
    print(f"cells with a usable type and reads: {int(keep.sum()):,}", flush=True)

    df = pd.DataFrame(cp10k[keep], columns=found)
    df["population"] = unit[keep]
    # pseudobulk = MEAN cp10k over the type's cells, the same level as the cord arm (per-cell
    # correlations are dominated by dropout, so the two must not be mixed)
    g = df.groupby("population")
    pb = g.mean(numeric_only=True)
    n = g.size().rename("n_cells")
    pb = pb.join(n)
    pb = pb[pb["n_cells"] >= MIN_CELLS]
    if pb.empty:
        sys.exit(f"no optic type reaches {MIN_CELLS} cells -- refusing to write an empty arm")
    long = pb.drop(columns=["n_cells"]).stack().rename("pseudobulk").reset_index()
    long.columns = ["population", "gene", "pseudobulk"]
    long = long.merge(n.reset_index(), on="population", how="left")
    long.to_csv(OUT, index=False)
    print(f"\nwrote {OUT} ({pb.shape[0]} optic types x {len(found)} genes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
