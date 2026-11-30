#!/usr/bin/env python3
"""Optic-lobe arm: per-cell-type peptide/machinery expression from Kurmangaliyev et al. 2020 (GSE156455).

For the optic cell types in figure S24(g) (ASB, 2026-08-28). Reads the per-cell raw counts and nUMI
cached by optic_lobe_np_rich.py, so cp10k = n / nUMI * 1e4 as in the other arms.
Neurons only (class N), types with >= MIN_CELLS cells, all pupal timepoints pooled. The atlas's
`type` labels are FAFB/BANC names, so the EM side joins on `cell_type` directly.
Columns match pn_type_np_expression_by_gene.csv (cell_type, gene, mean_expr = mean log1p(cp10k),
frac_pos, n_cells), so np_gene_dcv_correlation.R reads it with its existing loader.

  python3 python/single_cell/optic_type_np_expression.py
Writes: data/single_cell/optic_type_np_expression_by_gene.csv
"""
from __future__ import annotations
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import os
import sys

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from single_cell.build_single_cell_np_tables import singlecell_root  # noqa: E402

OUT = os.path.join(REPO, "data", "single_cell", "optic_type_np_expression_by_gene.csv")
CACHE = os.path.join("GSE156455_kurmangaliyev_2020_et_al", "kurmangaliyev_percell_np.csv.gz")
# Minimum cells per type (PN arm uses 5; this atlas is far larger and ASB asked for the large types).
MIN_CELLS = 50


def main() -> int:
    p = os.path.join(singlecell_root(), CACHE)
    if not os.path.exists(p):
        sys.exit("optic_type_np_expression: %s ABSENT -- run python/single_cell/optic_lobe_np_rich.py" % p)
    df = pd.read_csv(p, low_memory=False)
    genes = [c[2:] for c in df.columns if c.startswith("n_")]
    print("  %d cells, %d genes with counts" % (len(df), len(genes)))

    # neurons only (class N); other classes have no EM cell-type counterpart here
    df = df[df["class"].astype(str) == "N"]
    n_type = df["type"].value_counts()
    keep = sorted(n_type.index[n_type >= MIN_CELLS])
    print("  %d neurons; %d types with >= %d cells (of %d)"
          % (len(df), len(keep), MIN_CELLS, n_type.size))
    df = df[df["type"].isin(keep)]

    umi = df["nUMI"].to_numpy(np.float64)
    if not np.all(umi > 0):
        sys.exit("optic_type_np_expression: non-positive nUMI, cannot normalise")
    rows = []
    for g in genes:
        cnt = df["n_" + g].to_numpy(np.float64)
        cp10k = cnt / umi * 1e4
        lg = np.log1p(cp10k)                      # the quantity the other arms' mean_expr carries
        det = cnt > 0
        t = df["type"].to_numpy()
        for ct in keep:
            m = t == ct
            rows.append({"cell_type": ct, "gene": g,
                         "mean_expr": float(lg[m].mean()),
                         "frac_pos": float(det[m].mean()),
                         "n_cells": int(m.sum())})
    out = pd.DataFrame(rows)
    out.to_csv(OUT, index=False)
    print("  wrote %s (%d rows, %d types x %d genes)"
          % (OUT, len(out), out.cell_type.nunique(), out.gene.nunique()))
    top = (out[out.gene.isin(["Dh31", "sNPF", "Mip", "amon", "Cadps"])]
           .pivot_table(index="cell_type", columns="gene", values="frac_pos")
           .sort_values("sNPF", ascending=False).head(8))
    print("\n  detection fraction, a few genes, the 8 most sNPF-positive types:")
    print(top.round(3).to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
