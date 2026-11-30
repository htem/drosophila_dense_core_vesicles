#!/usr/bin/env python3
"""Producer for data/single_cell/fca_muscle_npr_expression.csv (Fly Cell Atlas, GSE218661).

Per muscle annotation (`afca_annotation` containing "muscle", body and head atlases) and receptor gene:
`mean_expr` = mean of X (already log-normalised in these files, so not transformed here) and `frac_pos` =
share of cells with X > 0. Verified to reproduce the committed file exactly (2026-09-04).
The gene list (GENES) has no source in the tree and was recovered from the committed output; it is NOT
data/reference/peptide_receptor_pairs.csv intersected with the atlas (that differs in five genes).
Read by panels_fca_muscle_npr.R and numbers.R.

  python3 python/single_cell/fca_muscle_npr_expression.py                 # compare against the committed file
  python3 python/single_cell/fca_muscle_npr_expression.py --write         # regenerate it

Inputs : GSE218661_adata_{body,head}_S_v1.0.h5ad in the fly_cell_atlas directory (DCV_FLY_CELL_ATLAS or
         data/private/paths.csv). The head file ships gzipped and h5py cannot read .gz: decompress it
         (~1.7 GB) where there is room and point DCV_FCA_HEAD at it.
Output : data/single_cell/fca_muscle_npr_expression.csv (only with --write)
"""
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import csv
import os
import sys

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from single_cell.build_single_cell_np_tables import resolve_gene_symbols  # noqa: E402  (the project gene-symbol rule)
OUT = os.path.join(REPO, "data", "single_cell", "fca_muscle_npr_expression.csv")

# Recovered from the committed output; not derivable from anything in the tree (see the docstring).
GENES = ["InR", "AstA-R1", "AstA-R2", "AstC-R1", "AstC-R2", "AkhR", "CCAP-R", "CCHa1-R", "CCHa2-R",
         "CCKLR-17D1", "CCKLR-17D3", "CNMaR", "CrzR", "Dh31-R", "Dh44-R1", "Dh44-R2", "ETHR",
         "FMRFaR", "Lgr1", "Lgr3", "Lgr4", "Lkr", "MsR1", "MsR2", "NPFR", "PK1-R", "PK2-R1",
         "PK2-R2", "Pdfr", "Proc-R", "RYa-R", "SIFaR", "SPR", "TkR86C", "TkR99D", "TrissinR",
         "hec", "rk", "sNPF-R"]


def _fca_dir():
    """The fly_cell_atlas directory, via the project's per-machine path resolution."""
    env = os.environ.get("DCV_FLY_CELL_ATLAS")
    if env:
        return env
    cfg = os.path.join(REPO, "data", "private", "paths.csv")
    if os.path.exists(cfg):
        with open(cfg) as fh:
            for row in csv.reader(fh):
                if len(row) >= 2 and row[0].strip() == "fly_cell_atlas":
                    return row[1].strip()
    return None


def _muscle_groups(path):
    """{annotation: row indices} for every afca_annotation containing 'muscle'."""
    import h5py
    h = h5py.File(path, "r")
    # These files store obs categoricals as codes plus a shared `__categories` group (older AnnData);
    # reading them the newer way raises an unhelpful "Field names only allowed for compound types".
    cats = [c.decode() if isinstance(c, bytes) else c
            for c in h["obs"]["__categories"]["afca_annotation"][:]]
    lab = np.array(cats, dtype=object)[h["obs"]["afca_annotation"][:]]
    groups = {}
    for i, l in enumerate(lab):
        if "muscle" in str(l).lower():
            groups.setdefault(str(l), []).append(i)
    return h, {k: np.array(v) for k, v in groups.items()}


def _rows_for(h, groups, tissue):  # mean expression and fraction positive per (annotation, gene)
    genes = [g.decode() if isinstance(g, bytes) else g for g in h["var"]["_index"][:]]
    res = resolve_gene_symbols(GENES, genes, context=f"FCA {tissue}")
    if res.unresolved or res.ambiguous:
        sys.stderr.write("fca_muscle_npr_expression: genes above are OMITTED, so the %s rows will "
                         "not match the committed file\n" % tissue)
    idx = dict(res.index)
    X = h["X"]
    indptr = X["indptr"][:]
    out = []
    for ann, rows in sorted(groups.items()):
        vals = {g: np.zeros(len(rows), dtype=np.float64) for g in idx}
        for k, r in enumerate(rows):
            s, e = indptr[r], indptr[r + 1]
            d = dict(zip(X["indices"][s:e].tolist(), X["data"][s:e].tolist()))
            for g, i in idx.items():
                vals[g][k] = d.get(i, 0.0)
        for g in GENES:
            if g not in vals:
                continue
            v = vals[g]
            out.append({"annotation": ann, "tissue": tissue, "gene": g,
                        "mean_expr": float(v.mean()), "frac_pos": float((v > 0).mean()),
                        "n_cells": len(rows)})
    return out


def main() -> int:
    fca = _fca_dir()
    if not fca or not os.path.isdir(fca):
        sys.stderr.write("fca_muscle_npr_expression: fly_cell_atlas directory not found. Set "
                         "DCV_FLY_CELL_ATLAS or add a `fly_cell_atlas` row to "
                         "data/private/paths.csv. See data/README.md.\n")
        return 1
    body = os.path.join(fca, "GSE218661_adata_body_S_v1.0.h5ad")
    head = os.environ.get("DCV_FCA_HEAD") or os.path.join(fca, "GSE218661_adata_head_S_v1.0.h5ad")

    rows = []
    for path, tissue in ((body, "body"), (head, "head")):
        if not os.path.exists(path):
            gz = path + ".gz"
            hint = (" It exists GZIPPED at %s; h5py cannot read a .gz, so decompress it first "
                    "(~1.7 GB) and point DCV_FCA_HEAD at the result." % gz
                    if os.path.exists(gz) else "")
            sys.stderr.write("fca_muscle_npr_expression: WARNING -- %s atlas absent at %s, so its "
                             "annotations are MISSING from the output and the table will not match "
                             "the committed file.%s\n" % (tissue, path, hint))
            continue
        h, groups = _muscle_groups(path)
        print("  %s: %d muscle annotation(s)" % (tissue, len(groups)))
        rows += _rows_for(h, groups, tissue)

    print("  computed %d row(s) over %d annotation(s)"
          % (len(rows), len({r["annotation"] for r in rows})))

    if os.path.exists(OUT):
        with open(OUT) as fh:
            old = list(csv.DictReader(fh))
        key = lambda r: (r["annotation"], r["gene"])
        om = {key(r): r for r in old}
        diff = [k for k in om if k not in {key(r) for r in rows}]
        moved = sum(1 for r in rows if key(r) in om
                    and abs(float(om[key(r)]["mean_expr"]) - r["mean_expr"]) > 1e-6)
        print("  committed %d row(s); %d not reproduced; %d value(s) moved beyond 1e-6"
              % (len(old), len(diff), moved))

    if "--write" in sys.argv:
        os.makedirs(os.path.dirname(OUT), exist_ok=True)
        with open(OUT, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["annotation", "tissue", "gene", "mean_expr",
                                               "frac_pos", "n_cells"])
            w.writeheader()
            for r in rows:
                w.writerow(r)
        print("  wrote %s" % OUT)
    else:
        print("  wrote nothing (pass --write to regenerate).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
