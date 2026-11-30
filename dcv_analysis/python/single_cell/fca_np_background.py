#!/usr/bin/env python3
"""All-cells background prevalence per gene, for the FCA neuropeptide/receptor panels.

Prevalence alone (% of cells expressing) confounds gene detectability and sequencing depth, so the panels
report enrichment against this background as the primary encoding. fca_muscle_npr_expression.csv and
fca_sensory_np_expression.csv hold prevalence within the selected annotations only; this computes, for
each gene they mention, the fraction of ALL cells in the atlas detecting it and the mean expression
among detecting cells.

    python3 python/single_cell/fca_np_background.py                 # the atlases in ATLASES, if present
    python3 python/single_cell/fca_np_background.py <h5ad> <label>
Out: data/derived/single_cell/fca_np_background.csv (merged across runs)
"""

from __future__ import annotations

import csv
import os
import sys

import h5py
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from single_cell.build_single_cell_np_tables import resolve_gene_symbols, singlecell_root  # noqa: E402

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(REPO, "data", "derived", "single_cell", "fca_np_background.csv")

# (label, path); label matches the `atlas` the panels join on. Only the head atlas is listed, which is
# why the derived tables carry only body/head; the full FCA atlas has seventeen tissues.
ATLASES = [
    ("head", os.path.join(singlecell_root(), "li_2022_et_al",
                          "fca_head_10x_stringent.h5ad")),
]

TABLES = ["fca_muscle_npr_expression.csv", "fca_sensory_np_expression.csv"]
CHUNK = 20000


def genes_of_interest() -> list[str]:  # every gene named in the panel tables
    want: set[str] = set()
    for t in TABLES:
        p = os.path.join(REPO, "data", "single_cell", t)
        if not os.path.exists(p):
            print(f"  note: {t} absent, its genes are not in the background", file=sys.stderr)
            continue
        with open(p) as fh:
            for row in csv.DictReader(fh):
                want.add(row["gene"])
    return sorted(want)


def background(path: str, want: list[str]) -> list[dict]:
    """One sequential pass over the CSR matrix in row chunks: per gene, fraction of all cells detecting
    it and mean expression among detecting cells."""
    with h5py.File(path, "r") as f:
        genes = np.array([x.decode() if isinstance(x, bytes) else str(x)
                          for x in f["var"]["_index"][:]])
        # The project gene-symbol rule (exact, then unique case-insensitive); unresolved genes are
        # named by the resolver -- a gene with no background would plot as infinite enrichment.
        res = resolve_gene_symbols(want, genes, context=os.path.basename(path))
        cols = list(res.index.items())
        if not cols:
            sys.exit("no requested gene is in this atlas -- refusing to write an empty background")

        take = np.array([i for _, i in cols])
        indptr = f["X"]["indptr"][:]
        n_cells = len(indptr) - 1
        data, indices = f["X"]["data"], f["X"]["indices"]

        pos = np.zeros(len(take), dtype=np.int64)
        tot = np.zeros(len(take), dtype=np.float64)
        # map global gene index -> position in `take`, for scatter-accumulate
        where = -np.ones(len(genes), dtype=np.int64)
        where[take] = np.arange(len(take))

        for start in range(0, n_cells, CHUNK):
            stop = min(start + CHUNK, n_cells)
            a, b = indptr[start], indptr[stop]
            if b <= a:
                continue
            ind = indices[a:b]
            val = data[a:b]
            slot = where[ind]
            keep = slot >= 0
            if keep.any():
                np.add.at(pos, slot[keep], 1)
                np.add.at(tot, slot[keep], val[keep])
            if start % (CHUNK * 20) == 0:
                print(f"    {stop:,}/{n_cells:,} cells", file=sys.stderr)

    return [{"gene": g, "n_cells_atlas": n_cells,
             "frac_pos_background": pos[i] / n_cells,
             "mean_expr_background": (tot[i] / pos[i]) if pos[i] else 0.0}
            for i, (g, _) in enumerate(cols)]


def main(argv: list[str]) -> int:
    want = genes_of_interest()
    if not want:
        sys.exit("no genes requested -- the panel tables are missing")
    print(f"genes of interest: {len(want)}")

    # (path, label) from the command line, or from ATLASES
    pairs = [(argv[1], argv[2])] if len(argv) > 2 else [(p, lab) for lab, p in ATLASES]
    rows = []
    for path, label in pairs:
        if not os.path.exists(path):
            print(f"  SKIPPING {label}: {path} absent. The background for genes seen only in "
                  f"this atlas will be missing, and the panel must say so rather than plot "
                  f"an enrichment it cannot compute.", file=sys.stderr)
            continue
        print(f"scanning {label}: {path}")
        for r in background(path, want):
            r["atlas"] = label
            rows.append(r)

    if not rows:
        sys.exit("no atlas was readable -- writing nothing rather than a partial background")

    # MERGE, do not overwrite: atlases are scanned in separate runs (one on disk at a time), so rows of
    # previously scanned atlases are kept and only the atlas just scanned is replaced.
    done = {r["atlas"] for r in rows}
    if os.path.exists(OUT):
        with open(OUT) as fh:
            kept = [r for r in csv.DictReader(fh) if r["atlas"] not in done]
        if kept:
            print(f"  keeping {len(kept)} row(s) from previously scanned atlas/atlases "
                  f"{sorted({r['atlas'] for r in kept})}")
            rows = kept + rows

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["atlas", "gene", "n_cells_atlas",
                                           "frac_pos_background", "mean_expr_background"])
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print(f"wrote {OUT}  ({len(rows)} rows)")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
