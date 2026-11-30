#!/usr/bin/env python3
"""Per-cell raw neuropeptide counts for the Cachero nerve-cord atlas, read from the loom.

Needed because cachero_percell_scores.csv.gz holds only normalised aggregates, which cannot be
binomially thinned to the paper's common depth (2,817 UMI) for the "any neuropeptide" row
(figure 2a rule candidates). The rule producer thins this table itself, as for the optic atlas.

Input:  <cachero_root>/VNC.neurons.loom (data/private/paths.csv); peptide panel from
        data/single_cell/np_celltype_expr_fold.csv.
Output: data/single_cell/cachero_percell_peptides.csv.gz (cell, hemilineage, Stage, nUMI, pep_*).
"""
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import csv, gzip, os, re, sys
import numpy as np
import h5py

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from single_cell.build_single_cell_np_tables import resolve_gene_symbols  # noqa: E402  (the project gene-symbol rule)
os.chdir(REPO)
P = dict((r["key"], r["path"]) for r in csv.DictReader(open("data/private/paths.csv")))
LOOM = os.path.join(P["cachero_root"], "VNC.neurons.loom")
OUT = "data/single_cell/cachero_percell_peptides.csv.gz"

# Peptide panel = the paper's own (family == "neuropeptide" in np_celltype_expr_fold.csv), not a
# retyped list, so the cord row measures the same thing as the optic and brain rows. The three
# arms' panels differ; rule_candidate_rates.py takes their intersection downstream.
rows = list(csv.DictReader(open("data/single_cell/np_celltype_expr_fold.csv")))
PEPS = sorted({r["gene"] for r in rows if r.get("family") == "neuropeptide"})
if len(PEPS) < 40:
    sys.exit(f"only {len(PEPS)} neuropeptide genes found in np_celltype_expr_fold.csv -- refusing "
             f"to build an any-neuropeptide row on a truncated panel.")
print(f"neuropeptide panel from get_gene_panels.R: {len(PEPS)} genes")

with h5py.File(LOOM, "r") as f:
    genes = np.array([g.decode() if isinstance(g, bytes) else str(g)
                      for g in f["row_attrs/Gene"][:]])
    cols = f["col_attrs"]
    def ca(k):
        v = cols[k][:]
        return np.array([x.decode() if isinstance(x, bytes) else x for x in v])
    cell = ca("CellID"); hemi = ca("hemilineage"); stage = ca("Stage")
    numi = np.asarray(cols["nUMI"][:], dtype=np.float64)
    # The project gene-symbol rule (exact, then a unique case-insensitive match); the resolver names
    # every case-insensitive rescue, ambiguity and absence. Columns keep the panel's spelling.
    idx = resolve_gene_symbols(PEPS, genes, context="Cachero VNC loom").index
    print(f"  found in the loom: {len(idx)} of {len(PEPS)}")
    if not idx:
        sys.exit("no panel gene found in the loom -- aborting rather than writing an empty table")
    # Row-wise reads: the matrix is genes x cells, so one read per peptide is 302,765 floats.
    mat = f["matrix"]
    counts = np.zeros((len(idx), len(cell)), dtype=np.int32)
    for i, (g, r) in enumerate(sorted(idx.items(), key=lambda kv: kv[1])):
        v = mat[r, :]
        # Thinning needs raw integer counts; refuse a normalised layer.
        if i == 0 and not np.allclose(v, np.rint(v)):
            sys.exit("loom matrix is NOT integer-valued -- it is normalized, so counts cannot be "
                     "recovered and binomial thinning would be invalid. Aborting.")
        counts[i] = np.rint(v).astype(np.int32)
        if (i + 1) % 10 == 0:
            print(f"  {i+1}/{len(idx)} peptides read", flush=True)
    names = [g for g, _ in sorted(idx.items(), key=lambda kv: kv[1])]

tot_pep = counts.sum(axis=0)
print(f"\ncells: {len(cell):,} | median nUMI {np.median(numi):.0f}")
print(f"any peptide at NATIVE depth: {100*(tot_pep>0).mean():.2f}%  "
      f"(cache's aggregate said 91.58%, as a check)")

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with gzip.open(OUT, "wt", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["cell", "hemilineage", "Stage", "nUMI"] + ["pep_" + g for g in names])
    for j in range(len(cell)):
        w.writerow([cell[j], hemi[j], stage[j], int(numi[j])] + counts[:, j].tolist())
print(f"wrote {OUT} ({len(cell):,} cells x {len(names)} peptides)")
