#!/usr/bin/env python3
"""Add aminergic marker rows to the FCA sensory panel cache.

`data/single_cell/fca_sensory_np_expression.csv` was produced outside the tree (its
PROVENANCE row says so) and carries neuropeptide + machinery + identity-marker genes only.
Figure S24(b) now also shows aminergic markers -- Vmat, Trh, Tbh, Tdc2, ple, SerT, DAT --
so the same per-population quantities must exist for those genes. This computes them from
the SAME atlas objects (GSE218661 "stringent" body and head), for the SAME populations
(every annotation x tissue already in the cache), and appends/replaces their rows in:

  - data/single_cell/fca_sensory_np_expression.csv
      annotation, tissue, gene, mean_expr, frac_pos, n_cells, atlas
      mean_expr is the mean over ALL cells of the population (verified against the
      existing sNPF/ORN row: 1.368285 = sum/`n_cells`, not the mean among positives);
      frac_pos is the fraction of the population's cells with a nonzero count.
  - data/derived/single_cell/fca_np_background.csv
      per python/single_cell/fca_np_background.py's semantics: frac_pos_background over the whole
      atlas, mean_expr_background among DETECTING cells. Without these rows
      fca_add_enrichment() has no denominator and the tiles draw grey.

SAFETY: the population selection is verified against the cache's own n_cells -- every
population must reproduce EXACTLY (a simple afca_annotation match does, checked
2026-08-30 for all six head populations) or the script refuses to write. A near-miss
would mean the original cache used a filter this script does not know about, and the new
rows would be measured on different cells than the old ones.

The atlases are the gzipped GEO files (Aging Fly Cell Atlas, GSE218661). Decompress ONE
AT A TIME to a scratch directory (they are ~1.7 GB each unpacked):

    gunzip -kc ".../GSE218661_adata_head_S_v1.0.h5ad.gz" > /tmp/fca_head_S.h5ad
    python3 python/single_cell/fca_sensory_aminergic.py /tmp/fca_head_S.h5ad head
    rm /tmp/fca_head_S.h5ad          # then repeat for body

NB: this is NOT `fca_head_10x_stringent.h5ad` (100,527 cells, no afca_annotation) --
that is a different object. The cache and background were built from the GSE218661
"S" files (head: 289,981 cells, checked against fca_np_background.csv).
"""

from __future__ import annotations

import csv
import os
import sys

import h5py
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from single_cell.build_single_cell_np_tables import resolve_gene_symbols  # noqa: E402  (the project gene-symbol rule)

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SENS = os.path.join(REPO, "data", "single_cell", "fca_sensory_np_expression.csv")
BG = os.path.join(REPO, "data", "derived", "single_cell", "fca_np_background.csv")

AMIN = ["Vmat", "Trh", "Tbh", "Tdc2", "ple", "SerT", "DAT"]
CHUNK = 20000


def cache_populations(tissue: str) -> dict[str, int]:
    """annotation -> n_cells for every population the cache holds in this tissue."""
    pops: dict[str, int] = {}
    with open(SENS) as fh:
        for row in csv.DictReader(fh):
            if row["tissue"] == tissue:
                pops[row["annotation"]] = int(row["n_cells"])
    return pops


def scan(path: str, tissue: str):
    pops = cache_populations(tissue)
    if not pops:
        sys.exit(f"no cached population has tissue == {tissue!r} -- nothing to extend")

    with h5py.File(path, "r") as f:
        obs = f["obs"]
        codes = obs["afca_annotation"][:]
        cats = [c.decode() if isinstance(c, bytes) else str(c)
                for c in obs["__categories"]["afca_annotation"][:]]
        cat_idx = {c: i for i, c in enumerate(cats)}

        # population membership, VERIFIED against the cache's own n_cells: a mismatch means the cache used
        # a filter this script cannot see, so it refuses rather than write non-comparable rows
        pop_names = sorted(pops)
        pop_of_cell = -np.ones(len(codes), dtype=np.int64)
        for pi, nm in enumerate(pop_names):
            if nm not in cat_idx:
                sys.exit(f"population {nm!r} absent from afca_annotation in {path}")
            members = codes == cat_idx[nm]
            got = int(members.sum())
            if got != pops[nm]:
                sys.exit(f"population {nm!r}: cache says n_cells={pops[nm]} but a plain "
                         f"afca_annotation match selects {got}. REFUSING to write rows "
                         f"measured on a different cell set than the existing ones.")
            pop_of_cell[members] = pi
        pop_n = np.array([pops[nm] for nm in pop_names], dtype=np.int64)

        genes = np.array([x.decode() if isinstance(x, bytes) else str(x)
                          for x in f["var"]["_index"][:]])
        # The project gene-symbol rule (exact, then unique case-insensitive). Unresolved markers
        # get no row; the panel must show them as a gap, not zero.
        gidx = resolve_gene_symbols(AMIN, genes, context=f"FCA {tissue}").index
        present = [g for g in AMIN if g in gidx]
        if not present:
            sys.exit("no aminergic marker is in this atlas -- nothing to compute")

        take = np.array([gidx[g] for g in present])
        where = -np.ones(len(genes), dtype=np.int64)
        where[take] = np.arange(len(take))

        indptr = f["X"]["indptr"][:]
        n_cells = len(indptr) - 1
        data, indices = f["X"]["data"], f["X"]["indices"]

        # whole-atlas accumulators (background: mean among positives) and per-population accumulators
        # (cache: mean over ALL population cells)
        bg_pos = np.zeros(len(take), dtype=np.int64)
        bg_tot = np.zeros(len(take), dtype=np.float64)
        pp_pos = np.zeros((len(pop_names), len(take)), dtype=np.int64)
        pp_tot = np.zeros((len(pop_names), len(take)), dtype=np.float64)

        for start in range(0, n_cells, CHUNK):
            stop = min(start + CHUNK, n_cells)
            a, b = indptr[start], indptr[stop]
            if b <= a:
                continue
            ind = indices[a:b]
            val = data[a:b].astype(np.float64)
            rows = np.repeat(np.arange(start, stop),
                             np.diff(indptr[start:stop + 1]))
            slot = where[ind]
            keep = slot >= 0
            if keep.any():
                s = slot[keep]
                v = val[keep]
                np.add.at(bg_pos, s, 1)
                np.add.at(bg_tot, s, v)
                p = pop_of_cell[rows[keep]]
                inpop = p >= 0
                if inpop.any():
                    np.add.at(pp_pos, (p[inpop], s[inpop]), 1)
                    np.add.at(pp_tot, (p[inpop], s[inpop]), v[inpop])
            if start % (CHUNK * 20) == 0:
                print(f"    {stop:,}/{n_cells:,} cells", file=sys.stderr)

    sens_rows = []
    for pi, nm in enumerate(pop_names):
        for gi_, g in enumerate(present):
            sens_rows.append({
                "annotation": nm, "tissue": tissue, "gene": g,
                "mean_expr": pp_tot[pi, gi_] / pop_n[pi],
                "frac_pos": pp_pos[pi, gi_] / pop_n[pi],
                "n_cells": int(pop_n[pi]), "atlas": tissue})
    bg_rows = [{
        "atlas": tissue, "gene": g, "n_cells_atlas": n_cells,
        "frac_pos_background": bg_pos[i] / n_cells,
        "mean_expr_background": (bg_tot[i] / bg_pos[i]) if bg_pos[i] else 0.0}
        for i, g in enumerate(present)]
    return sens_rows, bg_rows, present


def merge_csv(path: str, new_rows: list[dict], fieldnames: list[str],
              drop) -> None:
    """Rewrite `path` keeping rows for which drop(row) is False, then append new_rows.

    Idempotent: rerunning replaces this script's own earlier rows rather than
    duplicating them.
    """
    with open(path) as fh:
        kept = [r for r in csv.DictReader(fh) if not drop(r)]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        for r in kept + new_rows:
            w.writerow(r)
    print(f"wrote {path}  ({len(kept)} kept + {len(new_rows)} new)")


def main(argv: list[str]) -> int:
    if len(argv) != 3 or argv[2] not in ("body", "head"):
        sys.exit(__doc__)
    path, tissue = argv[1], argv[2]
    if not os.path.exists(path):
        sys.exit(f"{path} absent -- decompress the GSE218661 {tissue} h5ad first "
                 f"(see the docstring; ONE atlas at a time, they are ~1.7 GB unpacked).")

    print(f"scanning {tissue}: {path}")
    sens_rows, bg_rows, present = scan(path, tissue)

    merge_csv(SENS, sens_rows,
              ["annotation", "tissue", "gene", "mean_expr", "frac_pos",
               "n_cells", "atlas"],
              drop=lambda r: r["tissue"] == tissue and r["gene"] in AMIN)
    merge_csv(BG, bg_rows,
              ["atlas", "gene", "n_cells_atlas", "frac_pos_background",
               "mean_expr_background"],
              drop=lambda r: r["atlas"] == tissue and r["gene"] in AMIN)
    print(f"done: {', '.join(present)} added for {tissue}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
