#!/usr/bin/env python3
"""SIFaR detection across the pupal OPTIC LOBE (Kurmangaliyev et al. 2020, GSE156455).

Supplies the optic-lobe share in the SIFa paragraph, beside the central-brain and nerve-cord shares.
Rule matches those neighbours: raw detection (>= 1 read), no depth matching, neurons = class "N".
Also reports >= 2 reads (single reads in droplet data are mostly ambient; the manuscript quotes this one).
Rows: neurons (headline), glia/photoreceptors/unannotated, all cells, each pupal stage, and
stage x sequencing set (stage and set are confounded in this atlas).
Exact-symbol matching only: SIFa (the ligand) is in the same feature list.
Per-cell read counts are cached in data/private/ (an old 0/1 cache is detected and rescanned).

Run:    python3 python/single_cell/optic_lobe_sifar.py
Output: data/derived/optic_lobe/kurmangaliyev_sifar.csv
"""
from __future__ import annotations

import gzip
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from single_cell.build_single_cell_np_tables import resolve_gene_symbols, singlecell_root  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "data/derived/optic_lobe/kurmangaliyev_sifar.csv")
# per-cell read counts, gitignored (regenerates from one run)
CACHE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "..", "data", "private",
                     "kurmangaliyev_sifar_percell.csv")
GENE = "SIFaR"
CHUNK = 20_000_000


def main() -> None:
    d = os.path.join(singlecell_root(), "GSE156455_kurmangaliyev_2020_et_al")
    feats = os.path.join(d, "GSE156455_features_main.tsv.gz")
    bcs = os.path.join(d, "GSE156455_barcodes_main.tsv.gz")
    meta_f = os.path.join(d, "GSE156455_metadata_main.tsv.gz")
    mtx = os.path.join(d, "GSE156455_matrix_main.mtx.gz")
    for f in (feats, bcs, meta_f, mtx):
        if not os.path.exists(f):
            sys.exit(f"missing {f}; fetch GSE156455 from GEO into {d}")

    # The project gene-symbol rule (exact first, then a UNIQUE case-insensitive match). SIFa sits
    # four rows away in this same file; neither rule can confuse the two.
    symbols = [(line.rstrip("\n").split("\t") + ["", ""])[1] for line in gzip.open(feats, "rt")]
    if symbols.count(GENE) > 1:
        sys.exit(f"{symbols.count(GENE)} feature rows are named {GENE!r} -- refusing to guess.")
    res = resolve_gene_symbols([GENE], symbols, context="Kurmangaliyev GSE156455 features")
    if GENE not in res:
        sys.exit(f"{GENE!r} did not resolve to one feature row -- refusing to guess. "
                 f"NB {GENE} and its ligand SIFa are both in this feature list.")
    target = res.index[GENE] + 1          # mtx rows are 1-indexed

    barcodes = [l.strip() for l in gzip.open(bcs, "rt")]
    meta = pd.read_csv(meta_f, sep="\t", dtype=str).set_index("barcode").reindex(barcodes)

    # The matrix scan takes minutes, so per-cell read counts are cached; re-cutting cohorts is then instant.
    cached = None
    if os.path.exists(CACHE):
        cached = pd.read_csv(CACHE, dtype={"barcode": str})
        if list(cached["barcode"]) != barcodes:
            sys.exit(f"{CACHE} does not match the current barcode list -- delete it and rerun.")
        if "sifar_reads" not in cached.columns:
            # old binary cache cannot answer >= 2 reads: rescan rather than degrade silently
            print(f"cache {os.path.relpath(CACHE, ROOT)} is the old BINARY format (sifar_pos "
                  f"only); rescanning the matrix to store read counts.", flush=True)
            cached = None
    if cached is not None:
        reads = cached["sifar_reads"].to_numpy().astype(int)
        print(f"per-cell read counts from cache {os.path.relpath(CACHE, ROOT)} "
              f"({int((reads >= 1).sum()):,} positive of {len(reads):,})", flush=True)
    else:
        with gzip.open(mtx, "rt") as fh:
            fh.readline()
            n_rows, n_cols, nnz = (int(x) for x in fh.readline().split())
            if n_cols != len(barcodes):
                sys.exit(f"matrix has {n_cols} columns but {len(barcodes)} barcodes -- aborting")
            print(f"matrix {n_rows} x {n_cols}, {nnz:,} nonzeros; {GENE} is row {target}",
                  flush=True)
            reads = np.zeros(n_cols, dtype=np.int32)
            seen = 0
            for line in fh:
                seen += 1
                r, c, v = line.split()
                if int(r) == target:
                    reads[int(c) - 1] = int(float(v))
                if seen % CHUNK == 0:
                    print(f"  {seen:,} / {nnz:,} entries", flush=True)
        # only trust a COMPLETE pass: an interrupted scan gives a plausible undercount
        if seen != nnz:
            sys.exit(f"read {seen:,} entries but the header promised {nnz:,} -- truncated input, "
                     f"nothing written.")
        pd.DataFrame({"barcode": barcodes, "sifar_reads": reads}).to_csv(CACHE, index=False)
        print(f"wrote per-cell cache {os.path.relpath(CACHE, ROOT)}", flush=True)
    hits = reads >= 1
    ge2 = reads >= 2

    cls = meta["class"].to_numpy()
    time = meta["time"].to_numpy()
    out = []

    def row(label, mask, kind):
        """Append the SIFaR-positive counts and percentages for the cells in `mask`."""
        n = int(mask.sum())
        if not n:
            return
        k = int(hits[mask].sum())
        k2 = int(ge2[mask].sum())
        out.append(dict(cohort=label, kind=kind, n_cells=n, n_sifar_pos=k,
                        frac=round(100 * k / n, 2), n_sifar_ge2=k2,
                        frac_ge2=round(100 * k2 / n, 2)))

    row("neurons (class N)", cls == "N", "headline")
    for c, name in [("G", "glia"), ("R", "photoreceptors"), ("C", "unannotated")]:
        row(f"{name} (class {c})", cls == c, "other class")
    row("all cells", np.ones(len(cls), dtype=bool), "all")
    stages = sorted(set(time[cls == "N"]), key=lambda s: int(str(s).rstrip("h")))
    for t in stages:
        row(f"neurons {t} APF", (cls == "N") & (time == t), "stage")

    # Stage x set: the atlas's two sequencing sets (DGRP, W1118) cover stages very unevenly, so
    # stage is confounded with set and the stage trend (which jumps implausibly) must be split.
    st = meta["set"].to_numpy()
    for t in stages:
        for s in sorted(set(st[(cls == "N") & (time == t)])):
            row(f"neurons {t} APF | {s}", (cls == "N") & (time == t) & (st == s), "stage x set")

    df = pd.DataFrame(out)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    df.to_csv(OUT, index=False)
    print()
    print(df.to_string(index=False))
    head = df[df.kind == "headline"].iloc[0]
    print(f"\nsifar_optic_lobe_frac = {head.frac}%  ({head.n_sifar_pos:,} of {head.n_cells:,} "
          f"pupal optic-lobe neurons, raw detection >= 1 read)")
    print(f"sifar_optic_lobe_ge2_frac = {head.frac_ge2}%  ({head.n_sifar_ge2:,} at >= 2 reads, "
          f"the ambient-robust bar the Doc quotes)")
    print(f"wrote {os.path.relpath(OUT, ROOT)}")


if __name__ == "__main__":
    main()
