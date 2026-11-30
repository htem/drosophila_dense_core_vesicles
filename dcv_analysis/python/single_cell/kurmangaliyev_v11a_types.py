#!/usr/bin/env python3
"""Type-level optic-lobe expression from Kurmangaliyev's OFFICIAL V1.1a atlas.

Replaces GSE156455 for all optic-lobe analysis (ASB, 2026-09-02, at Kurmangaliyev's request). V1.1a
(https://zenodo.org/records/17932486) carries `Schlegel_type` (FlyWire nomenclature), so the optic arm joins
FAFB on a declared key rather than on name coincidence, and has seven time points in two replicates.
Two aggregations per (type, gene): `expr_sum_time` (his recipe: average reps, sum time points) and
`expr_mean_time` (mean over time points). They differ when a type is missing a stage, so say which is used;
stage comparisons should read `expr` per time point from the source instead.
Only this project's gene panel is kept while reading (the full table is ~2 GB); `--all-genes` overrides.
Panel symbols that do not resolve, even via ALIASES, are printed by name.
Inputs : <singlecell_root>/kurmangaliyev_2020_et_al_V1.1a/{expr_V1.1a.tsv.gz,cell_types_V1.1a.tsv}
Output : data/derived/optic_lobe/kurmangaliyev_v11a_type_expression.csv
Run    : python3 python/single_cell/kurmangaliyev_v11a_types.py
"""
from __future__ import annotations
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import argparse
import csv
import gzip
import os
import sys
from collections import defaultdict

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from single_cell.build_single_cell_np_tables import resolve_gene_symbols, singlecell_root  # noqa: E402

SRC = os.path.join(singlecell_root(), "kurmangaliyev_2020_et_al_V1.1a")
EXPR = os.path.join(SRC, "expr_V1.1a.tsv.gz")
TYPES = os.path.join(SRC, "cell_types_V1.1a.tsv")
OUT = os.path.join(REPO, "data", "derived", "optic_lobe", "kurmangaliyev_v11a_type_expression.csv")

MACHINERY = ["amon", "svr", "Cadps", "Phm", "Pal1", "Pal2", "7B2", "IA-2", "dimm", "CrebA",
             "Fur1", "Fur2"]
AMINERGIC = ["Vmat", "Trh", "Tbh", "Tdc2", "ple", "Hdc", "Ddc", "SerT", "DAT"]
EXTRA = ["Arc1", "Arc2", "Ptp4E"]
# Housekeeping genes for the optic supplement's bar plots (ASB, 2026-10-05). RpL32 (rp49) is the intended
# denominator; the rest are fallbacks in case the atlas spells it differently.
HOUSEKEEPING = ["RpL32", "rp49", "Act5C", "Gapdh1", "alphaTub84B", "eEF1alpha48D", "RpS17"]
# symbol variants: the atlas writes one spelling, our panel another; tried before calling a gene absent
ALIASES = {"burs": ["burs", "Burs"], "Ccap": ["Ccap", "CCAP"], "hug": ["hug", "Hug"],
           "FMRFa": ["FMRFa", "Fmrf", "FMRFamide"], "SP": ["SP", "Sp", "sex-peptide"],
           "Trissin": ["Trissin", "trissin"], "Pburs": ["Pburs", "pburs"],
           "Ilp4": ["Ilp4", "ilp4"], "natalisin": ["natalisin", "Nat", "Natalisin"]}


def panel() -> list[str]:
    """Gene symbols to keep: the NP panel (with alternates) plus machinery, aminergic, extra, housekeeping."""
    out = []
    with open(os.path.join(REPO, "data", "reference", "np_gene_panel.csv")) as fh:
        for r in csv.DictReader(fh):
            out.append(r["gene"])
            if r["alt"]:
                out.append(r["alt"])
    return sorted(set(out) | set(MACHINERY) | set(AMINERGIC) | set(EXTRA)
                   | set(HOUSEKEEPING))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--all-genes", action="store_true",
                    help="keep every gene (a few GB); default is this project's panel")
    A = ap.parse_args()
    for f in (EXPR, TYPES):
        if not os.path.exists(f):
            sys.exit(f"{f} absent -- fetch it from https://zenodo.org/records/17932486 "
                     f"(the authors' Zenodo deposit)")

    # the annotated type set and its connectome join keys
    ann = {}
    with open(TYPES) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            ann[r["type2"]] = r
    print(f"cell_types_V1.1a: {len(ann)} annotated types "
          f"({sum(1 for r in ann.values() if r['class1'] == 'N')} N, "
          f"{sum(1 for r in ann.values() if r['class1'] == 'R')} R)")

    want = None if A.all_genes else set(panel())
    if want:
        for vs in ALIASES.values():
            want.update(vs)
        print(f"panel filter: {len(want)} symbols (use --all-genes to keep all 12,037)")
        # Stream on a LOWER-CASE key so a case variant is not lost before the gene-symbol rule
        # (exact first, then a unique case-insensitive match) is applied to what was seen, below.
        want = {w.lower() for w in want}
    else:
        print("KEEPING ALL GENES -- this writes a multi-GB table")

    # (type2, gene) -> {time -> [expr per rep]}
    acc: dict = defaultdict(lambda: defaultdict(list))
    meta: dict = {}
    seen_genes, n_rows = set(), 0
    with gzip.open(EXPR, "rt") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for row in rd:
            n_rows += 1
            g = row["gene"]
            if want is not None and g.lower() not in want:
                continue
            seen_genes.add(g)
            t = row["type2"]
            acc[(t, g)][row["time"]].append(float(row["expr"]))
            if t not in meta:
                meta[t] = {"class1": row["class1"], "n_cells": 0}
            meta[t]["n_cells"] = max(meta[t]["n_cells"], int(row["n"]))
            if n_rows % 8_000_000 == 0:
                print(f"    {n_rows:,} rows", file=sys.stderr)
    print(f"read {n_rows:,} rows; {len(seen_genes)} of the requested symbols appear; "
          f"{len(meta)} type2 values")

    if want is not None:
        # The project gene-symbol rule over the symbols the atlas actually carries; the resolver
        # names every case-insensitive rescue, ambiguity and absence. Rows for a symbol no panel
        # gene resolved to (e.g. `phm` beside `Phm`) are dropped here, not carried as extra genes.
        res = resolve_gene_symbols(panel(), sorted(seen_genes), aliases=ALIASES,
                                   context="Kurmangaliyev V1.1a expr")
        keep = set(res.values())
        acc = {k: v for k, v in acc.items() if k[1] in keep}

    rows = []
    for (t, g), by_time in acc.items():
        # Kurmangaliyev's recipe: average across reps, then sum across time points (the mean is kept too)
        per_time = [sum(v) / len(v) for v in by_time.values()]
        a = ann.get(t)
        rows.append({
            "type2": t, "class1": meta[t]["class1"], "n_cells_max": meta[t]["n_cells"],
            "annotated": a is not None,
            "Schlegel_type": (a or {}).get("Schlegel_type", ""),
            "Nern_type": (a or {}).get("Nern_type", ""),
            "Matsliah_type": (a or {}).get("Matsliah_type", ""),
            "gene": g, "n_timepoints": len(per_time),
            "expr_sum_time": round(sum(per_time), 6),
            "expr_mean_time": round(sum(per_time) / len(per_time), 6)})

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    n_ann = len({r["type2"] for r in rows if r["annotated"]})
    print(f"\nwrote {OUT} ({len(rows):,} rows)")
    print(f"  {len({r['type2'] for r in rows})} type2 values, of which {n_ann} are annotated "
          f"and carry a Schlegel_type join key")
    return 0


if __name__ == "__main__":
    sys.exit(main())
