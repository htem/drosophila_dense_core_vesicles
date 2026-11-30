#!/usr/bin/env python3
"""Mushroom-body cell types: neuropeptide-gene expression from Aso et al. 2019 (GSE139889).

Aso's samples are FACS-sorted from split-GAL4 lines, so each is already ONE mushroom-body cell type in
connectome nomenclature (ASB, 2026-08-25), unlike the ORN, CX and PN arms, which need a cluster-to-type
match. It is BULK RNA-seq: there is no fraction of cells expressing, and the x axis is the summed
expression of the curated peptide panel per cell type.
The join: Aso names types by compartment (`MBON-γ1pedc>α/β`), the connectome by number (`MBON11`). The
mapping is read from the drosophila_cell_functions vault's synonym table, matched after normalising Greek
letters and primes; unresolved types are REPORTED. The broad classes Aso sorted (KC-γ, KC-α/β, APL, DPM,
MBON-α′3) are expanded by hand in BROAD, small enough to check by eye.
Inputs : dcv_ext("aso_et_al_2019", "GSE139889_Aso_et_al_2019_Supplementary_File_1_r6.34.xlsx")
         (get_gse139889.sh beside it); <vault>/dev/data/cell_type_synonyms.tsv; data/reference/np_gene_panel.csv
Outputs: data/single_cell/mb_aso2019_np_expression.csv    one row per Aso cell type
         data/derived/single_cell/mb_aso2019_type_map.csv         the resolved name mapping, auditable
         data/single_cell/mb_aso2019_np_per_gene.csv      per-gene means per type
Run    : python3 python/single_cell/mb_aso_np_expression.py      (from the repo root)
"""
from __future__ import annotations
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import csv
import os
import re
import sys
import unicodedata
from collections import defaultdict

import openpyxl

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from single_cell.build_single_cell_np_tables import resolve_gene_symbols  # noqa: E402  (the project gene-symbol rule)
OUT_DIR = os.path.join(REPO, "data", "single_cell")

# The curated peptide panel: data/reference/np_gene_panel.csv (ASB, 2026-08-31), gene plus alt spellings.
# Arc1 is deliberately absent: it is not a neuropeptide.
import csv as _csv
with open("data/reference/np_gene_panel.csv") as _f:
    _np52 = list(_csv.DictReader(_f))
# The panel's own spellings only; its `alt` column holds ALIASES (passed to resolve_gene_symbols), not
# extra genes -- listing both made one gene two keys, each written to the output under one spelling.
PANEL = sorted({r["gene"] for r in _np52})
PANEL_ALIASES = {r["gene"]: [r["alt"]] for r in _np52 if r["alt"]}

# dARC1/2 (ASB, 2026-08-28): not neuropeptides but DCV lookalikes (Arc capsids); drawn in their own
# `arc_capsid` heatmap family so a reader can judge the detection.
EXTRA = ["Arc1", "Arc2"]

# Aminergic markers (figure-S6 aminergic arm; PAM/PPL1 are dopaminergic). NOT peptides, and EXCLUDED from
# the per-sample panel total, so `panel_expr_mean` is unchanged by them.
AMINERGIC = ["Vmat", "Trh", "Tbh", "Tdc2", "ple"]

# Processing machinery: needed so the pooled brain arm of figure 3(c), which keeps only genes complete
# across every unit, does not lose its machinery bars when the MB types are added. Case-sensitive like
# AMINERGIC, so `Pal1`/`pal1`-style collisions are not summed together.
MACHINERY = ["amon", "svr", "Cadps", "Phm", "Pal1", "Pal2", "7B2", "IA-2", "dimm", "CrebA",
             "Fur1", "Fur2"]
# The machinery-tracking genes figure S6 draws as its 'discovered' block (np_gene_discovery_heldout.csv `selected_top`;
# ASB 2026-11-14, "S6 also has some gaps"). Not peptides: kept out of the panel total, like MACHINERY.
with open(os.path.join(REPO, "data", "derived", "dcv_appearance", "np_gene_discovery_heldout.csv")) as _f:
    DISCOVERED = [r["gene"] for r in _csv.DictReader(_f) if r["selected_top"].strip().upper() == "TRUE"]
WANTED = list(dict.fromkeys(PANEL + EXTRA + AMINERGIC + MACHINERY + DISCOVERED))

# The classes Aso sorted that have no numbered counterpart, expanded to the connectome types they
# contain. Kept short and explicit BECAUSE it is the hand-written part of the join.
BROAD = {
    "KC-γ":     ["KCg-m", "KCg-d", "KCg-s1", "KCg-s2", "KCg-s3"],
    "KC-α/β":   ["KCab", "KCab-p"],
    "MB-APL":   ["APL"],
    "MB-DPM":   ["DPM"],
    # MB027B labels alpha'3 as a whole, which the connectome splits into the anterior-posterior
    # and medial types; the vault has MBON16(a'3ap) and MBON17(a'3m) and no name for the pair.
    "MBON-α′3": ["MBON16", "MBON17"],
}


def _paths_csv(key: str) -> str | None:
    """dcv_path()'s resolution order, in Python: DCV_<KEY>, data/private/paths.csv, then none."""
    env = os.environ.get("DCV_" + key.upper())
    if env:
        return env
    p = os.path.join(REPO, "data", "private", "paths.csv")
    if os.path.exists(p):
        with open(p) as fh:
            for row in csv.reader(fh):
                if len(row) >= 2 and row[0].strip() == key:
                    return row[1].strip()
    return None


def norm(s: str) -> str:
    """A comparable form of a cell-type name: Greek to Latin, primes to ', lower, no separators."""
    s = unicodedata.normalize("NFKC", str(s))
    for a, b in (("γ", "y"), ("α", "a"), ("β", "b"), ("′", "'"), ("’", "'"), ("‘", "'"),
                 ("δ", "d"), ("ε", "e"), ("μ", "u")):
        s = s.replace(a, b)
    s = s.lower()
    return re.sub(r"[^a-z0-9'>/]+", "", s)


def load_synonyms() -> tuple[dict[str, str], dict[tuple[str, str], str]]:
    """Two indexes from the vault's synonym table.

    `full`  normalised whole synonym            -> canonical connectome type
    `inner` (class token, normalised inner name) -> canonical connectome type

    `inner` resolves this dataset: the vault writes a compartment as the parenthetical of the numbered
    name (`PAM01(y5)`), Aso as the whole name with a class prefix (`PAM-γ5`). Matching within the class
    stops `PAM-α1` resolving to `MBON07(a1)`, a different neuron with the same compartment name.
    """
    root = _paths_csv("cell_functions_root") or os.path.join(REPO, "..", "drosophila_cell_functions")
    p = os.path.join(root, "dev", "data", "cell_type_synonyms.tsv")
    if not os.path.exists(p):
        print(f"WARNING: the vault synonym table is absent at {p} -- only the broad classes and "
              f"exact name matches will resolve, and every failure is listed below.", file=sys.stderr)
        return {}
    full: dict[str, str] = {}
    inner: dict[tuple[str, str], str] = {}
    with open(p) as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) < 2:
                continue
            canon, syn = row[0].strip(), row[1].strip()
            if not canon or not syn:
                continue
            full.setdefault(norm(syn), canon)
            m = re.match(r"^([A-Za-z0-9_]+?)(?:_[a-z])?\((.+?)\)", syn)
            if m:
                cls = class_of(canon)
                if cls:
                    inner.setdefault((cls, norm(m.group(2))), canon)
    return full, inner


def class_of(name: str) -> str | None:
    """The class token a cell-type name belongs to: MBON, PAM, PPL1, KC ... or None."""
    m = re.match(r"^(MBON|PAM|PPL1|PPL2|PAL|KC|APL|DPM)", str(name))
    return m.group(1) if m else None


def read_matrix():  # Aso's supplementary xlsx -> per-sample expression of WANTED genes, sample -> cell type
    root = _paths_csv("aso_root")
    if not root:
        sys.exit("no `aso_root` in data/private/paths.csv (or DCV_ASO_ROOT) -- see "
                 "data/README.md; the file itself is fetched by get_gse139889.sh")
    path = os.path.join(root, "GSE139889_Aso_et_al_2019_Supplementary_File_1_r6.34.xlsx")
    if not os.path.exists(path):
        sys.exit(f"{path} is absent -- run get_gse139889.sh beside it (GEO GSE139889)")
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb[wb.sheetnames[0]]

    header, body_start = [], None
    rows = ws.iter_rows(values_only=True)
    for i, row in enumerate(rows):
        header.append(row)
        if row and str(row[1] or "").strip() == "transcript_id":
            body_start = i
            break
    if body_start is None:
        sys.exit("could not find the matrix header row (`transcript_id`) in the sheet")

    drv = header[0]
    ctype = header[14]
    ncol = max(len(drv), len(ctype))
    # the cell type is written once per driver block and left blank for its replicates
    sample_type, last = {}, None
    for j in range(11, ncol):
        c = ctype[j] if j < len(ctype) else None
        if c:
            last = str(c).strip()
        if j < len(drv) and drv[j]:
            sample_type[j] = last
    if not sample_type:
        sys.exit("no samples resolved from the header block")

    sym_col = 4  # gene_symbol
    want_lower = {g.lower() for g in WANTED}
    # Pass 1: per-symbol transcript sums for every symbol that could match a panel gene in any case.
    by_symbol: dict[str, dict[int, float]] = defaultdict(dict)
    n_rows = 0
    for row in rows:
        n_rows += 1
        sym = row[sym_col] if len(row) > sym_col else None
        if sym is None:
            continue
        sym_s = str(sym).strip()
        if sym_s.lower() not in want_lower:
            continue
        for j in sample_type:
            v = row[j] if j < len(row) else None
            try:
                v = float(v)
            except (TypeError, ValueError):
                continue
            # a gene can have several transcripts: sum them, which is the gene-level quantity
            by_symbol[sym_s][j] = by_symbol[sym_s].get(j, 0.0) + v
    # Pass 2: the project gene-symbol rule -- exact first (`trh`, trachealess, is never `Trh`,
    # tryptophan hydroxylase), a case-insensitive match only when unique; the rest are named.
    res = resolve_gene_symbols(WANTED, sorted(by_symbol), aliases=PANEL_ALIASES,
                               context="Aso 2019 MB bulk matrix")
    per_gene = {g: by_symbol[sym] for g, sym in res.items()}
    print(f"read {n_rows:,} transcript rows; {len(per_gene)} of {len(WANTED)} panel genes found")
    return sample_type, per_gene


def main() -> None:
    sample_type, per_gene = read_matrix()
    syn, inner = load_synonyms()

    def resolve(name: str) -> tuple[list[str], str]:
        """Aso name -> connectome types. Tries, in order: the broad table, a whole-name synonym,
        the class + compartment index, and finally each comma-separated part of a name like
        `PMA-β1, PAM-β2` (which also carries a typo for PAM in the source)."""
        if name in BROAD:
            return BROAD[name], "broad class, expanded here"
        hit = syn.get(norm(name))
        if hit:
            return [hit], "whole-name synonym"
        got = _by_class(name)
        if got:
            return [got], "class + compartment"
        parts = [p.strip() for p in name.split(",") if p.strip()]
        if len(parts) > 1:
            hits, prev_cls = [], None
            for p in parts:
                # "PMA-β1, PAM-β2": the first part's class is a typo and a bare "β2" inherits its
                # neighbour's class
                cls = class_of(re.sub(r"[^A-Za-z0-9]", "", p.split("-")[0]))
                if cls:
                    prev_cls = cls
                h = _by_class(p) or (_by_class(f"{prev_cls}-{p}") if prev_cls else None)
                if h:
                    hits.append(h)
            if hits:
                return hits, "comma-split, class inherited"
        return [], "unresolved"

    def _by_class(name: str) -> str | None:
        m = re.match(r"^\s*([A-Za-z0-9]+)\s*[-\s]\s*(.+)$", name)
        if not m:
            return None
        cls = class_of(m.group(1))
        if cls is None:
            # Aso's "PMA-β1" is a typo for PAM
            cls = "PAM" if m.group(1).upper() == "PMA" else None
        if cls is None:
            return None
        return inner.get((cls, norm(m.group(2))))

    # per-sample panel total, then the mean over a type's replicates
    by_type: dict[str, list[float]] = defaultdict(list)
    for j, t in sample_type.items():
        # Neither the aminergic markers nor the machinery are in this total, so `panel_expr_mean` (read by
        # panels_mb_np_expression.R) does not change when gene lists grow. NB the total DOES include the Arc
        # capsids, as it always has.
        by_type[t].append(sum(per_gene[g].get(j, 0.0)
                              for g in per_gene if g not in AMINERGIC + MACHINERY + DISCOVERED))

    os.makedirs(OUT_DIR, exist_ok=True)
    map_rows, expr_rows, unresolved = [], [], []
    for t, vals in sorted(by_type.items()):
        n = len(vals)
        mean_expr = sum(vals) / n
        targets, how = resolve(t)
        if not targets:
            unresolved.append(t)
        for tgt in (targets or [None]):
            map_rows.append(dict(aso_type=t, n_samples=n, connectome_cell_type=tgt, resolved_by=how))
        expr_rows.append(dict(aso_type=t, n_samples=n, panel_expr_mean=round(mean_expr, 4),
                              n_connectome_types=len(targets)))

    with open(os.path.join(REPO, "data", "derived", "single_cell", "mb_aso2019_type_map.csv"), "w", newline="") as fh:   # tracked mapping; the expression tables stay in the gitignored OUT_DIR
        w = csv.DictWriter(fh, fieldnames=["aso_type", "n_samples", "connectome_cell_type", "resolved_by"])
        w.writeheader(); w.writerows(map_rows)
    with open(os.path.join(OUT_DIR, "mb_aso2019_np_expression.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["aso_type", "n_samples", "panel_expr_mean", "n_connectome_types"])
        w.writeheader(); w.writerows(expr_rows)

    # per-gene means as well, because "which peptide" is the question a reader asks next
    with open(os.path.join(OUT_DIR, "mb_aso2019_np_per_gene.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["aso_type", "gene", "expr_mean"])
        for t in sorted(by_type):
            cols = [j for j, tt in sample_type.items() if tt == t]
            for g in sorted(per_gene):
                v = sum(per_gene[g].get(j, 0.0) for j in cols) / max(1, len(cols))
                w.writerow([t, g, round(v, 4)])

    print(f"{len(by_type)} Aso cell types; {sum(1 for r in map_rows if r['connectome_cell_type'])} "
          f"connectome types matched")
    if unresolved:
        print("UNRESOLVED Aso types (no connectome name; they are in the map file with an empty "
              "target rather than dropped): " + ", ".join(unresolved))


if __name__ == "__main__":
    main()
