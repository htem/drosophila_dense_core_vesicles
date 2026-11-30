#!/usr/bin/env python3
"""Build the per-cell-type single-cell expression tables the DCV transcriptomics arms read.

This script regenerates:
  data/derived/optic_lobe/kurmangaliyev_type_machinery.csv   (187 types x the 12 fate/processing/vesicle genes)
  data/derived/optic_lobe/kurmangaliyev_type_peptides.csv    (187 types x 52 census peptide genes)
  data/single_cell/pn_type_np_expression.csv         (PN types, adult, panel/top/processing)
  data/single_cell/pn_type_np_expression_by_gene.csv (the same, per gene)

Values are DETECTION FRACTIONS (share of a type's cells with >= 1 read), as for the Allen and
Cachero arms. Detection depends on sequencing depth and these tables are not depth-matched, so
compare within a dataset only.
Gene-name traps: symbols go through resolve_gene_symbols() below -- exact match first (so `Caps`
= Cadps, secretion, never `caps` = capricious), a case-insensitive match only when it is unique --
and `Arc1` (a Gag capsid protein) is excluded from the peptide set.

  python3 python/single_cell/build_single_cell_np_tables.py            # both datasets
  python3 python/single_cell/build_single_cell_np_tables.py optic      # just the optic lobe
  python3 python/single_cell/build_single_cell_np_tables.py pn         # just the PNs

Atlas root: $DCV_SINGLECELL_ROOT, else `singlecell_root` in data/private/paths.csv, else ASB's
default path in singlecell_root().
"""
from __future__ import annotations

import collections
import csv
import gzip
import os
import re
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


# --------------------------------------------------------------------------------------
# Gene-symbol matching (ASB ruling, 2026-11-04). THE one rule for every single-cell atlas
# script; the R twin is resolve_gene_symbols() in R/startup/get_gene_panels.R.
#   1. exact match of the wanted symbol, then of each alias (in order);
#   2. only if none matches exactly: a case-insensitive match, accepted only when it
#      identifies ONE atlas gene, and logged loudly;
#   3. anything unresolved or ambiguous is reported by name, never silently dropped.
# Why exact first: atlases carry case-distinct genes that are unrelated (Phm/phm, Trh/trh,
# Hdc/hdc, DAT/Dat, Caps/caps), so a case-insensitive match is only safe as a fallback.
# --------------------------------------------------------------------------------------
class GeneResolution(dict):
    """{wanted symbol: atlas symbol} for the RESOLVED genes, in request order, plus the record.

    .how        {wanted: "exact" | "alias" | "case_insensitive" | "ambiguous" | "unresolved"}
    .index      {wanted: first row index of the atlas symbol in `available`}
    .ambiguous  {wanted: [atlas symbols it matched case-insensitively]}
    .unresolved [wanted symbols with no match]
    """

    def found(self):
        """Wanted symbols that resolved, in request order."""
        return list(self.keys())


# Symbols whose case-folded twin is a DIFFERENT gene: never rescued case-insensitively. 'tor' (torso, the PTTH
# receptor) folds onto 'Tor' (Target of rapamycin) in atlases that lack torso (Ozel); found by the 2026-11-04 audit.
GENE_NO_CASE_FOLD = {"tor"}


def resolve_gene_symbols(wanted, available, aliases=None, context="", stream=None):
    """Match wanted gene symbols to an atlas's gene names under the project rule above.

    wanted     iterable of symbols as our panels spell them (duplicates kept once).
    available  the atlas's gene names in row order (var_names, loom Gene, features column).
    aliases    optional {wanted: [alternate spellings]}, tried exactly before any case fallback.
    context    label for the log line, e.g. "Cachero VNC loom".
    Returns a GeneResolution. Case-insensitive rescues, ambiguities and absences are printed to
    stderr every call -- a gene that does not resolve is named, never dropped quietly.
    """
    stream = stream or sys.stderr
    aliases = aliases or {}
    first_row: dict[str, int] = {}
    by_lower: dict[str, list[str]] = collections.defaultdict(list)
    n_dup = 0
    for i, g in enumerate(available):
        g = g.decode() if isinstance(g, bytes) else str(g)
        if g in first_row:
            n_dup += 1
            continue
        first_row[g] = i
        by_lower[g.lower()].append(g)
    res = GeneResolution()
    res.how, res.index, res.ambiguous, res.unresolved = {}, {}, {}, []
    rescued = []
    for w in dict.fromkeys(wanted):
        spellings = [w] + [a for a in aliases.get(w, []) if a and a != w]
        hit = next((s for s in spellings if s in first_row), None)
        if hit is not None:
            res[w], res.how[w] = hit, ("exact" if hit == w else "alias")
            res.index[w] = first_row[hit]
            continue
        cands = [] if w in GENE_NO_CASE_FOLD else sorted({c for s in spellings for c in by_lower.get(s.lower(), [])})
        if len(cands) == 1:
            res[w], res.how[w], res.index[w] = cands[0], "case_insensitive", first_row[cands[0]]
            rescued.append(f"{w}->{cands[0]}")
        elif cands:
            res.how[w], res.ambiguous[w] = "ambiguous", cands
        else:
            res.how[w] = "unresolved"
            res.unresolved.append(w)
    tag = f"[gene symbols{': ' + context if context else ''}]"
    print(f"{tag} {len(res)} of {len(res.how)} resolved "
          f"({sum(v == 'exact' for v in res.how.values())} exact, "
          f"{sum(v == 'alias' for v in res.how.values())} alias, {len(rescued)} case-insensitive)",
          file=stream)
    if rescued:
        print(f"{tag} WARNING: resolved CASE-INSENSITIVELY (no exact match, one candidate): "
              + ", ".join(rescued), file=stream)
    if res.ambiguous:
        print(f"{tag} WARNING: AMBIGUOUS, not used: "
              + "; ".join(f"{w} -> {'/'.join(c)}" for w, c in res.ambiguous.items()), file=stream)
    if res.unresolved:
        print(f"{tag} WARNING: NOT in this atlas, not used: " + ", ".join(res.unresolved),
              file=stream)
    if n_dup:
        print(f"{tag} note: {n_dup} duplicate atlas symbol(s); the first row of each is used",
              file=stream)
    return res


def control_gene_sets():
    """[(gene, set, [alt spellings])] from data/reference/control_gene_sets.csv: non-peptide control genes, each in its
    own labelled set (glycogen: GlyS, GlyP, Glycogenin; mevalonate: Hmgs; ASB 2026-11-24). The R twin is
    control_gene_sets() in R/startup/get_gene_panels.R."""
    with open(os.path.join(REPO, "data", "reference", "control_gene_sets.csv")) as fh:
        return [(r["gene"], r["set"], [a.strip() for a in (r.get("alt") or "").split(";") if a.strip()])
                for r in csv.DictReader(fh)]


def panel_aliases():
    """{gene: [alt]} from data/reference/np_gene_panel.csv's `alt` column (alternate spellings)."""
    out = {}
    with open(os.path.join(REPO, "data", "reference", "np_gene_panel.csv")) as fh:
        for r in csv.DictReader(fh):
            alts = [a.strip() for a in (r.get("alt") or "").split(";") if a.strip()]
            if alts:
                out[r["gene"]] = alts
    return out


def gene_panel(panel="processing"):
    """Gene list for one panel tier, from data/reference/peptide_gene_panels.csv (the single definition,
    mirrored by R/startup/get_gene_panels.R). Never hardcode a gene list here."""
    p = os.path.join(REPO, "data", "reference", "peptide_gene_panels.csv")
    if not os.path.exists(p):
        sys.exit(f"{p} is MISSING -- it is the single source of truth for the gene panels, "
                 "and there is deliberately no fallback.")
    rows = list(csv.DictReader(open(p)))
    if panel == "all":
        sel = rows
    elif panel == "core":
        sel = [r for r in rows if r["in_core"] == "TRUE"]
    elif panel == "manuscript_rule":
        sel = [r for r in rows if r["in_manuscript_rule"] == "TRUE"]
    else:
        sel = [r for r in rows if r["tier"] == panel]
    if not sel:
        sys.exit(f"gene_panel: panel {panel!r} selected no genes from {p}")
    return [r["gene"] for r in sorted(sel, key=lambda r: int(r["step"]))]


# MACHINERY_ALL (every tier) is WRITTEN to the per-type tables so consumers can choose.
# MACHINERY (processing tier only) is what is AVERAGED into the PN arm's `proc_mean`.
MACHINERY_ALL = gene_panel("all")
MACHINERY = gene_panel("processing")
# Arc1 is excluded from every peptide set -- it is a Gag capsid protein, not a neuropeptide.
NOT_PEPTIDES = {"Arc1"}
MIN_CELLS = 20          # per cell type, for the optic lobe
MIN_CELLS_PN = 5        # PN adult types are far smaller; stated rather than silently equal


def singlecell_root() -> str:
    """Per-user location of the single-cell atlases (env var, then paths.csv, then default)."""
    env = os.environ.get("DCV_SINGLECELL_ROOT", "")
    if env:
        return env
    cfg = os.path.join(REPO, "data", "private", "paths.csv")
    if os.path.exists(cfg):
        with open(cfg) as fh:
            for row in csv.DictReader(fh):
                if row.get("key") == "singlecell_root":
                    return row["path"]
    # Layout: <root>/<accession>_<firstauthor>_<year>_et_al (see DATASET_CATALOG.md there).
    sys.exit(
        f"single-cell root not found.\n"
        f"  tried $DCV_SINGLECELL_ROOT and {cfg}\n"
        f"  Set one of them to the directory holding GSE156455_kurmangaliyev_2020_et_al/ and\n"
        f"  GSE161228_xie_2021_et_al/ (both are public GEO accessions)."
    )


def cfg_path(key: str) -> str:
    """Per-user root from data/private/paths.csv, mirroring dcv_ext() on the R side."""
    cfg = os.path.join(REPO, "data", "private", "paths.csv")
    if os.path.exists(cfg):
        with open(cfg) as fh:
            for row in csv.DictReader(fh):
                if row.get("key") == key:
                    return row["path"]
    return ""


def census_peptides() -> list[str]:
    """The 51-gene neuropeptide census panel, minus Arc1.

    allen_np_gene_census.csv lives in the external Allen directory: $DCV_ALLEN_ROOT, then
    `allen_root` in paths.csv, then in-repo.
    """
    cands = [os.path.join(os.environ.get("DCV_ALLEN_ROOT", ""), "allen_np_gene_census.csv"),
             os.path.join(cfg_path("allen_root"), "allen_np_gene_census.csv"),
             os.path.join(REPO, "data", "allen_et_al_2026", "allen_np_gene_census.csv")]
    p = next((c for c in cands if c and os.path.exists(c)), "")
    if not p:
        sys.exit("allen_np_gene_census.csv not found.\n  tried $DCV_ALLEN_ROOT, the "
                 "`allen_root` row of data/private/paths.csv, and the in-repo copy.\n"
                 "  It is the single source of truth for the peptide census panel; refusing "
                 "to guess a gene list.")
    with open(p) as fh:
        genes = [r["gene"].strip('"') for r in csv.DictReader(fh)]
    return [g for g in genes if g not in NOT_PEPTIDES]


# --------------------------------------------------------------------------------------
# Optic lobe -- Kurmangaliyev et al. 2020 (GSE156455), 193,727 cells, 187 named types.
# Pupal (24-96 h APF), no adult stage; chosen over Ozel/GSE142787 for data quality and type
# coverage, accepting the stage mismatch (ASB).
# --------------------------------------------------------------------------------------
def build_optic(root: str) -> None:
    d = os.path.join(root, "GSE156455_kurmangaliyev_2020_et_al")
    feats, bcs, meta_f = (os.path.join(d, f"GSE156455_{x}") for x in
                          ("features_main.tsv.gz", "barcodes_main.tsv.gz", "metadata_main.tsv.gz"))
    mtx = os.path.join(d, "GSE156455_matrix_main.mtx.gz")
    for f in (feats, bcs, meta_f, mtx):
        if not os.path.exists(f):
            sys.exit(f"optic lobe: missing {f}\n  Fetch GSE156455 from GEO into {d}")

    wanted = list(dict.fromkeys(MACHINERY_ALL + census_peptides()))
    with gzip.open(feats, "rt") as fh:
        symbols = [(line.rstrip("\n").split("\t") + ["", ""])[1] for line in fh]
    res = resolve_gene_symbols(wanted, symbols, context="Kurmangaliyev GSE156455 features")
    row_of: dict[int, str] = {res.index[g] + 1: g for g in res}   # mtx rows are 1-indexed
    print(f"  optic lobe: {len(row_of)} of {len(wanted)} target genes found in the feature list")

    barcodes = [l.strip() for l in gzip.open(bcs, "rt")]
    type_of_barcode: dict[str, str] = {}
    with gzip.open(meta_f, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        bi, ti = hdr.index("barcode"), hdr.index("type")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            type_of_barcode[p[bi]] = p[ti]
    col_type = [type_of_barcode.get(b, "?") for b in barcodes]
    n_cells = collections.Counter(col_type)

    # Stream the matrix once, keeping only the target gene rows (331M nonzeros in total).
    detected: dict[str, collections.Counter] = collections.defaultdict(collections.Counter)
    with gzip.open(mtx, "rt") as fh:
        for i, line in enumerate(fh):
            if i < 3:          # %%MatrixMarket banner, optional comment, dims
                continue
            r, c = line.split()[:2]
            g = row_of.get(int(r))
            if g is not None:
                detected[g][col_type[int(c) - 1]] += 1

    types = sorted(t for t, n in n_cells.items() if n >= MIN_CELLS)
    print(f"  optic lobe: {len(types)} types with >= {MIN_CELLS} cells "
          f"(of {len(n_cells)} total, {sum(n_cells.values()):,} cells)")

    out_dir = os.path.join(REPO, "data", "derived", "optic_lobe")
    os.makedirs(out_dir, exist_ok=True)
    _write(os.path.join(out_dir, "kurmangaliyev_type_machinery.csv"),
           types, n_cells, detected, MACHINERY_ALL, suffix="_frac")
    _write(os.path.join(out_dir, "kurmangaliyev_type_peptides.csv"),
           types, n_cells, detected, sorted(g for g in census_peptides() if g in detected or True),
           suffix="")


def _write(path, types, n_cells, detected, genes, suffix):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cell_type", "n_cells"] + [g + suffix for g in genes])
        for t in types:
            n = n_cells[t]
            w.writerow([t, n] + [round(detected[g][t] / n, 5) for g in genes])
    print(f"  wrote {os.path.relpath(path, REPO)}")


# --------------------------------------------------------------------------------------
# PNs -- Xie et al. 2021 (GSE161228). obs$PN_type names types by GLOMERULUS, which is the
# connectome's own naming, so it joins directly. ADULT only: the other stages are
# developmental and cannot be matched to an adult connectome.
# --------------------------------------------------------------------------------------
def build_pn(root: str) -> None:
    try:
        import h5py
        import numpy as np
    except ImportError:
        sys.exit("PN arm needs h5py and numpy")
    d = os.path.join(root, "GSE161228_xie_2021_et_al")
    h5 = os.path.join(d, "GSE161228_adata_all_panPN_annotated_final.h5ad")
    if not os.path.exists(h5):
        sys.exit(f"PN: missing {h5}\n  Fetch GSE161228 from GEO and gunzip the annotated h5ad")

    f = h5py.File(h5, "r")
    genes = [x.decode() if isinstance(x, bytes) else str(x) for x in f["var"]["_index"][:]]
    res = resolve_gene_symbols(census_peptides() + MACHINERY, genes, context="Xie GSE161228 PN h5ad")
    gi = res.index                             # panel name -> atlas row
    pep = [g for g in census_peptides() if g in gi]
    mach = [g for g in MACHINERY if g in gi]   # processing tier only -- see above

    def decode(key):
        o = f["obs"][key]
        if isinstance(o, h5py.Group) and "categories" in o:
            cats = [x.decode() if isinstance(x, bytes) else str(x) for x in o["categories"][:]]
            codes = o["codes"][:]
        else:
            cats = [x.decode() if isinstance(x, bytes) else str(x)
                    for x in f["obs"]["__categories"][key][:]]
            codes = o[:]
        return np.array([cats[c] if c >= 0 else "nan" for c in codes])

    pn_type, stage = decode("PN_type"), decode("stage")
    # MARS_* are unmatched placeholder clusters; " or "/" and " are ambiguous double calls.
    # Excluded rather than assigned, so no type is invented.
    bad = re.compile(r"^MARS_| or | and ")
    keep = (stage == "adult") & (pn_type != "nan") & np.array([not bad.search(t) for t in pn_type])
    print(f"  PN: {int(keep.sum())} adult cells with a clean single-glomerulus type")

    cols = sorted({gi[g] for g in pep + mach})
    sub = f["X"][:, cols]                       # 3,633 x ~60 -- small enough to hold
    pos = {c: i for i, c in enumerate(cols)}
    pep_i = [pos[gi[g]] for g in pep]
    mach_i = [pos[gi[g]] for g in mach]

    out = os.path.join(REPO, "data", "single_cell", "pn_type_np_expression.csv")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    rows = []
    for t in sorted(set(pn_type[keep])):
        m = keep & (pn_type == t)
        if int(m.sum()) < MIN_CELLS_PN:
            continue
        sm = sub[m, :]
        rows.append([t, int(m.sum()),
                     float(np.mean(sm[:, pep_i])),
                     float(np.max(np.mean(sm[:, pep_i], axis=0))),
                     float(np.mean(sm[:, mach_i]))])
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cell_type", "n_cells", "panel_mean", "top_pep", "proc_mean"])
        w.writerows(rows)
    print(f"  PN: {len(rows)} types with >= {MIN_CELLS_PN} adult cells")
    print(f"  wrote {os.path.relpath(out, REPO)}")

    # Per-gene table as well (the summary collapses peptides into `panel_mean`); same shape as
    # the ORN and central-complex arms' per-gene tables.
    outg = os.path.join(REPO, "data", "single_cell", "pn_type_np_expression_by_gene.csv")
    names = pep + mach
    idx = pep_i + mach_i
    with open(outg, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cell_type", "gene", "mean_expr", "frac_pos", "n_cells"])
        for t in sorted(set(pn_type[keep])):
            m = keep & (pn_type == t)
            n = int(m.sum())
            if n < MIN_CELLS_PN:
                continue
            sm = sub[m, :]
            for g, j in zip(names, idx):
                col = sm[:, j]
                w.writerow([t, g, float(np.mean(col)), float(np.mean(col > 0)), n])
    print(f"  wrote {os.path.relpath(outg, REPO)}  ({len(names)} genes per type)")


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    root = singlecell_root()
    print(f"single-cell root: {root}")
    if which in ("all", "optic"):
        build_optic(root)
    if which in ("all", "pn"):
        build_pn(root)
