#!/usr/bin/env python3
"""What fraction of each aminergic class co-expresses neuropeptides, by the manuscript rule? (ASB, 2026-09-02)

Amine classes are each atlas's OWN annotation, not a marker rule of ours:
  central brain  Allen et al. 2026 `subcluster_clusters`: Mono_DAN, Mono_PAM (kept separate, ASB
                 asked about PAM), Mono_Ser, Mono_Oct, Mono_Tyr, Mono_His; Mono_garbage and
                 Mono_unknown reported and excluded.
  nerve cord     Cachero et al. 2026 `amines` column.
  optic lobe     Kurmangaliyev 2020 has no amine call; photoreceptor class `R` is reported as
                 histaminergic-by-class. No other class is invented for it.
Peptide side = the manuscript rule unchanged (amon AND svr AND Cadps AND >= 1 of the 52 precursor
genes, >= 1 read), with `frac_broad` (machinery only) and `frac_peptide` (precursor only) beside it.
Each class is compared with its own atlas's non-aminergic neurons: atlases differ several-fold in
depth, so raw fractions are not comparable across atlases. Fractions are pooled over stages, never
summed per stage (a summed fraction stops being a detection rate).

Inputs : allen_percell_brain.csv.gz, VNC.neurons.loom, kurmangaliyev_percell_np.csv.gz
Output : data/derived/single_cell/aminergic_np_coexpression.csv, aminergic_np_per_gene.csv
Run    : python3 python/single_cell/aminergic_np_coexpression.py
"""
from __future__ import annotations
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import os
import re
import sys
import warnings

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from single_cell.build_single_cell_np_tables import cfg_path, resolve_gene_symbols, singlecell_root  # noqa: E402

# Panel and aliases come from np_rich_rule_prevalence.py, never rebuilt here: unioning the
# `alt` spelling column makes 55 name-strings and double-counts genes such as Burs/burs.
from single_cell.np_rich_rule_prevalence import ALIASES, PEPTIDE_GENES  # noqa: E402
assert len(PEPTIDE_GENES) == 52, (
    f"PEPTIDE_GENES is {len(PEPTIDE_GENES)}, expected the 52-gene panel -- if the panel file "
    "genuinely changed size, update this assert; if it is 55, the alt column has leaked back in.")
MACHINERY = ["amon", "svr", "Cadps"]
Q = 0.10                       # each atlas thins to its OWN 10th-percentile nUMI
RNG = np.random.default_rng(1)  # same seed as np_rich_rule_prevalence.py


def thin(counts, n_umi, target):
    """Binomial thinning to `target` UMI. Cells shallower than the target are EXCLUDED from the
    matched set rather than kept at their own depth -- keeping them would compare a thinned deep
    cell against an unthinned shallow one."""
    deep = n_umi >= target
    p = np.where(deep, target / np.maximum(n_umi, 1), 0.0)
    ds = RNG.binomial(counts, p[:, None]) > 0
    ds[~deep, :] = False
    return ds, deep

# Allen's own monoamine labels -> the amine class ASB named. PAM is kept apart from the rest of
# the dopaminergic neurons on purpose (his MB question); it is folded into "dopamine" only in the
# `dopamine (all)` row, which is written as well so the class total is available.
ALLEN_MONO = {"Mono_DAN": "dopamine", "Mono_PAM": "dopamine (PAM)", "Mono_Ser": "serotonin",
              "Mono_Oct": "octopamine", "Mono_Tyr": "tyramine", "Mono_His": "histamine"}
ALLEN_DROP = ["Mono_garbage", "Mono_unknown"]

OUT = os.path.join(REPO, "data", "derived", "single_cell", "aminergic_np_coexpression.csv")
# Per-precursor companion table: says WHICH peptide an amine class is enriched for, which the
# class-level table cannot.
PER_GENE_OUT = os.path.join(REPO, "data", "single_cell", "aminergic_np_per_gene.csv")


def resolve(available, wanted):
    """Panel genes found in `available` under the project gene-symbol rule (exact incl. ALIASES,
    then a unique case-insensitive match); returns (found genes, gene -> column used)."""
    res = resolve_gene_symbols(wanted, sorted(available), aliases=ALIASES)
    if res.unresolved or res.ambiguous:
        print(f"  NB rule runs on {len(res)} of {len(res.how)} panel genes here", flush=True)
    return res.found(), dict(res)


def score(det, genes, peps):
    """Per-cell manuscript rule from a boolean cell x gene matrix: (rule, machinery-only, any-peptide)."""
    gi = {g: k for k, g in enumerate(genes)}
    broad = det[:, gi["amon"]] & det[:, gi["svr"]] & det[:, gi["Cadps"]]
    anyp = det[:, [gi[p] for p in peps]].any(1)
    return broad & anyp, broad, anyp


def emit(rows, tissue, atlas, cls, mask, rule, broad, anyp, n_umi, n_peps, note="",
         rule_ds=None, deep=None, target=np.nan):
    """One row per (atlas, amine class), raw AND depth-matched. Depth matching is required: e.g.
    cord aminergic cells sit at ~34k UMI against ~21k for the rest, and raw detection rises with depth."""
    n = int(mask.sum())
    if n == 0:
        print(f"  {tissue}/{cls}: 0 cells -- row OMITTED rather than written as a zero rate")
        return
    md = mask if deep is None else (mask & deep)
    rows.append({"tissue": tissue, "atlas": atlas, "amine_class": cls, "n_cells": n,
                 "med_nUMI": float(np.median(n_umi[mask])),
                 "frac_rule": float(rule[mask].mean()),
                 "frac_broad": float(broad[mask].mean()),
                 "frac_peptide": float(anyp[mask].mean()),
                 "n_cells_ds": int(md.sum()),
                 "target_umi": float(target),
                 "frac_rule_ds": (float(rule_ds[md].mean())
                                  if rule_ds is not None and md.any() else np.nan),
                 "n_peptide_genes": n_peps, "note": note})


def per_gene(rows, tissue, atlas, det, genes, peps, classes, bg, multi=None):
    """Per-precursor detection fraction for each amine class against its own atlas's background.

    `det` is the boolean matrix built for the rule (same cells, same columns); `peps` is the TAIL of
    `genes` (MACHINERY + peps), hence the offset, and must be the resolved 52-gene list from
    resolve(), never the 55 spellings.
    `multi` = "more than one read of this gene", to show which folds survive ambient single reads.
    For raw counts that is `counts >= 2`; for log1p(CP10K) it is per cell, `expr > log1p(1e4/nUMI)`.
    A fixed log cut is a depth filter, not an expression filter.
    """
    off = len(genes) - len(peps)
    nb = int(bg.sum())
    if multi is None:
        warning = ("per_gene(%s): no >1-read matrix supplied, so frac_*_multi and fold_multi are "
                   "NA and ONLY the ambient-exposed `> 0` fold is reported. Two of the six top "
                   "octopamine rows measured that way were pure ambient. Do not "
                   "rank on `fold` alone." % tissue)
        print("WARNING: " + warning, file=sys.stderr)
    for gi, g in enumerate(peps):
        col = det[:, off + gi]
        fb = float(col[bg].mean()) if nb else float("nan")
        mcol = None if multi is None else multi[:, off + gi]
        fbm = float("nan") if mcol is None else float(mcol[bg].mean())
        # Share of positives that are a SINGLE read -- the ambient tell. 80% for SIFa, 90% for
        # natalisin, 38% for sNPF, and that ordering is what separates the real hits.
        npos = int(col.sum())
        single = float("nan") if (mcol is None or not npos) else 1.0 - float(mcol.sum()) / npos
        for cls, m in classes.items():
            n = int(m.sum())
            if not n:
                continue
            fo = float(col[m].mean())
            fom = float("nan") if mcol is None else float(mcol[m].mean())
            rows.append({"tissue": tissue, "atlas": atlas, "amine_class": cls, "gene": g,
                         "n_cells": n, "frac_class": fo, "n_bg": nb, "frac_bg": fb,
                         "fold": (fo / fb) if fb > 0 else float("nan"),
                         "frac_class_multi": fom, "frac_bg_multi": fbm,
                         "fold_multi": (fom / fbm) if (fbm and fbm > 0) else float("nan"),
                         "single_read_share": single})


def main() -> None:
    rows = []
    pg = []

    # ---------------- central brain: Allen, its own Mono_* subclusters ------------------
    ap = os.path.join(cfg_path("allen_root"), "allen_percell_brain.csv.gz")
    pc = pd.read_csv(ap, low_memory=False)
    have = {c[4:] for c in pc.columns if c.startswith("det_")}
    peps, used = resolve(have, PEPTIDE_GENES)
    if [m for m in MACHINERY if m not in have]:
        sys.exit("Allen cache lacks a machinery gene")
    genes = MACHINERY + peps
    det = np.column_stack([pc[f"det_{used.get(g, g)}"].to_numpy(bool) for g in genes])
    rule, broad, anyp = score(det, genes, peps)
    # the Allen cache ships its own thinning (ds_ columns, already at its 10th percentile,
    # 1,071 UMI) with `depth_matched` marking the cells deep enough to carry it
    ds = np.column_stack([pc[f"ds_{used.get(g, g)}"].to_numpy(bool) for g in genes])
    rule_ds, _, _ = score(ds, genes, peps)
    deep = pc["depth_matched"].to_numpy(bool)
    t_brain = float(np.quantile(pc["nUMI"].to_numpy(float)[pc["nUMI"] > 0], Q))
    n_umi = pc["nUMI"].to_numpy(float)
    sub = pc["subcluster_clusters"].astype(str).to_numpy()
    lab = np.array([ALLEN_MONO.get(s, "") for s in sub])
    dropped = np.isin(sub, ALLEN_DROP)
    print(f"brain: {len(pc):,} cells; Mono_* labelled {int((lab!='').sum()):,}; "
          f"{ALLEN_DROP} excluded = {int(dropped.sum()):,}")
    A = "Allen et al. 2026 (adult central brain, KCs excluded)"
    for cls in ["dopamine", "dopamine (PAM)", "serotonin", "octopamine", "tyramine", "histamine"]:
        emit(rows, "central brain", A, cls, lab == cls, rule, broad, anyp, n_umi, len(peps),
             "atlas's own subcluster label", rule_ds, deep, t_brain)
    emit(rows, "central brain", A, "dopamine (all)", np.isin(lab, ["dopamine", "dopamine (PAM)"]),
         rule, broad, anyp, n_umi, len(peps), "Mono_DAN + Mono_PAM", rule_ds, deep, t_brain)
    emit(rows, "central brain", A, "ALL aminergic", lab != "", rule, broad, anyp, n_umi, len(peps),
         "every Mono_* class above", rule_ds, deep, t_brain)
    emit(rows, "central brain", A, "non-aminergic", (lab == "") & ~dropped, rule, broad, anyp,
         n_umi, len(peps), "reference: all other neurons in this atlas", rule_ds, deep, t_brain)
    # >1-read matrix for the brain: the det cache has no levels, so the EXPR cache is joined on
    # cell_id (never on row order -- they happen to agree today and that is not a guarantee).
    ep = os.path.join(cfg_path("allen_root"), "allen_percell_expr_brain.csv.gz")
    multi_b = None
    if os.path.exists(ep):
        ex = pd.read_csv(ep, usecols=["cell_id"] + [f"expr_{used.get(g, g)}" for g in genes
                                                    if f"expr_{used.get(g, g)}" ],
                         low_memory=False).set_index("cell_id").reindex(pc["cell_id"])
        one = np.log1p(1e4 / pc["nUMI"].to_numpy(float))          # what ONE read reads as, per cell
        multi_b = np.column_stack([ex[f"expr_{used.get(g, g)}"].to_numpy(float) > one * 1.001
                                   for g in genes])
    else:
        warnings.warn(f"{ep} is absent: the brain per-gene table will carry NO >1-read columns and "
                      "its folds are ambient-exposed. Not a pass -- see per_gene()'s docstring.")
    per_gene(pg, "central brain", A, det, genes, peps,
             {c: lab == c for c in ["dopamine", "dopamine (PAM)", "serotonin", "octopamine",
                                    "tyramine", "histamine"]} | {"ALL aminergic": lab != ""},
             (lab == "") & ~dropped, multi=multi_b)

    # ---------------- nerve cord: Cachero loom, its own `amines` column -----------------
    import h5py
    loom = os.path.join(cfg_path("cachero_root"), "VNC.neurons.loom")
    f = h5py.File(loom, "r")
    dec = lambda a: np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a[:]])
    gsym = dec(f["row_attrs"]["Gene"]); ca = f["col_attrs"]
    matur = dec(ca["maturation"]); hemi = dec(ca["hemilineage"]); amines = dec(ca["amines"])
    n_umi_all = np.asarray(ca["nUMI"][:], float)
    # THE SAME CELL SUBSET as np_rich_rule_prevalence.py: mature, hemilineage-annotated.
    mask = np.array([bool(re.search("mature", m, re.I)) and not re.search("immature", m, re.I)
                     for m in matur])
    mask &= ~np.isin(hemi, ["NA", "nan", "", "Unclassified"])
    sym = {s: i for i, s in enumerate(gsym)}
    peps, used = resolve(set(sym), PEPTIDE_GENES)
    genes = MACHINERY + peps
    counts = np.column_stack([np.asarray(f["matrix"][sym[used.get(g, g)], :])[mask].astype(np.int64)
                              for g in genes])
    f.close()
    rule, broad, anyp = score(counts > 0, genes, peps)
    n_umi = n_umi_all[mask]
    t_cord = float(np.nanquantile(n_umi[n_umi > 0], Q))
    ds_c, deep_c = thin(counts, n_umi, t_cord)
    rule_ds_c, _, _ = score(ds_c, genes, peps)
    am = amines[mask]
    C = "Cachero et al. 2026 (pupal nerve cord, mature)"
    print(f"cord: {int(mask.sum()):,} mature cells; amine-labeled "
          f"{int((am != 'NA').sum()):,}")
    for cls in ["dopamine", "serotonin", "octopamine", "tyramine", "histamine"]:
        emit(rows, "nerve cord", C, cls, am == cls, rule, broad, anyp, n_umi, len(peps),
             "atlas's own `amines` column", rule_ds_c, deep_c, t_cord)
    emit(rows, "nerve cord", C, "ALL aminergic", am != "NA", rule, broad, anyp, n_umi, len(peps),
         "every amine class above", rule_ds_c, deep_c, t_cord)
    emit(rows, "nerve cord", C, "non-aminergic", am == "NA", rule, broad, anyp, n_umi, len(peps),
         "reference: all other mature cells", rule_ds_c, deep_c, t_cord)
    per_gene(pg, "nerve cord", C, counts > 0, genes, peps,
             {c: am == c for c in ["dopamine", "serotonin", "octopamine", "tyramine", "histamine"]}
             | {"ALL aminergic": am != "NA"},
             am == "NA", multi=counts >= 2)

    # ---------------- optic lobe: photoreceptors only, and say so ----------------------
    op = os.path.join(singlecell_root(), "GSE156455_kurmangaliyev_2020_et_al",
                      "kurmangaliyev_percell_np.csv.gz")
    if os.path.getsize(op) == 0:   # a Dropbox online-only placeholder reads as an empty file
        raise SystemExit(f"{op} is 0 bytes -- a Dropbox online-only placeholder. "
                         "Make the folder available offline in Dropbox, then re-run.")
    oc = pd.read_csv(op, low_memory=False)
    have = {c[2:] for c in oc.columns if c.startswith("n_")}
    peps, used = resolve(have, PEPTIDE_GENES)
    genes = MACHINERY + peps
    cnt_o = np.column_stack([oc[f"n_{used.get(g, g)}"].to_numpy(np.int64) for g in genes])
    rule, broad, anyp = score(cnt_o > 0, genes, peps)
    n_umi = oc["nUMI"].to_numpy(float)
    t_optic = float(np.nanquantile(n_umi[n_umi > 0], Q))
    ds_o, deep_o = thin(cnt_o, n_umi, t_optic)
    rule_ds_o, _, _ = score(ds_o, genes, peps)
    klass = oc["class"].astype(str).to_numpy()
    K = "Kurmangaliyev et al. 2020 (pupal optic lobe)"
    print(f"optic: {len(oc):,} cells; photoreceptor class R = {int((klass=='R').sum()):,}")
    emit(rows, "optic lobe", K, "histamine (photoreceptors)", klass == "R", rule, broad, anyp,
         n_umi, len(peps),
         "class R, NOT an amine annotation: this atlas has none, and R is the canonical "
         "histaminergic population", rule_ds_o, deep_o, t_optic)
    emit(rows, "optic lobe", K, "non-aminergic", klass == "N", rule, broad, anyp, n_umi,
         len(peps), "reference: class N neurons, the set the manuscript rule is quoted on",
         rule_ds_o, deep_o, t_optic)

    df = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    df.to_csv(OUT, index=False, float_format="%.6g")
    print("\nwrote", OUT, f"({len(df)} rows)")
    pgd = pd.DataFrame(pg)
    pgd.to_csv(PER_GENE_OUT, index=False, float_format="%.6g")
    print("wrote", PER_GENE_OUT, f"({len(pgd)} rows)")
    top = (pgd[(pgd.amine_class == "octopamine") & (pgd.n_cells >= 100) & (pgd.frac_class >= 0.02)]
           .sort_values("fold", ascending=False).head(6))
    print("\noctopamine, top precursors by fold over the same atlas's background\n"
          "(frac_class >= 0.02 only -- a 5x fold on 4 cells is a ratio, not a result):")
    print(top[["tissue", "gene", "n_cells", "frac_class", "frac_bg", "fold"]].to_string(index=False))
    print(df[["tissue", "amine_class", "n_cells", "med_nUMI", "frac_rule", "frac_rule_ds",
              "frac_broad", "frac_peptide"]].to_string(index=False))


if __name__ == "__main__":
    main()
