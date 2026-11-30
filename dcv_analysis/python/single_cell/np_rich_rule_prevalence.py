#!/usr/bin/env python3
"""The manuscript's peptidergic rule (ASB, 2026-08-21), scored per cell in three atlases.

A cell is PEPTIDERGIC if it expresses amon AND svr AND Cadps AND >= 1 curated neuropeptide gene
(data/reference/np_gene_panel.csv; Arc1 excluded, it is a Gag capsid protein). One script and one panel for all
three atlases, so the three fractions are one measurement. The Doc's older DIMM-regulon rule
("neuroendocrine rule") is NOT computed here. Imported by several scripts for PEPTIDE_GENES / ALIASES.
Sources (resolved through data/private/paths.csv):
  brain      Allen et al. 2026 adult central brain, KCs excluded: allen_percell_brain.csv.gz
             (det_/ds_ columns; ds_ already thinned to 1,071 UMI, its own 10th percentile).
  cord       Cachero et al. 2026 pupal nerve cord: VNC.neurons.loom, mature cells, read directly.
  optic lobe Kurmangaliyev et al. 2020: kurmangaliyev_percell_np.csv.gz (optic_lobe_np_rich.py), class N.
Thinning: binomial, seed 1, (a) to each atlas's own 10th-percentile nUMI and (b) to the common target
1,071 UMI (the shallowest atlas); cells below a target are excluded from that matched set.
Output: data/derived/single_cell/np_rich_manuscript_rule.csv, one row per (tissue, stage): n_cells, med_nUMI,
  frac_rule_raw, frac_rule_ds_own, target_own, frac_rule_ds_1071, frac_broad_raw (machinery only),
  frac_peptide_raw (>= 1 peptide only), n_peptide_genes, n_panel_genes. Read by numbers.R.

  python3 python/single_cell/np_rich_rule_prevalence.py     (from the repo root; needs h5py for the loom)
"""
from __future__ import annotations

import csv
import os
import re
import sys

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from single_cell.build_single_cell_np_tables import cfg_path, resolve_gene_symbols, singlecell_root  # noqa: E402

# The curated peptide panel: data/reference/np_gene_panel.csv is the single source of truth (ASB, 2026-08-31).
# PEPTIDE_GENES is the `gene` column only: unioning in `alt` counted Burs/burs, CCAP/Ccap, Hug/hug twice
# and over-reported n_panel_genes. Alt spellings go into ALIASES instead. Changing the gene set changes
# the seeded RNG's draws, so thinned columns reproduce only for a fixed gene set.
import csv as _csv
with open("data/reference/np_gene_panel.csv") as _f:
    _np52 = list(_csv.DictReader(_f))
PEPTIDE_GENES = sorted({r["gene"] for r in _np52})
_PANEL_ALTS = {r["gene"]: [r["gene"], r["alt"]] for r in _np52 if r["alt"]}
# symbol variants per atlas, tried EXACTLY before resolve_gene_symbols' unique case-insensitive
# fallback (exact first is what keeps Caps/caps apart)
ALIASES = {"FMRFa": ["FMRFa", "Fmrf", "FMRFamide"], "natalisin": ["natalisin", "Nat", "Natalisin"],
           "AstC": ["AstC", "AstC-ORF"]}
# Fold the panel's `alt` column in, keyed on the PANEL's spelling (e.g. Burs -> burs), or a lookup on
# the panel spelling would silently miss an atlas that uses the alt.
for _g, _v in _PANEL_ALTS.items():
    ALIASES[_g] = sorted(set(ALIASES.get(_g, [])) | set(_v), key=_v.index)
# For consumers that MATCH column names: every spelling that may name a panel gene in some atlas.
# Count genes with PEPTIDE_GENES, match spellings with this (ambient_transcript_audit.py uses both).
PEPTIDE_MATCH_SPELLINGS = sorted(set(PEPTIDE_GENES) | {v for vs in _PANEL_ALTS.values() for v in vs})
assert len(PEPTIDE_GENES) == len(_np52), (
    f"panel is {len(_np52)} rows but PEPTIDE_GENES has {len(PEPTIDE_GENES)} entries -- the alt "
    "column has leaked back into the gene list; n_panel_genes would over-report again.")
MACHINERY = ["amon", "svr", "Cadps"]
COMMON_TARGET = 1071.0
Q = 0.10
RNG = np.random.default_rng(1)


def thin(counts: np.ndarray, n_umi: np.ndarray, target: float):
    """Binomial thinning to `target` UMI -> (detected after thinning, cell is deep enough). Shallower cells are False."""
    deep = n_umi >= target
    p = np.where(deep, target / np.maximum(n_umi, 1), 0.0)
    ds = RNG.binomial(counts, p[:, None]) > 0
    ds[~deep, :] = False
    return ds, deep


def score(det: np.ndarray, genes: list[str], peps: list[str]):
    """det: cells x genes boolean; returns (rule, broad, any_pep) vectors."""
    gi = {g: k for k, g in enumerate(genes)}
    broad = det[:, gi["amon"]] & det[:, gi["svr"]] & det[:, gi["Cadps"]]
    anyp = det[:, [gi[p] for p in peps]].any(1)
    return broad & anyp, broad, anyp


def rows_for(tissue, atlas, stage_labels, det_raw, ds_own, deep_own, ds_common, deep_common,
             genes, peps, n_umi, target_own, out):
    """Append one row per stage (plus "all") with raw and depth-matched rule fractions to `out`."""
    rule_raw, broad_raw, pep_raw = score(det_raw, genes, peps)
    rule_own, _, _ = score(ds_own, genes, peps)
    rule_c, _, _ = score(ds_common, genes, peps)
    stages = [("all", np.ones(len(n_umi), bool))] + [(s, stage_labels == s) for s in sorted(set(stage_labels))]
    for s, m in stages:
        if len(stages) > 1 and s != "all" and m.sum() == 0:
            continue
        mo, mc = m & deep_own, m & deep_common
        out.append({"tissue": tissue, "atlas": atlas, "stage": s, "n_cells": int(m.sum()),
                    "med_nUMI": float(np.median(n_umi[m])),
                    "frac_rule_raw": float(rule_raw[m].mean()),
                    "target_own": float(target_own), "n_cells_ds_own": int(mo.sum()),
                    "frac_rule_ds_own": float(rule_own[mo].mean()) if mo.any() else np.nan,
                    "target_common": COMMON_TARGET, "n_cells_ds_common": int(mc.sum()),
                    "frac_rule_ds_1071": float(rule_c[mc].mean()) if mc.any() else np.nan,
                    "frac_broad_raw": float(broad_raw[m].mean()),
                    "frac_peptide_raw": float(pep_raw[m].mean()),
                    "frac_broad_with_peptide": float(rule_raw[m].sum() / max(broad_raw[m].sum(), 1)),
                    # both counts: n_peptide_genes = panel genes RESOLVED in this atlas, n_panel_genes =
                    # the rule's panel size; read the panel size from data/reference/np_gene_panel.csv
                    "n_peptide_genes": len(peps),
                    "n_panel_genes": len(PEPTIDE_GENES)})


def resolve(symbols_available, wanted):  # -> (panel genes found in this atlas, {gene: spelling used})
    """The project gene-symbol rule (build_single_cell_np_tables.resolve_gene_symbols): exact, incl.
    ALIASES, then a unique case-insensitive match; ambiguous and absent genes are named."""
    res = resolve_gene_symbols(wanted, sorted(symbols_available), aliases=ALIASES)
    if res.unresolved or res.ambiguous:
        print(f"  NB the rule runs on {len(res)} of {len(res.how)} panel genes in this atlas",
              flush=True)
    return res.found(), dict(res)


def main() -> None:
    out = []
    # ---------------- brain: Allen per-cell cache -------------------------------------
    ap = os.path.join(cfg_path("allen_root"), "allen_percell_brain.csv.gz")
    pc = pd.read_csv(ap, low_memory=False)
    have = {c[4:] for c in pc.columns if c.startswith("det_")}
    peps, used = resolve(have, PEPTIDE_GENES)
    miss = [m for m in MACHINERY if m not in have]
    if miss:
        sys.exit(f"Allen cache lacks {miss}")
    genes = MACHINERY + peps
    det = np.column_stack([pc[f"det_{used.get(g, g)}"].to_numpy(bool) for g in genes])
    ds = np.column_stack([pc[f"ds_{used.get(g, g)}"].to_numpy(bool) for g in genes])
    dm = pc["depth_matched"].to_numpy(bool)
    n_umi = pc["nUMI"].to_numpy(float)
    t_own = float(np.quantile(n_umi[n_umi > 0], Q))
    print(f"brain: {len(pc):,} cells, {len(peps)} peptide genes, own target {t_own:.0f}", flush=True)
    rows_for("central brain", "Allen et al. 2026 (adult, no KCs)", np.array(["adult"] * len(pc)),
             det, ds, dm, ds, dm, genes, peps, n_umi, t_own, out)

    # ---------------- optic lobe: Kurmangaliyev per-cell cache (counts) -----------------
    op = os.path.join(singlecell_root(), "GSE156455_kurmangaliyev_2020_et_al", "kurmangaliyev_percell_np.csv.gz")
    oc = pd.read_csv(op, low_memory=False)
    oc = oc[oc["class"] == "N"].reset_index(drop=True)
    have = {c[2:] for c in oc.columns if c.startswith("n_")}
    peps, used = resolve(have, PEPTIDE_GENES)
    genes = MACHINERY + peps
    counts = np.column_stack([oc[f"n_{used.get(g, g)}"].to_numpy(np.int64) for g in genes])
    n_umi = oc["nUMI"].to_numpy(float)
    t_own = float(np.quantile(n_umi[n_umi > 0], Q))
    ds_own, deep_own = thin(counts, n_umi, t_own)
    ds_c, deep_c = thin(counts, n_umi, COMMON_TARGET)
    print(f"optic lobe: {len(oc):,} neurons, {len(peps)} peptide genes, own target {t_own:.0f}", flush=True)
    rows_for("optic lobe", "Kurmangaliyev et al. 2020 (pupal, class N)", oc["time"].to_numpy(str),
             counts > 0, ds_own, deep_own, ds_c, deep_c, genes, peps, n_umi, t_own, out)

    # ---------------- cord: Cachero loom, read directly -----------------------------------
    import h5py  # only needed here
    loom = os.path.join(cfg_path("cachero_root"), "VNC.neurons.loom")
    f = h5py.File(loom, "r")
    dec = lambda a: np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a[:]])
    gsym = dec(f["row_attrs"]["Gene"]); ca = f["col_attrs"]
    matur = dec(ca["maturation"]); stage = dec(ca["Stage"]); hemi = dec(ca["hemilineage"])
    n_umi_all = np.asarray(ca["nUMI"][:], float)
    mask = np.array([bool(re.search("mature", m, re.I)) and not re.search("immature", m, re.I) for m in matur])
    mask &= ~np.isin(hemi, ["NA", "nan", "", "Unclassified"])
    sym_index = {s: i for i, s in enumerate(gsym)}
    peps, used = resolve(set(sym_index), PEPTIDE_GENES)
    miss = [m for m in MACHINERY if m not in sym_index]
    if miss:
        sys.exit(f"loom lacks {miss}")
    genes = MACHINERY + peps
    cols = []
    for g in genes:
        i = sym_index[used.get(g, g)]
        cols.append(np.asarray(f["matrix"][i, :])[mask].astype(np.int64))
    counts = np.column_stack(cols)
    n_umi = n_umi_all[mask]
    t_own = float(np.nanquantile(n_umi[n_umi > 0], Q))
    ds_own, deep_own = thin(counts, n_umi, t_own)
    ds_c, deep_c = thin(counts, n_umi, COMMON_TARGET)
    print(f"cord: {mask.sum():,} mature hemilineage-annotated cells, {len(peps)} peptide genes "
          f"(aliases {{ {', '.join(f'{k}->{v}' for k, v in used.items() if k != v)} }}), own target {t_own:.0f}", flush=True)
    rows_for("nerve cord", "Cachero et al. 2026 (pupal, mature)", stage[mask].astype(str),
             counts > 0, ds_own, deep_own, ds_c, deep_c, genes, peps, n_umi, t_own, out)

    df = pd.DataFrame(out)
    outp = os.path.join(REPO, "data", "derived", "single_cell", "np_rich_manuscript_rule.csv")
    df.to_csv(outp, index=False, float_format="%.6g")
    print("wrote", outp)
    print(df[df.stage.isin(["all", "adult"])][["tissue", "n_cells", "med_nUMI", "frac_broad_raw", "frac_peptide_raw",
                                               "frac_rule_raw", "frac_rule_ds_own", "target_own", "frac_rule_ds_1071"]].to_string(index=False))
    print(df[df.tissue != "central brain"][["tissue", "stage", "n_cells", "frac_rule_raw", "frac_rule_ds_1071"]].to_string(index=False))


if __name__ == "__main__":
    main()
