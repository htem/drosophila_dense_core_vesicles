#!/usr/bin/env python3
# =============================================================================
# Helpers for re-testing Croset, Treiber & Waddell 2018 (eLife 34550) neuropeptide
# prevalence in newer atlases: adult central brain (Allen 2026), pupal optic lobe
# (Kurmangaliyev 2020), pupal nerve cord (Cachero 2026).
#
# NOTE: this file defines loaders and statistics only and has no main block; the
# data/derived/croset_*.csv tables listed below are not written by any code here.
# thin() is imported by python/single_cell/trio_np_conjunction.py.
#
# Common depth: all atlases are compared at 1,071 UMI (Allen's 10th percentile, the
# shallowest, so reachable by all). Allen's `ds_` columns are already at that depth;
# optic lobe and cord are binomially thinned from raw counts here. Raw detection
# rates are never compared across atlases. Croset's own depth is unknown, so his
# percentages are compared as a rank order only.
#
# NT association is reported as log2 enrichment over each atlas's own background
# NT composition, not as raw composition (a peptide at background would otherwise
# look cholinergic-preferring where most cells are cholinergic).
#
# Tables listed for this analysis (data/derived/)
#   croset_prevalence_common_depth.csv   claim (ii), Croset's 16 genes
#   croset_prevalence_full_panel.csv     claim (ii), whole curated panel + CG14075 + jeb
#                                        (producer: python/single_cell/croset_prevalence_full_panel.py, which also
#                                        writes the optic and cord panel parquets load_optic/load_cord read)
#   croset_any_peptide_rates.csv         claim (ii), ">=1 detected" canonical vs inclusive
#   croset_nt_association.csv            claim (i)
#   croset_nt_scorecard.csv              claim (i), sub-claims held per region
#   croset_celltype_specificity_*.csv    claim (iii)
#   croset_pn_claim.csv / _tests.csv     claim (iv)
#   croset_glia_dcv.csv / _transcriptome claim (v)
# =============================================================================
import os
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common.dcv_paths import REPO, dcv_path  # noqa: E402
RV = os.path.join(REPO, "data/derived")
SEED = 20260921
TARGET = 1071.0                 # common thinning depth, UMI (Allen 10th percentile)

# Croset Figure 2A panel, in current FlyBase symbols. spab, Nplp1-4, jeb (an Alk ligand)
# and CG14075/Mmt are CONTROLS, not neuropeptides (ASB 2026-09-21): secreted proteins
# with signal peptides. CG14075 appears only in the cord arm.
NP16 = ['sNPF', 'CCHa2', 'Tk', 'spab', 'jeb', 'amn', 'Dh31', 'Nplp1', 'AstA',
        'NPF', 'AstC', 'Dh44', 'Ms', 'Mip', 'Pdf', 'SIFa']
NOT_NP = {'spab', 'Nplp1', 'Nplp2', 'Nplp3', 'Nplp4', 'CG14075', 'jeb'}
ILP = ['Ilp2', 'Ilp3', 'Ilp5', 'Ilp6']
NT3 = ['VAChT', 'VGlut', 'Gad1']
TRIO = ['amon', 'Pal2', '7B2']

CROSET_PCT = {          # as published, midbrain Drop-seq; bands from the text
    'CCHa2': '1-2', 'amn': '1-2', 'NPF': '1-2', 'Mip': '1-2', 'Pdf': '1-2', 'SIFa': '1-2',
    'spab': '20-25', 'sNPF': '20-25', 'Nplp1': '20-25'}


def thin(counts, numi, target=TARGET, seed=SEED):
    """Binomial thinning of an integer count matrix to `target` library size.
    Cells shallower than target are EXCLUDED (second return value), never up-sampled --
    up-sampling a shallow cell would invent detections it cannot support."""
    rng = np.random.default_rng(seed)
    deep = numi >= target
    p = np.where(deep, target / np.maximum(numi, 1.0), 0.0)
    out = rng.binomial(counts, p[:, None])
    out[~deep, :] = 0
    return out > 0, deep


def nt_class(det, cols):
    """Croset's Figure 2A categories from VAChT / VGlut / Gad1 detection. Cells
    positive for more than one marker are `multi`, not silently assigned."""
    ach, glu, gab = (det[:, cols.index(g)] for g in NT3)
    k = ach.astype(int) + glu.astype(int) + gab.astype(int)
    out = np.full(len(k), 'none', dtype=object)
    out[(k == 1) & ach] = 'ACh'
    out[(k == 1) & glu] = 'Glu'
    out[(k == 1) & gab] = 'GABA'
    out[k >= 2] = 'multi'
    return out


def nt_table(det, cols, klass, region, stage, genes):
    """Per gene: prevalence, and the NT composition of the gene-positive cells,
    with log2 enrichment against that dataset's own background composition."""
    bg = pd.Series(klass).value_counts(normalize=True)
    rows = []
    for g in genes:
        if g not in cols:
            continue
        pos = det[:, cols.index(g)]
        n = int(pos.sum())
        r = dict(region=region, stage=stage, gene=g, is_neuropeptide=g not in NOT_NP,
                 n_cells=len(pos), n_pos=n, pct_pos=100.0 * pos.mean())
        comp = pd.Series(klass[pos]).value_counts(normalize=True) if n else pd.Series(dtype=float)
        for cat in ['ACh', 'Glu', 'GABA', 'multi', 'none']:
            f = float(comp.get(cat, 0.0))
            r[f'pct_{cat}'] = 100.0 * f
            r[f'pct_{cat}_background'] = 100.0 * float(bg.get(cat, 0.0))
            r[f'log2_enrich_{cat}'] = (np.log2(f / bg[cat]) if (f > 0 and bg.get(cat, 0) > 0)
                                       else (-np.inf if bg.get(cat, 0) > 0 else np.nan))
        rows.append(r)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# 1. ADULT CENTRAL BRAIN -- Allen et al. 2026 (GSE296540) cached per-cell calls
# (`ds_` = thinned to 1,071 UMI, `det_` = raw). NB GSE298900 (Elkahlah) is PUPAL,
# not adult, so it is not used here.
# ---------------------------------------------------------------------------
def load_brain():
    """Depth-matched central-brain cells -> (table, thinned det, raw det, genes, missing genes)."""
    p = os.path.join(dcv_path("allen_root"), "allen_percell_brain.csv.gz")
    panel = NP16 + ILP + NT3 + TRIO
    need = ['cell_id', 'nUMI', 'tissue', 'experiment', 'depth_matched']
    need += [f'ds_{g}' for g in panel] + [f'det_{g}' for g in panel]
    head = pd.read_csv(p, nrows=1)
    need = [c for c in need if c in head.columns]
    d = pd.read_csv(p, usecols=need)
    missing = [g for g in panel if f'ds_{g}' not in d.columns]
    d = d[(d.depth_matched) & (d.tissue == 'central_brain')].reset_index(drop=True)
    cols = [g for g in panel if f'ds_{g}' in d.columns]
    det = d[[f'ds_{g}' for g in cols]].to_numpy(bool)
    raw = d[[f'det_{g}' for g in cols]].to_numpy(bool)
    return d, det, raw, cols, missing


# ---------------------------------------------------------------------------
# 2. PUPAL OPTIC LOBE -- Kurmangaliyev et al. 2020 (GSE156455) raw counts (the cached
# panel lacks NT markers and is thinned to a different depth).
# ---------------------------------------------------------------------------
def load_optic(panel_parquet='/tmp/optic/optic_panel_full.parquet'):
    """Raw-count panel parquet -> (table + `deep` flag, thinned det, raw det, genes)."""
    opt = pd.read_parquet(panel_parquet)
    panel = [g for g in NP16 + ILP + NT3 + TRIO + ['repo', 'nrv2'] if g in opt.columns]
    det, deep = thin(opt[panel].to_numpy(np.int64), opt.nUMI.to_numpy(float))
    return opt.assign(deep=deep), det, (opt[panel].to_numpy() > 0), panel


# ---------------------------------------------------------------------------
# 3. PUPAL NERVE CORD -- Cachero et al. 2026 VNC.neurons.loom, raw counts
# ---------------------------------------------------------------------------
def load_cord(panel_parquet='/tmp/cord_panel_full.parquet'):
    """As load_optic, for the nerve cord."""
    cord = pd.read_parquet(panel_parquet)
    panel = [g for g in NP16 + ILP + NT3 + TRIO if g in cord.columns]
    det, deep = thin(cord[panel].to_numpy(np.int64), cord.nUMI.to_numpy(float))
    return cord.assign(deep=deep), det, (cord[panel].to_numpy() > 0), panel
