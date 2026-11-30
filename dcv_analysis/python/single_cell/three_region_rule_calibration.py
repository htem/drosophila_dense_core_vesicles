#!/usr/bin/env python3
"""Calibrate per-CELL peptidergic rules from single-cell data against connectome DCV-rich rates,
in three regions: nerve cord, central brain and optic lobe (figure 2/3 rule panels).

Threshold: ONE global cut per (region, score), RATE-MATCHED to call the same fraction of cells as
that region's connectome calls DCV-rich (an error-minimising cut collapsed at low base rates).
Because the level is matched by construction, only the ORDERING across populations (Spearman) is
a test; MAE is reported for completeness.

Two analyses:
  1. Per-region fits (three_region_rule_calibration.csv): each scored gene gets its own cut in
     each region -- "could a rule exist here?", a comparison between genes.
  2. Cord-fitted rule transferred unchanged to brain and optic lobe (cord_rule_transfer.csv),
     raw cp10k and after thinning every arm to one common depth (the 10th-percentile nUMI of the
     shallowest arm). At that depth a rate-matched cut is ~0, so the rule becomes detection.
     A cord cut is applied only to arms on cp10k; any other scale is REFUSED, never rescaled.

Rules (constants below):
  * the processing trio amon (PC2 convertase), 7B2 (its chaperone), Pal2 (amidating enzyme),
    combined as a geometric mean (ASB approved 2026-09-21). A 21,050-gene screen against BANC
    cord hemilineage DCV density put the trio above amon alone and above sparsity-matched random
    three-gene means (data/derived/FIG2A_RULE_GENE_SCREEN.md). Modest margin: two unrelated single
    genes (CtsB1, Sfxn1-3) score about as high. Depth-matched form: ">= 2 of 3 detected".
  * the CHOSEN rule is Nplp1 detection: the trio measures processing
    CAPACITY, which is regionally flat and overcalls the optic lobe; Nplp1, a direct dimm target,
    reports whether the regulated-secretory programme is running and gets the regional level
    right. Nplp1 does NOT mark peptidergic cell types; claim it only for the regional level.
    Trio forms and amon alone are kept as unchosen audit rows.
The cord is the trio's selection set, so only brain and optic lobe are out-of-sample for it.

Ambiguous mappings are pooled on both sides (ASB): a transcriptome cluster naming several
connectome populations (e.g. optic `yDm8,pDm8`) is one unit against their neuron-weighted rate.
The optic overcall is a property of the rule, not of the optic arm's depth (audited 2026-09-21,
data/derived/FIG2A_DEPTH_AND_RULE_AUDIT.md).

Inputs : data/derived/single_cell/population_dcv_rich_fraction.csv        (R/analysis/population_dcv_rich_fraction.R)
         data/single_cell/percell_machinery_brain_optic.csv.gz    (R/analysis/percell_machinery_brain_optic.R)
         <singlecell_root>/cachero_2026_et_al/VNC.neurons.loom     (cord, read for 2 gene rows)
Output : data/derived/single_cell/three_region_rule_calibration.csv     (per-region fits, figure 3d)
         data/derived/single_cell/three_region_rule_predicted_rates.csv (per-population predictions)
         data/derived/single_cell/cord_rule_transfer.csv                (cord-fitted rule applied out, 3e)
Run    : /opt/miniconda3/bin/python3 python/single_cell/three_region_rule_calibration.py
"""
from __future__ import annotations
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import csv
import gzip
import os
import sys
from collections import defaultdict

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from single_cell.build_single_cell_np_tables import resolve_gene_symbols, singlecell_root  # noqa: E402
from hemilineage_dcv_gene_scan import spearman  # noqa: E402

TARGETS = os.path.join(REPO, "data", "derived", "single_cell", "population_dcv_rich_fraction.csv")
PERCELL = os.path.join(REPO, "data", "single_cell", "percell_machinery_brain_optic.csv.gz")
LOOM = os.path.join(singlecell_root(), "cachero_2026_et_al", "VNC.neurons.loom")
OUT = os.path.join(REPO, "data", "derived", "single_cell", "three_region_rule_calibration.csv")
OUT_POP = os.path.join(REPO, "data", "derived", "single_cell", "three_region_rule_predicted_rates.csv")
OUT_TRANSFER = os.path.join(REPO, "data", "derived", "single_cell", "cord_rule_transfer.csv")
# The processing trio, combined as a geometric mean (zero if any member is zero: a cell missing a
# step cannot finish cargo). RULE_GENE (amon) is kept for the amon audit columns and rows.
RULE_GENES = ("amon", "Pal2", "7B2")
RULE_NAME = "amon+Pal2+7B2 (geo. mean)"
RULE_GENE = "amon"
# Depth-matched form of "the trio is detected". Of all 3 / >= 2 of 3 / any of 3 (the rejected
# two go to data/derived/single_cell/trio_rule_forms.csv), ">= 2 of 3" wins: at the common depth each member
# is detected in only 15-30% of cells, so "all 3" compounds dropout (calls ~1% of cord cells vs
# ~19% observed), and "any of 3" is just "any processing gene". It beats amon alone in every region.
TRIO_DETECT_FORM = ">= 2 of 3"
CHOSEN_DETECT_NAME = f"{RULE_NAME} detected [{TRIO_DETECT_FORM}]"

# The CHOSEN rule: Nplp1 detection, the "switch term" (see the
# docstring). Measured (data/derived/fig2a_recipe_regional.csv, _celltype.csv): Nplp1 gets the regional
# level within ~1 point of EM but does not rank cell types; the trio ranks cell types but misses
# the regional level by ~10 points. Conjunctions (Nplp1 AND trio) collapse under dropout, and a
# graded four-gene score was worse than Nplp1 alone.
SWITCH_GENE = "Nplp1"
CHOSEN_SWITCH_NAME = f"{SWITCH_GENE} detected"
# One DCV-rich rate per region, written by R/analysis/population_dcv_rich_fraction.R. Read it,
# never type it.
REGION_RATES = os.path.join(REPO, "data", "derived", "single_cell", "dcv_rich_region_rates.csv")
OUT_FORMS = os.path.join(REPO, "data/derived", "single_cell/trio_rule_forms.csv")


def load_region_rates(dataset="BANC"):
    """region key -> the connectome's per-neuron DCV-rich rate for the whole region.

    BANC by default (ASB, 2026-09-21): the only connectome with all three regions, so they share
    one threshold. Returns {} if the file is absent; `observed_region_rate` then stays blank.
    """
    if not os.path.exists(REGION_RATES):
        print(f"WARNING: {REGION_RATES} absent -- `observed_region_rate` will be BLANK. Run "
              f"Rscript R/analysis/population_dcv_rich_fraction.R", file=sys.stderr)
        return {}
    return {r["region"]: float(r["frac_rich"]) for r in csv.DictReader(open(REGION_RATES))
            if r["dataset"] == dataset}


def geo_mean(vectors):
    """Geometric mean of non-negative cp10k vectors, zero wherever any member is zero.

    Not the log1p-smoothed form, which would give a cell with no 7B2 read a non-zero score.
    """
    v = np.maximum(np.nan_to_num(np.asarray(vectors, float)), 0.0)
    if not v.shape[0]:
        return v
    with np.errstate(divide="ignore", invalid="ignore"):
        g = np.exp(np.log(np.where(v > 0, v, np.nan)).mean(axis=0))
    return np.nan_to_num(g, nan=0.0)   # any member zero -> score zero, not NaN

SCAN_SRC = os.path.join(REPO, "data", "derived", "single_cell", "hemilineage_dcv_gene_scan.csv")
MIN_CELLS = 20


def load_targets():
    """{region: {population: (connectome DCV-rich fraction, n neurons)}}."""
    t = defaultdict(dict)      # region -> population -> (frac_rich, n)
    for r in csv.DictReader(open(TARGETS)):
        t[r["region"]][r["population"]] = (float(r["frac_rich"]), float(r["n"]))
    return t


CORD_CACHE = os.path.join(REPO, "data", "single_cell", "cord_percell_scored_genes.csv.gz")


def cord_cells(genes=("amon", "Pal2")):
    """Per-gene cp10k per mature cord cell, with its hemilineage. CACHED.

    Reading genes from the chunked loom is slow, so cp10k is cached in CORD_CACHE and rebuilt
    (one sequential pass) whenever the cache lacks a requested gene.
    """
    if os.path.exists(CORD_CACHE):
        hl, out, have = [], {}, None
        with gzip.open(CORD_CACHE, "rt") as fh:
            rd = csv.DictReader(fh)
            cols = [c for c in (rd.fieldnames or []) if c != "hemilineage"]
            if set(genes) <= set(cols):
                for g in genes:
                    out[g] = []
                for r in rd:
                    hl.append(r["hemilineage"])
                    for g in genes:
                        out[g].append(float(r[g]))
                print(f"  cord: {len(hl):,} cells from cache {os.path.basename(CORD_CACHE)}")
                return np.array(hl), {g: np.asarray(v, float) for g, v in out.items()}
            print(f"  cord cache lacks {sorted(set(genes) - set(cols))[:4]}... -- REBUILDING it "
                  f"(one slow pass), not falling back to a partial gene set", flush=True)
    import h5py
    f = h5py.File(LOOM, "r")
    # `all_genes`, NOT `genes`: reusing the parameter name once cached every gene (a 325 MB file)
    all_genes = [g.decode() for g in f["row_attrs"]["Gene"][:]]
    gi = {g: i for i, g in enumerate(all_genes)}
    hl = np.array([h.decode() for h in f["col_attrs"]["hemilineage"][:]])
    mat = np.array([m.decode() for m in f["col_attrs"]["maturation"][:]])
    numi = np.asarray(f["col_attrs"]["nUMI"][:], float)
    sel = (mat == "mature") & (numi > 0)
    nu = numi[sel]
    # one sequential pass over the matrix, keeping the wanted rows (touches each chunk once)
    # The project gene-symbol rule (exact, then a unique case-insensitive match); genes that do not
    # resolve are named by the resolver and SKIPPED, not zero-filled. Keyed by OUR spelling.
    want = {i: g for g, i in resolve_gene_symbols(list(genes), all_genes,
                                                  context="Cachero VNC loom").index.items()}
    out, M, BL = {}, f["matrix"], 512
    n_rows = M.shape[0]
    for start in range(0, n_rows, BL):
        stop = min(start + BL, n_rows)
        hits = [i for i in want if start <= i < stop]
        if not hits:
            continue
        blk = M[start:stop, :]
        for i in hits:
            out[want[i]] = blk[i - start][sel] / nu * 1e4
        print(f"    cord pass {stop:,}/{n_rows:,} ({len(out)}/{len(want)} genes)", flush=True)
        if len(out) == len(want):
            break
    hl_s = hl[sel]
    os.makedirs(os.path.dirname(CORD_CACHE), exist_ok=True)
    with gzip.open(CORD_CACHE, "wt", newline="") as fh:
        w = csv.writer(fh)
        gs = sorted(out)
        w.writerow(["hemilineage"] + gs)
        for j in range(len(hl_s)):
            w.writerow([hl_s[j]] + [round(float(out[g][j]), 5) for g in gs])
    print(f"  cord: cached {len(hl_s):,} cells x {len(gs)} genes -> {CORD_CACHE}", flush=True)
    return hl_s, out


def cord_numi():
    """nUMI for the same mature cells `cord_cells` returns, in the same order.

    Needed for depth matching: a cp10k cut is not depth-neutral (one read is 1e4 / nUMI cp10k).
    Read from CORD_CACHE when it carries nUMI (the same rows `cord_cells` read, so they align by
    construction, and it works where the loom is absent, as on O2); otherwise a column attribute
    of the loom, with the same selection as `cord_cells`.
    """
    if os.path.exists(CORD_CACHE):
        with gzip.open(CORD_CACHE, "rt") as fh:
            rd = csv.DictReader(fh)
            if "nUMI" in (rd.fieldnames or []):
                print(f"  cord: nUMI from cache {os.path.basename(CORD_CACHE)}, not the loom")
                return np.array([float(r["nUMI"]) for r in rd])
    print(f"  cord: {os.path.basename(CORD_CACHE)} has no nUMI; reading the loom", flush=True)
    import h5py
    f = h5py.File(LOOM, "r")
    mat = np.array([m.decode() for m in f["col_attrs"]["maturation"][:]])
    numi = np.asarray(f["col_attrs"]["nUMI"][:], float)
    return numi[(mat == "mature") & (numi > 0)]


def thin(counts, numi, target, rng):
    """Binomial thinning to a common depth. Cells too shallow are EXCLUDED, never zeroed.

    Zeroing a shallow cell would count it as a negative. Returns (thinned_counts, kept_mask).
    """
    keep = numi >= target
    p = np.where(keep, target / np.maximum(numi, 1), 0.0)
    return rng.binomial(np.rint(counts).astype(np.int64), p), keep


def _fisher_ci(r, n, z=1.96):
    """95% interval for a Spearman rho via Fisher z; n is the number of POPULATIONS, not cells."""
    import math
    if not np.isfinite(r) or n is None or n < 5 or abs(r) >= 1:
        return ("", "")
    se = 1.0 / math.sqrt(n - 3)
    lo, hi = math.tanh(math.atanh(r) - z * se), math.tanh(math.atanh(r) + z * se)
    return (round(lo, 4), round(hi, 4))


def top_correlates(limit_gene="amon", max_q=0.05):
    """The genes the FAMILY-WISE test establishes, plus the curated candidates for the rule.

    The genes are not independent, so BH is anticonservative for this family; selection is
      * every gene clearing the FAMILY-WISE bar (`clears_fwer_05`, from
        python/single_cell/hemilineage_dcv_gene_scan.py) with rho at or above `limit_gene`'s, plus
      * the curated rule candidates amon, Pal2 and 7B2, shown even though they do not clear it.
    Falls back, with a warning, to BH if the scan lacks `clears_fwer_05`.
    """
    rows = list(csv.DictReader(open(SCAN_SRC)))
    lim = [r for r in rows if r["gene"] == limit_gene]
    if not lim:
        print(f"WARNING: {limit_gene} absent from {SCAN_SRC} -- gene list falls back to "
              f"amon/Pal2 only, NOT silently to all genes", file=sys.stderr)
        return ["amon", "Pal2"]
    rho_key = "rho_dcv_density" if "rho_dcv_density" in rows[0] else "rho_dcv_count"
    a = float(lim[0][rho_key])
    curated = [g for g in (limit_gene, "Pal2", "7B2") if any(r["gene"] == g for r in rows)]
    if "clears_fwer_05" in rows[0]:
        keep = [r for r in rows if r.get("clears_fwer_05") == "True" and float(r[rho_key]) >= a]
    else:
        print(f"WARNING: {SCAN_SRC} has no `clears_fwer_05` column -- selecting on BH, which was "
              f"measured as anticonservative by thirteenfold for this family. Re-run "
              f"python/single_cell/hemilineage_dcv_gene_scan.py.", file=sys.stderr)
        keep = [r for r in rows if float(r[rho_key]) >= a
                and r["q_BH"] not in ("", None) and float(r["q_BH"]) < max_q]
    keep.sort(key=lambda r: -float(r[rho_key]))
    out = [r["gene"] for r in keep]
    for g in curated:
        if g not in out:
            out.append(g)
    return out


# The optic arm pools pupal stages 24-96 h. OPTIC_STAGE=96h (etc.) restricts it to one stage via
# GSE156455's `time` joined on barcode; unset, nothing changes. Callers recompute their nulls on
# the cells given, so compare a stage result against its own floor, not the pooled one.
OPTIC_STAGE = os.environ.get("OPTIC_STAGE", "").strip()
_STAGE_OF = None


def _stage_of_barcode():
    """barcode -> pupal stage, from GSE156455's metadata. Loaded once, only when asked."""
    global _STAGE_OF
    if _STAGE_OF is None:
        p = os.path.join(singlecell_root(), "GSE156455_kurmangaliyev_2020_et_al",
                         "GSE156455_metadata_main.tsv.gz")
        if not os.path.exists(p):
            sys.exit(f"OPTIC_STAGE={OPTIC_STAGE} was requested but {p} is ABSENT. REFUSING to "
                     "fall back to the pooled cells: that would answer the pooled question under "
                     "a name that says otherwise.")
        m = {}
        with gzip.open(p, "rt") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                m[r["barcode"]] = r["time"]
        _STAGE_OF = m
    return _STAGE_OF


def brain_optic_cells(genes):
    """Per-cell population labels, gene values, normalization and nUMI for brain and optic arms."""
    pops = {"central brain": [], "optic lobe": []}
    vals = {"central brain": defaultdict(list), "optic lobe": defaultdict(list)}
    # each arm's normalisation is read from the file; only cp10k arms can take the cord cut
    norms = {}
    numi = {"central brain": [], "optic lobe": []}
    have = None
    _kept_seen = [0, 0]
    with gzip.open(PERCELL, "rt") as fh:
        for r in csv.DictReader(fh):
            reg = r["region"]
            if OPTIC_STAGE and reg == "optic lobe":
                _kept_seen[0] += 1
                if _stage_of_barcode().get(r["cell"]) != OPTIC_STAGE:
                    continue
                _kept_seen[1] += 1
            norms.setdefault(reg, r.get("normalisation", "unknown"))
            if have is None:
                have = [g for g in genes if g in r]
                miss = [g for g in genes if g not in r]
                if miss:
                    print(f"  brain/optic per-cell table lacks {len(miss)} of {len(genes)} genes "
                          f"({', '.join(miss[:6])}{'...' if len(miss) > 6 else ''}) -- those are "
                          f"SCORED IN THE CORD ONLY, not silently dropped", file=sys.stderr)
            pops[reg].append(r["population"])
            _n = r.get("nUMI", "")
            numi[reg].append(float(_n) if _n not in ("", "NA") else np.nan)
            for g in have:
                v = r.get(g, "")
                vals[reg][g].append(float(v) if v not in ("", "NA") else 0.0)
    if OPTIC_STAGE:
        # report what the stage filter dropped
        print(f"  OPTIC_STAGE={OPTIC_STAGE}: kept {_kept_seen[1]:,} of {_kept_seen[0]:,} optic "
              f"cells ({100 * _kept_seen[1] / max(1, _kept_seen[0]):.1f}%); the central brain arm "
              "is UNTOUCHED", file=sys.stderr)
        if _kept_seen[1] == 0:
            sys.exit(f"OPTIC_STAGE={OPTIC_STAGE} matched NO optic cell -- check the spelling "
                     "against GSE156455's `time` values (24h 36h 48h 60h 72h 84h 96h).")
    return pops, vals, norms, numi


def resolve(pop_names, targets_for_region):
    """Map each cell's population label to a unit that has a target, pooling both sides.

    Returns unit_of_label, and unit -> (target_frac, weight_n).
    """
    unit_of, unit_target = {}, {}
    tgt = targets_for_region
    for lab in set(pop_names):
        if lab in tgt:
            unit_of[lab] = lab
            unit_target[lab] = tgt[lab]
            continue
        if "," in lab:
            parts = [p.strip() for p in lab.split(",")]
            have = [p for p in parts if p in tgt]
            if have:
                # pool BOTH sides: the cluster's cells against the neuron-weighted mean rate
                u = "+".join(sorted(have))
                ns = np.array([tgt[p][1] for p in have], float)
                fr = np.array([tgt[p][0] for p in have], float)
                unit_of[lab] = u
                unit_target[u] = (float((fr * ns).sum() / ns.sum()), float(ns.sum()))
    return unit_of, unit_target


def calibrate(score, blk, n_units, target):
    """Rate-matched cut on per-cell `score`; returns cut, MAE, rho, n units, predicted and observed
    per-unit rates, a degeneracy flag and its inputs (sd predicted, sd observed, zero share)."""
    counts = np.bincount(blk, minlength=n_units).astype(float)
    ok = counts > 0

    def rates(t):
        hit = (score > t).astype(float)
        return np.bincount(blk, weights=hit, minlength=n_units)[ok] / counts[ok]

    tt = target[ok]
    # Rate-matched cut (ASB, 2026-09-09): call the same overall fraction the connectome calls.
    # An error-minimising cut at a low base rate predicted zero for most optic populations.
    bt = float(np.quantile(score, 1.0 - float(tt.mean()))) if score.size else 0.0
    pred = rates(bt)
    be = float(np.abs(pred - tt).mean())
    # Degenerate prediction: a near-constant predicted vector makes rho noise; flag it so panels
    # can refuse to draw it.
    sd_p, sd_o = float(np.std(pred)), float(np.std(tt))
    zero_frac = float((pred <= 0).mean())
    degenerate = (sd_o > 0 and sd_p < 0.1 * sd_o) or zero_frac > 0.5
    return bt, be, spearman(pred, tt), int(ok.sum()), pred, tt, degenerate, sd_p, sd_o, zero_frac


def main() -> int:
    tg = load_targets()
    rows, pop_rows = [], []
    print("ONE global threshold per (region, score). Thresholds are NOT comparable between")
    print("regions -- cord/optic are cp10k, brain is the Seurat data layer.\n")

    genes = top_correlates()
    print(f"scoring {len(genes)} gene(s): {', '.join(genes)}\n")
    arms, fitted, norms = {}, {}, {"nerve cord": "cp10k"}
    numi_of = {}
    if os.path.exists(LOOM) or os.path.exists(CORD_CACHE):
        if not os.path.exists(LOOM):
            print(f"NOTE: {LOOM} absent; the cord arm reads {CORD_CACHE} alone, and stops if that "
                  "lacks a scored gene", file=sys.stderr)
        hl, g = cord_cells(genes)
        arms["nerve cord"] = (hl, g)
        cn = cord_numi()
        if len(cn) == len(hl):
            numi_of["nerve cord"] = cn
        else:
            print(f"  cord nUMI has {len(cn):,} entries against {len(hl):,} cells -- NOT attached, "
                  f"so the cord is left out of the depth-matched arm rather than misaligned",
                  file=sys.stderr)
    else:
        print("WARNING: loom absent -- CORD ARM MISSING, not substituted", file=sys.stderr)
    if os.path.exists(PERCELL):
        pops, vals, bo_norms, bo_numi = brain_optic_cells(genes)
        norms.update(bo_norms)
        for _r, _v in bo_numi.items():
            if _v:
                numi_of[_r] = np.asarray(_v, float)
        for reg in ("central brain", "optic lobe"):
            if pops[reg]:
                arms[reg] = (np.array(pops[reg]),
                             {k: np.asarray(v, float) for k, v in vals[reg].items()})
    else:
        print("WARNING: per-cell brain/optic table absent -- THOSE ARMS MISSING", file=sys.stderr)

    for reg, (labels, gv) in arms.items():
        unit_of, unit_target = resolve(labels, tg.get(reg, {}))
        keep = np.array([lab in unit_of for lab in labels])
        if keep.sum() == 0:
            print(f"{reg}: NO population joins the connectome targets -- arm skipped")
            continue
        units = sorted(unit_target)
        ui = {u: i for i, u in enumerate(units)}
        blk_all = np.array([ui[unit_of[lab]] for lab in labels[keep]])
        cnt = np.bincount(blk_all, minlength=len(units))
        big = {i for i, c in enumerate(cnt) if c >= MIN_CELLS}
        keep2 = np.array([b in big for b in blk_all])
        remap = {old: k for k, old in enumerate(sorted(big))}
        blk = np.array([remap[b] for b in blk_all[keep2]])
        units_k = [units[i] for i in sorted(big)]
        target = np.array([unit_target[u][0] for u in units_k])
        print(f"{reg}: {int(keep2.sum()):,} cells in {len(units_k)} populations "
              f"(>= {MIN_CELLS} cells and a connectome target); observed DCV-rich "
              f"{100*target.min():.1f}%-{100*target.max():.1f}%")

        # scores: every single gene, plus ONE composite (the trio), so members sit beside it
        cands = {g: np.nan_to_num(v[keep][keep2]) for g, v in gv.items()}
        if all(g in cands for g in RULE_GENES):
            cands[RULE_NAME] = geo_mean([cands[g] for g in RULE_GENES])
        else:
            print(f"  {reg}: trio needs {sorted(set(RULE_GENES) - set(cands))} which this arm "
                  f"lacks -- the composite is OMITTED here, not built from a subset",
                  file=sys.stderr)
        cnt_k = np.bincount(blk, minlength=len(units_k)).astype(float)
        # per-population mean expression, used for each gene's correlation with reference scores
        # (does a gene predict DCV load on its own, or because it travels with the rule genes?)
        ok_k = cnt_k > 0
        pop_mean = {g: (np.bincount(blk, weights=sc, minlength=len(units_k))[ok_k]
                        / cnt_k[ok_k]) for g, sc in cands.items()}
        amon_mean = pop_mean.get(RULE_GENE)
        if amon_mean is None:
            print(f"  {reg}: {RULE_GENE} absent -- the vs-{RULE_GENE} bar is OMITTED for this "
                  f"arm, not filled with another gene", file=sys.stderr)
        # Reference columns, each a Spearman of the gene's population means against:
        #   rho_vs_switch      Nplp1's population means (the column panel (e) draws; ASB 2026-09-28)
        #   rho_vs_rule_score  the trio score's population means (like for like)
        #   rho_vs_rule_call   share of cells with >= 2 of 3 trio genes, at NATIVE depth (audit only)
        #   rho_vs_rule_gene   amon's population means (audit)
        switch_mean = pop_mean.get(SWITCH_GENE)
        if switch_mean is None:
            print(f"  {reg}: {SWITCH_GENE} absent -- the vs-switch bar is OMITTED for this arm, "
                  f"not filled with a machinery gene", file=sys.stderr)
        rule_mean = pop_mean.get(RULE_NAME)
        if rule_mean is None:
            print(f"  {reg}: {RULE_NAME} absent -- the vs-rule bar is OMITTED for this arm, "
                  f"not filled with a single gene", file=sys.stderr)
        if all(g in cands for g in RULE_GENES):
            _k = np.sum([cands[g] > 0 for g in RULE_GENES], axis=0)
            rule_call = (np.bincount(blk, weights=(_k >= 2).astype(float),
                                     minlength=len(units_k))[ok_k] / cnt_k[ok_k])
        else:
            rule_call = None
        # cell mask: anything joined to these scores later (e.g. nUMI) must be subset the same way
        _cellmask = np.zeros(len(labels), bool)
        _idx = np.flatnonzero(keep)[keep2]
        _cellmask[_idx] = True
        # `target_n` = connectome neuron count behind each observed rate (for neuron-weighted levels)
        fitted[reg] = {"blk": blk, "units_k": units_k, "target": target,
                       "target_n": np.array([unit_target[u][1] for u in units_k], float),
                       "cands": cands, "cnt_k": cnt_k, "n_cells": int(keep2.sum()),
                       "cellmask": _cellmask}
        for nm, sc in cands.items():
            t, mae, rho, nu, pred, tt, degen, sd_p, sd_o, zf = calibrate(
                sc, blk, len(units_k), target)
            # per-population predictions, so the alignment can be DRAWN and not just summarised
            for u, pr, ob, nc in zip(units_k, pred, tt, cnt_k):
                pop_rows.append({"region": reg, "score": nm, "population": u,
                                 "n_cells": int(nc),
                                 "predicted_frac": round(float(pr), 5),
                                 "observed_frac_rich": round(float(ob), 5)})
            rows.append({"region": reg, "score": nm, "n_populations": nu,
                         "n_cells": int(keep2.sum()),
                         "threshold": round(t, 6), "mean_abs_error": round(mae, 5),
                         "rho_pred_vs_observed": round(rho, 4),
                         "called_frac_overall": round(float((sc > t).mean()), 5),
                         "observed_frac_pooled": round(float(tt.mean()), 5),
                         "degenerate": degen,
                         "sd_predicted": round(sd_p, 5), "sd_observed": round(sd_o, 5),
                         "frac_populations_predicted_zero": round(zf, 4),
                         # share of cells with any read: a gene seen in few cells cannot be
                         # thresholded to call the region's DCV-rich fraction
                         "detection_frac": round(float((sc > 0).mean()), 5),
                         # Fisher-z 95% band on rho; wide at 20-48 populations
                         "rho_lo": _fisher_ci(rho, nu)[0],
                         "rho_hi": _fisher_ci(rho, nu)[1],
                         # reference columns (see above); each is 1.0 on its own row, which
                         # the panel marks rather than draws
                         "rho_vs_rule_gene": ("" if amon_mean is None else
                                              round(spearman(pop_mean[nm], amon_mean), 4)),
                         "rho_vs_rule_score": ("" if rule_mean is None else
                                               round(spearman(pop_mean[nm], rule_mean), 4)),
                         "rho_vs_rule_call": ("" if rule_call is None else
                                              round(spearman(pop_mean[nm], rule_call), 4)),
                         "rho_vs_switch": ("" if switch_mean is None else
                                           round(spearman(pop_mean[nm], switch_mean), 4))})
            flag = "  <-- DEGENERATE, rho not meaningful" if degen else ""
            print("    rho %+.3f  MAE %.3f  calls %5.1f%%  (observed mean %5.1f%%)  %s%s"
                  % (rho, mae, 100 * (sc > t).mean(), 100 * tt.mean(), nm, flag))

    # ---- the rule fitted on the CORD ALONE, then applied unchanged elsewhere (ASB, 2026-09-09) --
    # One cord cut, applied to brain and optic lobe. The trio was selected on the cord, so the
    # cord row is not independent evidence (`selection_region`); amon alone is an audit row.
    transfer_rows, form_rows = [], []
    region_rate = load_region_rates()

    def _key(reg):
        return {"nerve cord": "ventral_nerve_cord", "central brain": "central_brain",
                "optic lobe": "optic_lobe"}.get(reg, reg)

    def _row(name, kind, fit_reg, thresh, reg, norm, f, hit, keep_mask=None):
        """One transfer row: predicted vs observed for `hit` (a per-cell 0/1 call).

        Levels written:
          predicted_frac_pooled        unweighted mean of per-population predicted rates
          predicted_frac_cellweighted  fraction of CELLS called (the transcriptome bar)
          observed_frac_pooled         unweighted mean of connectome targets (rho/MAE use these)
          observed_frac_neuronweighted the same weighted by connectome neurons
          observed_region_rate         the whole region's DCV-rich rate (the EM bar)
        """
        b = f["blk"] if keep_mask is None else f["blk"][keep_mask]
        c = np.bincount(b, minlength=len(f["units_k"])).astype(float)
        o = c > 0
        pred = np.bincount(b, weights=hit, minlength=len(f["units_k"]))[o] / c[o]
        obs, obs_n = f["target"][o], f["target_n"][o]
        rho = spearman(pred, obs)
        mae = float(np.abs(pred - obs).mean())
        return {"rule_gene": name, "rule_kind": kind, "fit_region": fit_reg,
                "threshold": round(float(thresh), 6), "apply_region": reg,
                "normalisation": norm, "transferable": True,
                "chosen": name == RULE_NAME or name == CHOSEN_DETECT_NAME,
                "selection_region": "nerve cord",
                "n_populations": int(o.sum()),
                "n_cells": int(len(b)),
                "predicted_frac_pooled": round(float(pred.mean()), 5),
                "predicted_frac_cellweighted": round(float(np.mean(hit)), 5),
                "observed_frac_pooled": round(float(obs.mean()), 5),
                "observed_frac_neuronweighted": round(
                    float((obs * obs_n).sum() / obs_n.sum()), 5),
                "observed_region_rate": (round(region_rate[_key(reg)], 5)
                                         if _key(reg) in region_rate else ""),
                "rho_pred_vs_observed": round(rho, 4),
                "mean_abs_error": round(mae, 5)}, pred, obs, rho, mae

    cf = fitted.get("nerve cord", {})
    if RULE_NAME in cf.get("cands", {}):
        # ---- raw cp10k, rate-matched cut fitted on the cord -----------------------------
        for nm in (RULE_NAME, RULE_GENE):
            if nm not in cf["cands"]:
                continue
            t_cord = calibrate(cf["cands"][nm], cf["blk"], len(cf["units_k"]),
                               cf["target"])[0]
            print(f"\nRULE: {nm} > {t_cord:.4f} cp10k, fitted on the NERVE CORD alone "
                  f"({len(cf['units_k'])} hemilineages). Applying that same cut to every arm:")
            for reg, f in fitted.items():
                if nm not in f["cands"]:
                    print(f"  {reg}: {nm} ABSENT from this arm -- transfer not attempted",
                          file=sys.stderr)
                    continue
                if norms.get(reg) != "cp10k":
                    # refused, never rescaled: a cut means nothing on another scale
                    print(f"  {reg}: on `{norms.get(reg)}`, NOT cp10k -- the cord threshold is "
                          f"REFUSED for this arm rather than rescaled", file=sys.stderr)
                    continue
                r, pred, obs, rho, mae = _row(nm, "raw cp10k", "nerve cord", t_cord, reg,
                                              norms.get(reg, "cp10k"), f,
                                              (f["cands"][nm] > t_cord).astype(float))
                transfer_rows.append(r)
                print(f"  {reg:<14s} calls {100*pred.mean():5.1f}%  observed "
                      f"{100*obs.mean():5.1f}%  rho {rho:+.3f}  MAE {mae:.3f}  "
                      f"({r['n_populations']} populations)")

        # ---- the same transfer, DEPTH-MATCHED ----------------------------------------------
        # Raw cp10k cuts are depth-dependent (one read clears the cut in shallow optic cells but
        # not in deep cord cells), so every arm is thinned to one common depth first. Raw rows
        # are kept beside these so the artefact stays visible.
        usable = {r: numi_of[r] for r in fitted if r in numi_of
                  and np.isfinite(numi_of[r]).all() and numi_of[r].size}
        if len(usable) < 2:
            print("  DEPTH MATCHING SKIPPED: nUMI available for "
                  f"{sorted(usable)} only, and a common depth needs at least two arms. The raw "
                  f"rows above are NOT depth-matched and must not be compared between atlases.",
                  file=sys.stderr)
        else:
            depth = float(min(np.quantile(v[fitted[r]["cellmask"]], 0.10)
                              for r, v in usable.items()))
            rng = np.random.default_rng(1)
            print(f"\nDEPTH-MATCHED to {depth:,.0f} UMI (the 10th percentile of the shallowest "
                  f"arm). Per-gene thinned DETECTION, then the trio combined:")
            # at the common depth a rate-matched cut is ~0 cp10k, so the rule is ">= 1 read"
            det, ds_keep = {}, {}
            for reg, nm_all in usable.items():
                f = fitted[reg]
                nm = nm_all[f["cellmask"]]
                if nm.size != f["cands"][RULE_GENE].size:
                    print(f"  {reg}: nUMI subsets to {nm.size:,} against "
                          f"{f['cands'][RULE_GENE].size:,} scores -- OMITTED from the "
                          f"depth-matched arm rather than misaligned", file=sys.stderr)
                    continue
                d, kp = {}, None
                for g in RULE_GENES:
                    # counts = cp10k x nUMI / 1e4 must be integral; if not, the values and nUMI
                    # are on different footings and thinning them would be meaningless
                    raw = f["cands"][g] * nm / 1e4
                    resid = float(np.max(np.abs(raw - np.rint(raw)))) if raw.size else 0.0
                    assert resid < 1e-3, (
                        f"{reg}/{g}: cp10k x nUMI does not reconstruct integer counts "
                        f"(max residual {resid:.3g}). The arm's values and its nUMI column "
                        f"are on different footings, so thinning them is meaningless.")
                    th, kp = thin(np.rint(raw), nm, depth, rng)
                    d[g] = th > 0
                det[reg], ds_keep[reg] = d, kp
                # print the realised depth, to check the arm really reached it
                print(f"  {reg:<14s} thinned {int(kp.sum()):,}/{nm.size:,} cells; "
                      f"median nUMI {np.median(nm):,.0f} before, {depth:,.0f} after")
            # three forms of "the trio is detected" (see TRIO_DETECT_FORM); "all 3" equals the
            # geometric mean > 0, asserted below
            FORMS = {"all 3": lambda d: np.all([d[g] for g in RULE_GENES], axis=0),
                     ">= 2 of 3": lambda d: np.sum([d[g] for g in RULE_GENES], axis=0) >= 2,
                     "any of 3": lambda d: np.any([d[g] for g in RULE_GENES], axis=0)}
            for reg in ("nerve cord", "central brain", "optic lobe"):
                if reg not in det:
                    print(f"  {reg:<14s} no nUMI -- OMITTED from the depth-matched arm",
                          file=sys.stderr)
                    continue
                f, k, d = fitted[reg], ds_keep[reg], det[reg]
                # the geometric mean of the thinned cp10k, thresholded at zero, IS "all 3"
                gm = geo_mean([np.where(d[g], 1.0, 0.0) for g in RULE_GENES])
                assert np.array_equal(gm > 0, FORMS["all 3"](d)), \
                    "geometric mean > 0 must equal all-three-detected"
                for form, fn in FORMS.items():
                    hit = fn(d)[k].astype(float)
                    nm_row = f"{RULE_NAME} detected [{form}]"
                    r, pred, obs, rho, mae = _row(
                        nm_row, f"depth-matched detection ({form})", "none", 0.0, reg,
                        f"thinned to {depth:.0f} UMI", f, hit, keep_mask=k)
                    # every trio form is an unchosen audit row; the chosen rule is the switch term
                    r["chosen"] = False
                    if form == TRIO_DETECT_FORM:
                        r["rule_gene"] = CHOSEN_DETECT_NAME
                        transfer_rows.append(r)
                    else:
                        form_rows.append(r)
                    print(f"  {reg:<14s} {form:<9s} detects {100*np.mean(hit):5.1f}%  "
                          f"observed {100*obs.mean():5.1f}%  region rate "
                          f"{100*region_rate.get(_key(reg), float('nan')):5.1f}%  "
                          f"rho {rho:+.3f}  MAE {mae:.3f}"
                          f"{'   <-- CHOSEN' if r['chosen'] else ''}")
                # amon alone, same depth, as the audit row the switch is measured against
                thm, _ = thin(np.rint(f["cands"][RULE_GENE] * numi_of[reg][f["cellmask"]] / 1e4),
                              numi_of[reg][f["cellmask"]], depth, rng)
                r, pred, obs, rho, mae = _row(
                    f"{RULE_GENE} detected", "depth-matched detection (single gene)", "none",
                    0.0, reg, f"thinned to {depth:.0f} UMI", f,
                    (thm > 0)[k].astype(float), keep_mask=k)
                r["chosen"] = False
                transfer_rows.append(r)
                print(f"  {reg:<14s} {'amon':<9s} detects "
                      f"{100*r['predicted_frac_cellweighted']:5.1f}%  observed "
                      f"{100*obs.mean():5.1f}%  rho {rho:+.3f}  MAE {mae:.3f}")
                # the switch term (the chosen rule): same depth, RNG and _row() as the audit rows
                if SWITCH_GENE not in f["cands"]:
                    raise SystemExit(
                        f"{reg}: {SWITCH_GENE} is absent from this arm's scored genes, so the "
                        f"chosen rule has no bar here. It is in the cord and brain+optic caches; "
                        f"if that changed, re-run the per-cell cache builders rather than "
                        f"falling back to the trio, which measures a different quantity.")
                thsw, _ = thin(
                    np.rint(f["cands"][SWITCH_GENE] * numi_of[reg][f["cellmask"]] / 1e4),
                    numi_of[reg][f["cellmask"]], depth, rng)
                r, pred, obs, rho, mae = _row(
                    CHOSEN_SWITCH_NAME, "depth-matched detection (switch term)", "none",
                    0.0, reg, f"thinned to {depth:.0f} UMI", f,
                    (thsw > 0)[k].astype(float), keep_mask=k)
                r["chosen"] = True
                # Nplp1 was chosen on the level error across ALL THREE regions,
                # so no region is out-of-sample for this bar's level
                r["selection_region"] = "all three regions (level)"
                transfer_rows.append(r)
                print(f"  {reg:<14s} {SWITCH_GENE:<9s} detects "
                      f"{100*r['predicted_frac_cellweighted']:5.1f}%  observed "
                      f"{100*obs.mean():5.1f}%  region rate "
                      f"{100*region_rate.get(_key(reg), float('nan')):5.1f}%  "
                      f"rho {rho:+.3f}  MAE {mae:.3f}   <-- CHOSEN")
        FIELDS = ["rule_gene", "rule_kind", "fit_region", "threshold", "apply_region",
                  "normalisation", "transferable", "chosen", "selection_region",
                  "n_populations", "n_cells", "predicted_frac_pooled",
                  "predicted_frac_cellweighted", "observed_frac_pooled",
                  "observed_frac_neuronweighted", "observed_region_rate",
                  "rho_pred_vs_observed", "mean_abs_error"]
        with open(OUT_TRANSFER, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=FIELDS)
            w.writeheader()
            w.writerows(transfer_rows)
        print(f"wrote {OUT_TRANSFER} ({len(transfer_rows)} rows, "
              f"{sum(1 for r in transfer_rows if r['chosen'])} of them the chosen rule)")
        if form_rows:
            os.makedirs(os.path.dirname(OUT_FORMS), exist_ok=True)
            with open(OUT_FORMS, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=FIELDS)
                w.writeheader()
                w.writerows(form_rows)
            print(f"wrote {OUT_FORMS} ({len(form_rows)} rejected-form rows)")
    else:
        print(f"WARNING: {RULE_NAME} is not among the scored genes -- NO transfer table "
              f"written, rather than one built on a substitute score", file=sys.stderr)

    if not rows:
        sys.exit("no arm produced a calibration -- refusing to write an empty table")
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    with open(OUT_POP, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pop_rows[0].keys()))
        w.writeheader()
        w.writerows(pop_rows)
    print(f"\nwrote {OUT} ({len(rows)} rows) and {OUT_POP} ({len(pop_rows)} rows)")
    best = max(rows, key=lambda d: d["rho_pred_vs_observed"])
    print(f"  best overall: {best['score']} in {best['region']} "
          f"(rho {best['rho_pred_vs_observed']:+.3f}, {best['n_populations']} populations)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
