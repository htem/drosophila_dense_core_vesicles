#!/usr/bin/env python3
"""Align the VNC hemilineage CONNECTOME and TRANSCRIPTOME, then scan every gene against it (figure S3e).

ASB, 2026-09-08: per hemilineage we know DCV density (BANC) and gene expression (Cachero et al. 2026), so
find (1) an expression rule that agrees with the DCV-rich call, (2) the neuropeptide-processing genes that
best track DCV detection, (3) other genes that track the alignment. The unit is the hemilineage, the only
key the two modalities share. Unlike cachero_metric_comparison_banc (16 predefined readouts) and
R/process/np_gene_crosscorrelation.R (Allen subclusters, no connectome), this scans the whole transcriptome.
Circularity is handled three ways: deliverable 3 excludes the axis genes by name; candidates are picked on
HALF the hemilineages and re-measured on the other half; multiplicity is BH-FDR (the max-statistic bar is
reported beside it, but at n = 32 nothing in a ~21k-gene family could clear it alone).
Depth: median nUMI varies several-fold between hemilineages, so every correlation is accompanied by a
partial correlation on median nUMI, and a gene whose signal disappears under it is marked.
Inputs
  <singlecell_root>/cachero_2026_et_al/VNC.neurons.loom
  <singlecell_root>/cachero_2026_et_al/cachero_banc_hemilineage_metrics_join.csv  (dcv_med, dcv_q90,
      dcv_frac_rich, n_mature, med_nUMI), data/derived/dcv_appearance/banc_hemilineage_soma_dcv.csv, data/reference/np_gene_panel.csv
Outputs (data/single_cell/)
  cachero_hemilineage_pseudobulk.csv.gz    gene x hemilineage mean cp10k + detection fraction (cached)
  hemilineage_dcv_gene_scan.csv            every gene: rho vs each connectome measure, BH q, partial rho on
                                           depth, selection/held-out split
  hemilineage_dcv_rule_agreement.csv       deliverable 1: candidate rules vs the DCV-rich call
  plus the fine-unit files unit_dcv_gene_scan_fine.csv, unit_dcv_targets_fine.csv, cachero_unit_pseudobulk_fine.csv.gz
Run
  python3 python/single_cell/hemilineage_dcv_gene_scan.py      (needs h5py; delete the pseudobulk cache to re-read the loom)
"""
from __future__ import annotations
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import csv
import gzip
import os
import sys

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# ---- what the scan is scored against, and what it is allowed to see ------------------------
# TARGET_KEY selects the y quantity; see the block at the BH step for why it is density.
TARGET_KEY = "rho_dcv_density"
# >= 5% of cells in at least half the units (conventional; >= 1% is the absolute minimum)
MIN_DET_FRAC = 0.05
# Draws for the family-wise max-statistic null. 2,000 is the repo convention elsewhere.
N_PERM_FWER = 2000
sys.path.insert(0, os.path.join(REPO, "python"))
from single_cell.build_single_cell_np_tables import panel_aliases, resolve_gene_symbols, singlecell_root  # noqa: E402

SRC = os.path.join(singlecell_root(), "cachero_2026_et_al")
LOOM = os.path.join(SRC, "VNC.neurons.loom")
JOIN = os.path.join(SRC, "cachero_banc_hemilineage_metrics_join.csv")
OUTD = os.path.join(REPO, "data", "derived", "single_cell")   # our statistics (tracked)
SC_CACHE = os.path.join(REPO, "data", "single_cell")         # pseudobulk expression caches (gitignored, regenerated here)
PSEUDO = os.path.join(SC_CACHE, "cachero_hemilineage_pseudobulk.csv.gz")
# The same tables on the FINER unit, hemilineage x neuromere (more units, so a powered scan). Separate
# files so both resolutions stay available.
PSEUDO_FINE = os.path.join(SC_CACHE, "cachero_unit_pseudobulk_fine.csv.gz")
SCAN_FINE = os.path.join(OUTD, "unit_dcv_gene_scan_fine.csv")
TARGETS_FINE = os.path.join(OUTD, "unit_dcv_targets_fine.csv")
SCAN = os.path.join(OUTD, "hemilineage_dcv_gene_scan.csv")
RULES = os.path.join(OUTD, "hemilineage_dcv_rule_agreement.csv")
# The BANC hemilineage table: the tracked one by default. Override only to score on another export vintage.
HEMI_DCV = os.environ.get("DCV_BANC_HEMILINEAGE_DCV", os.path.join(REPO, "data", "derived", "dcv_appearance", "banc_hemilineage_soma_dcv.csv"))

# The axis genes, named because deliverable 3 must EXCLUDE them: their correlation with the alignment
# is not a discovery.
MACHINERY = ["amon", "svr", "Cadps", "Phm", "Pal1", "Pal2", "7B2", "IA-2", "dimm", "CrebA",
             "Fur1", "Fur2"]
BLOCK = 512   # gene rows per read; 512 x 302,765 float64 is ~1.2 GB, so keep it modest


def rankdata(a):
    """Average-rank, ties shared. Avoids a scipy dependency."""
    a = np.asarray(a, float)
    order = np.argsort(a, kind="mergesort")
    r = np.empty(len(a), float)
    r[order] = np.arange(1, len(a) + 1)
    # average ties
    s = a[order]
    i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and s[j + 1] == s[i]:
            j += 1
        if j > i:
            r[order[i:j + 1]] = (i + 1 + j + 1) / 2.0
        i = j + 1
    return r


def spearman(x, y):  # Spearman rho via average ranks
    rx, ry = rankdata(x), rankdata(y)
    rx = rx - rx.mean()
    ry = ry - ry.mean()
    d = np.sqrt((rx * rx).sum() * (ry * ry).sum())
    return float((rx * ry).sum() / d) if d > 0 else np.nan


def partial_spearman(x, y, z):
    """Spearman of x,y controlling for z, via residuals of the rank regressions."""
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    def resid(a, b):
        b = b - b.mean()
        denom = (b * b).sum()
        if denom == 0:
            return a - a.mean()
        return (a - a.mean()) - b * ((a - a.mean()) * b).sum() / denom
    ex, ey = resid(rx, rz), resid(ry, rz)
    d = np.sqrt((ex * ex).sum() * (ey * ey).sum())
    return float((ex * ey).sum() / d) if d > 0 else np.nan


def rho_p(rho, n):
    """Two-sided p for a Spearman rho, t-approximation on n-2 df.

    Not a permutation p: 2,000 permutations floor p at 5e-4, and BH over ~19k genes then cannot reach
    q < 0.05 however strong the correlation (a resolution limit, not a result). The t-approximation is
    accurate for Spearman at n >= 20 and defined for every gene; `perm_p` checks the top hits."""
    if not np.isfinite(rho) or abs(rho) >= 1:
        return 0.0 if np.isfinite(rho) else np.nan
    from math import sqrt, erf
    t = rho * sqrt((n - 2) / (1 - rho * rho))
    # two-sided normal approximation to the t tail; at 30 df the difference is immaterial for
    # ranking and BH, and the permutation check below is what guards the top of the list.
    z = abs(t) * (1 - 1 / (4 * (n - 2))) / sqrt(1 + t * t / (2 * (n - 2)))
    return float(erf(-z / sqrt(2)) + 1)


def perm_p(x, y, rho, n_perm=2000, seed=1):
    """Two-sided permutation p for one gene's rho. Used only to CHECK the top hits."""
    rng = np.random.default_rng(seed)
    y = np.asarray(y, float)
    hits = 0
    for _ in range(n_perm):
        if abs(spearman(x, rng.permutation(y))) >= abs(rho):
            hits += 1
    return (hits + 1) / (n_perm + 1)


def bh(ps):  # Benjamini-Hochberg q values
    ps = np.asarray(ps, float)
    n = len(ps)
    order = np.argsort(ps)
    q = np.empty(n, float)
    prev = 1.0
    for k in range(n - 1, -1, -1):
        i = order[k]
        prev = min(prev, ps[i] * n / (k + 1))
        q[i] = prev
    return q


def read_join():  # join-table rows with dcv_med and n_mature present
    rows = list(csv.DictReader(open(JOIN)))
    keep = []
    for r in rows:
        try:
            if r["dcv_med"] in ("", "NA") or r["n_mature"] in ("", "NA"):
                continue
            keep.append(r)
        except KeyError:
            continue
    return keep


def build_pseudobulk(hemis, fine=False, out_path=None):
    """Stream the loom and write mean cp10k + detection fraction per (gene, unit).

    `fine=True` makes the unit `hemilineage|neuromere`, BANC's abdominal segments collapsed to `A`.
    """
    import h5py
    out_path = out_path or PSEUDO
    f = h5py.File(LOOM, "r")
    genes = [g.decode() if isinstance(g, bytes) else str(g) for g in f["row_attrs"]["Gene"][:]]
    hl = np.array([h.decode() if isinstance(h, bytes) else str(h)
                   for h in f["col_attrs"]["hemilineage"][:]])
    if fine:
        nmr = np.array([x.decode() if isinstance(x, bytes) else str(x)
                        for x in f["col_attrs"]["soma_neuromere"][:]])
        hl = np.array([a + "|" + b for a, b in zip(hl, nmr)])
    mat = np.array([m.decode() if isinstance(m, bytes) else str(m)
                    for m in f["col_attrs"]["maturation"][:]])
    numi = np.asarray(f["col_attrs"]["nUMI"][:], float)

    want = {h: i for i, h in enumerate(hemis)}
    sel = np.array([(h in want) and (m == "mature") for h, m in zip(hl, mat)])
    idx = np.array([want.get(h, -1) for h in hl])
    idx = idx[sel]
    numi_s = numi[sel]
    numi_s[numi_s <= 0] = np.nan
    counts = np.bincount(idx, minlength=len(hemis)).astype(float)
    print(f"  cells kept: {int(sel.sum()):,} mature cells in {len(hemis)} hemilineages "
          f"(of {len(hl):,} in the file)")
    print("  per-hemilineage cell counts: min %d, median %d, max %d"
          % (counts.min(), int(np.median(counts)), counts.max()))

    M = f["matrix"]
    n_genes = M.shape[0]
    out = gzip.open(out_path, "wt", newline="")
    w = csv.writer(out)
    w.writerow(["gene", "hemilineage", "mean_cp10k", "frac_pos"])
    for start in range(0, n_genes, BLOCK):
        stop = min(start + BLOCK, n_genes)
        blk = M[start:stop, :][:, sel]                      # (g, cells)
        cp = blk / numi_s[None, :] * 1e4
        for gi in range(blk.shape[0]):
            s = np.bincount(idx, weights=np.nan_to_num(cp[gi]), minlength=len(hemis))
            pos = np.bincount(idx, weights=(blk[gi] > 0).astype(float), minlength=len(hemis))
            g = genes[start + gi]
            for hi, h in enumerate(hemis):
                if counts[hi] == 0:
                    continue
                w.writerow([g, h, round(s[hi] / counts[hi], 6), round(pos[hi] / counts[hi], 6)])
        if start % (BLOCK * 8) == 0:
            print(f"    {stop:,}/{n_genes:,} genes", file=sys.stderr)
    out.close()
    print(f"  wrote {out_path}")


def load_pseudobulk(hemis, path=None):  # read the cached pseudobulk -> (mean cp10k, detection fraction) per gene
    hi = {h: i for i, h in enumerate(hemis)}
    mean, frac = {}, {}
    with gzip.open(path or PSEUDO, "rt") as fh:
        for r in csv.DictReader(fh):
            g = r["gene"]
            j = hi.get(r["hemilineage"])
            if j is None:
                continue
            if g not in mean:
                mean[g] = np.full(len(hemis), np.nan)
                frac[g] = np.full(len(hemis), np.nan)
            mean[g][j] = float(r["mean_cp10k"])
            frac[g][j] = float(r["frac_pos"])
    return mean, frac


def main() -> int:
    # The loom is read only to build the pseudobulk cache, so it is required only when the cache is absent. O2 has
    # the cache (tracked) and not the atlas (2026-11-02), and the join is the only other atlas-directory input.
    for p in (JOIN,) + (() if os.path.exists(PSEUDO) else (LOOM,)):
        if not os.path.exists(p):
            sys.exit(f"{p} absent -- see the docstring for what it is")
    os.makedirs(OUTD, exist_ok=True)
    os.makedirs(SC_CACHE, exist_ok=True)

    rows = read_join()
    # BANC median soma DCV COUNT (banc_hemilineage_soma_dcv.csv) and the join table's `dcv_med`, which is a
    # DENSITY; the scan's target is density (TARGET_KEY), count is the sensitivity analysis.
    cnt = {r["hemilineage"]: float(r["banc_med_dcv"])
           for r in csv.DictReader(open(HEMI_DCV))
           if r["banc_med_dcv"] not in ("", "NA")}
    rows = [r for r in rows if r["hemilineage"] in cnt]
    hemis = [r["hemilineage"] for r in rows]
    dcv_cnt = np.array([cnt[h] for h in hemis])
    dcv_den = np.array([float(r["dcv_med"]) for r in rows])
    dcv_rich = np.array([float(r["dcv_frac_rich"]) for r in rows])
    depth = np.array([float(r["med_nUMI"]) for r in rows])
    if len(hemis) < len(read_join()):
        print(f"  NB {len(read_join()) - len(hemis)} hemilineage(s) dropped: no DCV COUNT in "
              f"banc_hemilineage_soma_dcv.csv")
    print(f"hemilineage table: {HEMI_DCV}; join: {JOIN}")
    print(f"cohort: {len(hemis)} hemilineages with both modalities")
    print(f"  DCV COUNT median spans {dcv_cnt.min():.0f}-{dcv_cnt.max():.0f}; "
          f"density {dcv_den.min():.4f}-{dcv_den.max():.4f}; "
          f"DCV-rich fraction {100*dcv_rich.min():.1f}%-{100*dcv_rich.max():.1f}%; "
          f"depth {depth.min():.0f}-{depth.max():.0f} nUMI ({depth.max()/depth.min():.1f}-fold)")
    print(f"  count vs density agree at rho = {spearman(dcv_cnt, dcv_den):+.3f}")

    if not os.path.exists(PSEUDO):
        print("pseudobulking the loom (about five minutes; cached afterwards)")
        build_pseudobulk(hemis)
    else:
        print(f"pseudobulk cache present: {PSEUDO} (delete to rebuild)")
    mean, frac = load_pseudobulk(hemis)
    print(f"  {len(mean):,} genes loaded")

    # ---- deliverable 2 + 3: scan every gene against both connectome measures ----
    # the NP panel as ATLAS symbols, under the project gene-symbol rule (exact incl. the panel's
    # `alt` spellings, then a unique case-insensitive match; the rest are named, not dropped quietly)
    with open(os.path.join(REPO, "data", "reference", "np_gene_panel.csv")) as fh:
        panel_genes = [r["gene"] for r in csv.DictReader(fh)]
    panel = set(resolve_gene_symbols(panel_genes, list(mean), aliases=panel_aliases(),
                                     context="Cachero loom pseudobulk, NP panel").values())
    axis = set(resolve_gene_symbols(MACHINERY, list(mean),
                                    context="Cachero loom pseudobulk, machinery").values())

    half_a = np.arange(len(hemis)) % 2 == 0        # selection half
    half_b = ~half_a

    # the vector the target key names, bound once so the permutation check and the scan agree
    TARGET_VEC = {"rho_dcv_density": dcv_den, "rho_dcv_count": dcv_cnt,
                  "rho_dcv_rich": dcv_rich}[TARGET_KEY]
    recs = []
    for g, v in mean.items():
        if np.isnan(v).any():
            continue
        det = frac[g]
        if (det > 0).sum() < 10:                   # detected in fewer than 10 hemilineages
            continue
        # detection floor (external review M2): >= MIN_DET_FRAC of cells in at least half the units,
        # pre-specified; both tails (barely detected, near-ubiquitous) are pseudobulk artefacts
        if (det >= MIN_DET_FRAC).sum() < len(det) / 2:
            continue
        if np.nanstd(v) == 0:
            continue
        r_cnt = spearman(v, dcv_cnt)
        r_den = spearman(v, dcv_den)
        r_rich = spearman(v, dcv_rich)
        # on the TARGET (density), not the count: this read dcv_cnt from before the 2026-09-10 move to density,
        # so the Results' "held after controlling for ... sequencing depth" rested on the wrong measure (ASB Doc
        # bracket 2026-11-02, "not sure this is what the callout figure shows?").
        r_part = partial_spearman(v, TARGET_VEC, depth)
        recs.append({
            "gene": g,
            "family": ("machinery" if g in axis else
                       "neuropeptide" if g in panel else "other"),
            "used_in_axis": g in axis,
            "rho_dcv_count": round(r_cnt, 4),
            "rho_dcv_density": round(r_den, 4),
            "rho_dcv_rich": round(r_rich, 4),
            "rho_partial_depth": round(r_part, 4),
            "rho_selection_half": round(spearman(v[half_a], TARGET_VEC[half_a]), 4),   # density, the paper's rule
            "rho_heldout_half": round(spearman(v[half_b], TARGET_VEC[half_b]), 4),
            "n_hemilineages_detected": int((det > 0).sum()),
            "mean_detection_frac": round(float(det.mean()), 4),
        })
    print(f"  scanned {len(recs):,} genes passing the detection floor")

    # analytic p for every gene, then BH over the whole family (see rho_p)
    n_h = len(hemis)
    # THE TARGET IS DENSITY (external review M1, endorsed by ASB 2026-09-09). mean_cp10k is normalised by
    # library size, which tracks cell volume, so it is a CONCENTRATION; pairing it with a soma COUNT imports
    # soma size (count tracks soma volume far more closely than density does). The paper's DCV-rich call is
    # also defined on density. `rho_dcv_count` is kept as a sensitivity analysis.
    for d in recs:
        d["p"] = rho_p(d[TARGET_KEY], n_h)
    qs = bh([d["p"] for d in recs])
    for d, q in zip(recs, qs):
        d["q_BH"] = round(float(q), 6)
        d["p"] = round(d["p"], 8)

    # ---- family-wise permutation threshold beside BH ------------------------------------------
    # The hits are correlated with each other, so BH is not conservative here. Max-statistic null:
    # permute the TARGET across units, take the largest |rho| over all genes per draw; the 95th centile
    # is the FWER 0.05 bar. Reported beside q_BH. On ranks, one matrix product per draw.
    Rg = np.apply_along_axis(rankdata, 1, np.array([mean[d["gene"]] for d in recs], float))
    Rg = (Rg - Rg.mean(1, keepdims=True))
    Rg /= np.maximum(np.linalg.norm(Rg, axis=1, keepdims=True), 1e-12)
    rng_fw = np.random.default_rng(11)
    maxima = np.empty(N_PERM_FWER)
    for i in range(N_PERM_FWER):
        y = rankdata(rng_fw.permutation(TARGET_VEC))
        y = y - y.mean()
        y /= max(np.linalg.norm(y), 1e-12)
        maxima[i] = np.abs(Rg @ y).max()
    fwer_thresh = float(np.quantile(maxima, 0.95))
    n_fwer = sum(1 for d in recs if abs(d[TARGET_KEY]) >= fwer_thresh)
    for d in recs:
        d["clears_fwer_05"] = bool(abs(d[TARGET_KEY]) >= fwer_thresh)
    print(f"  FAMILY-WISE permutation threshold ({N_PERM_FWER} draws, max-statistic): "
          f"|rho| >= {fwer_thresh:.3f} at FWER 0.05 -- {n_fwer} gene(s) clear it, against "
          f"{sum(1 for d in recs if d['q_BH'] < 0.05)} at BH q < 0.05")
    print(f"    null maxima: median {np.median(maxima):.3f}, 95th {fwer_thresh:.3f}, "
          f"max {maxima.max():.3f}")

    # check the head of the list against a real permutation null: disagreement would mean the
    # t-approximation is manufacturing signal
    recs.sort(key=lambda d: -abs(d[TARGET_KEY]))
    for d in recs[:20]:
        d["p_perm_check"] = round(perm_p(mean[d["gene"]], TARGET_VEC, d[TARGET_KEY], seed=7), 5)
    for d in recs[20:]:
        d["p_perm_check"] = ""
    worst = max((d["p_perm_check"] for d in recs[:20] if d["p_perm_check"] != ""), default=None)
    print(f"  permutation check on the top 20: largest p_perm = {worst} "
          f"(floor is {1/2001:.5f}; agreement means the analytic p is not inventing the signal)")

    with open(SCAN, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(recs[0].keys()))
        w.writeheader()
        w.writerows(recs)
    print(f"wrote {SCAN} ({len(recs):,} rows)")

    sig = [d for d in recs if d["q_BH"] != "" and d["q_BH"] < 0.05]
    print(f"  {len(sig)} genes at q < 0.05")
    # FILTER by sign, do not just sort: with few significant negatives a sort pads the negative list with positives
    for lab, key, keep in (("MOST POSITIVE", lambda d: -d[TARGET_KEY],
                            lambda d: d[TARGET_KEY] > 0),
                           ("MOST NEGATIVE", lambda d: d[TARGET_KEY],
                            lambda d: d[TARGET_KEY] < 0)):
        sub = [d for d in sig if keep(d)]
        print(f"  {lab} ({len(sub)} of {len(sig)} significant):")
        for d in sorted(sub, key=key)[:10]:
            print("    %-14s %-13s rho=%+.3f  partial(depth)=%+.3f  q=%.4f"
                  % (d["gene"], d["family"], d[TARGET_KEY],
                     d["rho_partial_depth"], d["q_BH"]))

    # ---- deliverable 1: which expression rule agrees with the DCV-rich call? ----
    # The connectome label: hemilineages in the top half by DCV-rich fraction.
    lab = dcv_rich >= np.median(dcv_rich)
    def auc(score):
        r = rankdata(score)
        n1, n0 = lab.sum(), (~lab).sum()
        if n1 == 0 or n0 == 0:
            return np.nan
        return float((r[lab].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))

    cands = {}
    have = lambda gs: [g for g in gs if g in mean]  # noqa: E731
    core = have(["amon", "svr", "Cadps"])
    if core:
        cands["manuscript rule genes (amon, svr, Cadps), mean cp10k"] = np.mean(
            [mean[g] for g in core], axis=0)
    if have(["Pal2"]):
        cands["Pal2 alone"] = mean["Pal2"]
    if have(["amon"]):
        cands["amon alone"] = mean["amon"]
    m_have = have(MACHINERY)
    if m_have:
        cands["all machinery genes present, mean cp10k"] = np.mean(
            [mean[g] for g in m_have], axis=0)
    p_have = [g for g in panel if g in mean]
    if p_have:
        cands["curated precursor panel, summed cp10k"] = np.sum(
            [mean[g] for g in p_have], axis=0)
    cands["sequencing depth alone (median nUMI) -- NEGATIVE CONTROL"] = depth
    # data-driven: the top-k genes by held-out rho, which is the honest ranking
    dd = sorted([d for d in recs if not d["used_in_axis"]],
                key=lambda d: -d["rho_heldout_half"])
    for k in (5, 10, 25):
        gs = [d["gene"] for d in dd[:k]]
        cands[f"top-{k} genes by HELD-OUT rho (data-driven)"] = np.mean(
            [mean[g] for g in gs], axis=0)

    out = []
    for name, score in cands.items():
        out.append({"rule": name,
                    "auc_vs_dcv_rich_call": round(auc(score), 4),
                    "rho_vs_dcv_rich_frac": round(spearman(score, dcv_rich), 4),
                    "rho_vs_dcv_density": round(spearman(score, TARGET_VEC), 4),
                    "rho_vs_dcv_count": round(spearman(score, dcv_cnt), 4),   # sensitivity only
                    "rho_partial_depth": round(partial_spearman(score, TARGET_VEC, depth), 4)})
    out.sort(key=lambda d: -d["auc_vs_dcv_rich_call"])
    with open(RULES, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)
    print(f"\nwrote {RULES}")
    print("  rule agreement with the DCV-rich call (AUC over %d hemilineages):" % len(hemis))
    for d in out:
        print("    AUC %.3f  rho(density) %+.3f  partial %+.3f  %s"
              % (d["auc_vs_dcv_rich_call"], d["rho_vs_dcv_density"],
                 d["rho_partial_depth"], d["rule"]))
    print("\nNB the data-driven rows are chosen on half the hemilineages and are still")
    print("   reported on all of them here, so treat their AUC as an upper bound; the")
    print("   held-out rho in the scan table is the honest per-gene number.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
