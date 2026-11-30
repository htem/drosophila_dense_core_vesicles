#!/usr/bin/env python3
"""Do the gene-vs-DCV-density associations (figure S3e, f) survive controlling for soma size and depth?

Soma DCV density scales with soma volume (S3b-c) and larger cells yield more UMIs, so a gene tracking a
hemilineage's median soma DCV density could be tracking cell size. Unit: the nerve-cord hemilineage cohort
of hemilineage_dcv_gene_scan.py (same join, pseudobulk and target); replicated on hemilineage x neuromere
(unit_dcv_gene_scan_fine.py). Statistics:
  rho_raw        Spearman(gene mean cp10k, median soma DCV density), what S3e draws
  rho_vol        partial Spearman on the unit's median BANC soma volume
  rho_vol_depth  partial on median soma volume AND median nUMI
  rho_sizeadj    Spearman against the unit median of a neuron-level size-adjusted density (log density
                 minus its OLS prediction from log soma volume), removing size before aggregation
Partial Spearman = Pearson of rank residuals on the ranked covariates; p from t on n - 2 - k df.
Matched null: each focal gene vs the K = 200 genes nearest in (percentile of mean cp10k, percentile of
detection fraction); p = (1 + hits) / (K + 1), one-sided. A set null draws 10,000 sets, each member replaced
from its own matched pool. Also re-runs the whole S3e scan under each control (BH q < 0.05 and a
max-statistic family-wise bar).
Inputs: data/derived/dcv_appearance/banc_hemilineage_soma_size.csv and data/derived/single_cell/unit_soma_size_fine.csv
  (R/analysis/hemilineage_soma_size_covariates.R); the two pseudobulk caches; three_region_rule_predicted_rates.csv;
  <singlecell_root>/cachero_2026_et_al/{cachero_banc_hemilineage_metrics_join.csv,VNC.neurons.loom}
Outputs (data/single_cell/): gene_dcv_size_control{.csv,_sets.csv,_scan.csv,_stats.txt}
Run: python3 python/single_cell/gene_dcv_size_control.py
"""
from __future__ import annotations
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import csv
import os
import sys

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from single_cell.build_single_cell_np_tables import resolve_gene_symbols  # noqa: E402  (the project gene-symbol rule)
from hemilineage_dcv_gene_scan import (read_join, load_pseudobulk, rankdata, bh,  # noqa: E402
                                       PSEUDO, PSEUDO_FINE, LOOM, MIN_DET_FRAC, N_PERM_FWER)

OUTD = os.path.join(REPO, "data", "derived", "single_cell")   # our statistics; atlas-derived caches stay in data/single_cell/
SIZE_H = os.path.join(REPO, "data", "derived", "dcv_appearance", "banc_hemilineage_soma_size.csv")
SIZE_F = os.path.join(OUTD, "unit_soma_size_fine.csv")
RATES = os.path.join(OUTD, "three_region_rule_predicted_rates.csv")
OUT = os.path.join(OUTD, "gene_dcv_size_control.csv")
OUT_SETS = os.path.join(OUTD, "gene_dcv_size_control_sets.csv")
OUT_SCAN = os.path.join(OUTD, "gene_dcv_size_control_scan.csv")
OUT_TXT = os.path.join(OUTD, "gene_dcv_size_control_stats.txt")

# The genes the Results name (figure S3e, f), in the order the text gives them.
FOCAL = ["Nplp1", "Pal2", "amon", "7B2", "Rab3", "CtsB1", "Vha68-1", "Vha16-1", "dimm",
         "svr", "Phm", "Cadps", "CrebA"]
SETS = {"processing (Pal2, amon, 7B2)": ["Pal2", "amon", "7B2"],
        "Nplp1 + processing": ["Nplp1", "Pal2", "amon", "7B2"],
        "release and acidification (Rab3, CtsB1, Vha68-1, Vha16-1)":
            ["Rab3", "CtsB1", "Vha68-1", "Vha16-1"],
        "all eight named positives": ["Nplp1", "Pal2", "amon", "7B2", "Rab3", "CtsB1",
                                      "Vha68-1", "Vha16-1"]}
K_MATCH = 200
N_SET = 10000
N_BOOT = 5000
MIN_CELLS_FINE = 20
STATS = ["rho_raw", "rho_vol", "rho_vol_depth", "rho_sizeadj"]
LOG = []


def say(s=""):  # print and keep the line for the stats file
    print(s, flush=True)
    LOG.append(s)


# ---- rank-based correlation machinery, vectorised over genes ---------------------------------
def rank_rows(M):  # rank each row
    return np.apply_along_axis(rankdata, 1, np.asarray(M, float))


def residualise(R, Z):
    """Residuals of each row of R (genes x n) on covariate matrix Z (n x k) plus intercept."""
    X = np.column_stack([np.ones(R.shape[1])] + ([Z] if Z is not None and Z.size else []))
    beta, *_ = np.linalg.lstsq(X, R.T, rcond=None)
    return (R.T - X @ beta).T


def unit_norm(E):  # scale each row to unit length (so a dot product is a correlation)
    E = E - E.mean(axis=-1, keepdims=True)
    return E / np.maximum(np.linalg.norm(E, axis=-1, keepdims=True), 1e-12)


def corr_rows(Rg, y, Z=None):
    """(partial) Spearman of every row of rank matrix Rg with rank vector y given ranked Z."""
    eg = unit_norm(residualise(Rg, Z))
    ey = unit_norm(residualise(y[None, :], Z))[0]
    return eg @ ey, eg, ey


def t_p(r, n, k):  # two-sided p for (partial) correlation r on n - 2 - k df
    from math import erf, sqrt
    df = n - 2 - k
    r = np.clip(np.asarray(r, float), -0.999999, 0.999999)
    t = np.abs(r) * np.sqrt(df / (1 - r * r))
    # Student-t two-sided tail via scipy if present, else the normal approximation of the scan
    try:
        from scipy.stats import t as tdist
        return 2 * tdist.sf(t, df)
    except Exception:  # pragma: no cover
        z = t * (1 - 1 / (4 * df)) / np.sqrt(1 + t * t / (2 * df))
        return np.array([erf(-x / sqrt(2)) + 1 for x in np.atleast_1d(z)])


def fwer_bar(eg, ey, n_perm=N_PERM_FWER, seed=11):  # 95th percentile of the max |rho| over label permutations
    rng = np.random.default_rng(seed)
    mx = np.empty(n_perm)
    for i in range(n_perm):
        mx[i] = np.abs(eg @ rng.permutation(ey)).max()
    return float(np.quantile(mx, 0.95))


# ---- one unit level --------------------------------------------------------------------------
def analyse(level, units, dens, vol, depth, sizeadj, mean, frac, extra=None):
    """All four statistics, the whole-scan controls and the matched nulls at one unit level."""
    n = len(units)
    say(f"\n=== {level}: {n} units with both modalities ===")
    rr = lambda a, b: float(np.corrcoef(rankdata(a), rankdata(b))[0, 1])  # noqa: E731
    say(f"  covariates: rho(density, soma volume) = {rr(dens, vol):+.3f}; "
        f"rho(density, median nUMI) = {rr(dens, depth):+.3f}; "
        f"rho(soma volume, median nUMI) = {rr(vol, depth):+.3f}; "
        f"rho(density, size-adjusted density) = {rr(dens, sizeadj):+.3f}")
    # gene universe for matching: finite, detected in >= 10 units, not constant
    genes, P, F = [], [], []
    for g, v in mean.items():
        if np.isnan(v).any() or np.nanstd(v) == 0 or (frac[g] > 0).sum() < 10:
            continue
        genes.append(g); P.append(v); F.append(frac[g])
    P, F = np.array(P), np.array(F)
    # FOCAL / SETS names -> universe row, through the project gene-symbol rule (exact, then a
    # unique case-insensitive match); a name absent from the atlas is reported, not dropped quietly.
    _row = {g: i for i, g in enumerate(genes)}
    _sym = resolve_gene_symbols(list(dict.fromkeys(FOCAL + [g for m in SETS.values() for g in m])),
                                list(mean), context=f"Cachero pseudobulk, {level}")
    gi = {w: _row[a] for w, a in _sym.items() if a in _row}
    floor = (F >= MIN_DET_FRAC).sum(1) >= n / 2
    say(f"  universe: {len(genes):,} genes detected in >= 10 units; {int(floor.sum()):,} pass "
        f"the S4e floor (>= {MIN_DET_FRAC:.0%} of cells in >= half the units)")
    Rg = rank_rows(P)
    ry = rankdata(dens)
    Zv = rankdata(vol)[:, None]
    Zvd = np.column_stack([rankdata(vol), rankdata(depth)])
    res = {}
    res["rho_raw"], e_raw, y_raw = corr_rows(Rg, ry)
    res["rho_vol"], e_vol, y_vol = corr_rows(Rg, ry, Zv)
    res["rho_vol_depth"], e_vd, y_vd = corr_rows(Rg, ry, Zvd)
    res["rho_sizeadj"], e_sa, y_sa = corr_rows(Rg, rankdata(sizeadj))
    res["rho_gene_vol"], _, _ = corr_rows(Rg, rankdata(vol))
    res["rho_gene_depth"], _, _ = corr_rows(Rg, rankdata(depth))
    kcov = {"rho_raw": 0, "rho_vol": 1, "rho_vol_depth": 2, "rho_sizeadj": 0}
    resid = {"rho_raw": (e_raw, y_raw), "rho_vol": (e_vol, y_vol),
             "rho_vol_depth": (e_vd, y_vd), "rho_sizeadj": (e_sa, y_sa)}

    # ---- the whole scan under each control (S3e floor only) ----
    scan_summary = {}
    for s in STATS:
        r = res[s][floor]
        q = bh(t_p(r, n, kcov[s]))
        eg, ey = resid[s][0][floor], resid[s][1]
        bar = fwer_bar(eg, ey)
        scan_summary[s] = dict(n_bh=int((q < 0.05).sum()), n_bh_pos=int(((q < 0.05) & (r > 0)).sum()),
                               bar=bar, n_fwer=int((np.abs(r) >= bar).sum()),
                               q=q)
        say(f"  scan [{s:13s}]: {scan_summary[s]['n_bh']:4d} genes at BH q < 0.05 "
            f"({scan_summary[s]['n_bh_pos']} positive); family-wise bar |rho| >= {bar:.3f}, "
            f"{scan_summary[s]['n_fwer']} clear it")
    # overlap of the raw family-wise hits with each control
    raw_hits = set(np.array(genes)[floor][np.abs(res["rho_raw"][floor]) >= scan_summary["rho_raw"]["bar"]])
    for s in STATS[1:]:
        hits = set(np.array(genes)[floor][np.abs(res[s][floor]) >= scan_summary[s]["bar"]])
        say(f"    of the {len(raw_hits)} raw family-wise hits, {len(raw_hits & hits)} still clear "
            f"the {s} bar")
    # how the median generic gene moves: the size effect on the whole transcriptome
    for s in STATS:
        say(f"  median rho over floor genes [{s}]: {np.median(res[s][floor]):+.3f}")

    # ---- matched null ----
    x1 = rankdata(np.log10(P.mean(1) + 1e-4)) / len(genes)
    x2 = rankdata(F.mean(1)) / len(genes)
    focal_idx = [gi[g] for g in FOCAL if g in gi]
    excl = np.zeros(len(genes), bool); excl[focal_idx] = True

    def pool(i):
        d = (x1 - x1[i]) ** 2 + (x2 - x2[i]) ** 2
        d[excl] = np.inf
        return np.argsort(d)[:K_MATCH]
    pools = {g: pool(gi[g]) for g in FOCAL if g in gi}

    rows = []
    rng = np.random.default_rng(3)
    boot_idx = rng.integers(0, n, size=(N_BOOT, n))

    def boot_ci(x, s):
        Z = {"rho_raw": None, "rho_vol": vol[:, None], "rho_vol_depth": np.column_stack([vol, depth]),
             "rho_sizeadj": None}[s]
        y = sizeadj if s == "rho_sizeadj" else dens
        out = np.empty(N_BOOT)
        for b, ix in enumerate(boot_idx):
            rx = rankdata(x[ix]); ryb = rankdata(y[ix])
            Zb = None if Z is None else np.column_stack([rankdata(c) for c in Z[ix].T])
            out[b] = corr_rows(rx[None, :], ryb, Zb)[0][0]
        return np.nanquantile(out, [0.025, 0.975])

    for g in FOCAL:
        if g not in gi:
            say(f"  {g}: not in the {level} universe (detected in < 10 units)")
            continue
        i = gi[g]
        rec = {"level": level, "readout": g, "kind": "gene mean cp10k", "n_units": n,
               "in_s3e_floor": bool(floor[i]),
               "mean_cp10k": round(float(P[i].mean()), 4),
               "mean_detection_frac": round(float(F[i].mean()), 4),
               "rho_gene_vol": round(float(res["rho_gene_vol"][i]), 4),
               "rho_gene_depth": round(float(res["rho_gene_depth"][i]), 4)}
        for s in STATS:
            r = float(res[s][i])
            nul = res[s][pools[g]]
            lo, hi = boot_ci(P[i], s)
            rec[s] = round(r, 4)
            rec[s + "_ci_lo"], rec[s + "_ci_hi"] = round(float(lo), 4), round(float(hi), 4)
            rec[s + "_p"] = float(t_p(r, n, kcov[s]))
            rec[s + "_null_median"] = round(float(np.median(nul)), 4)
            rec[s + "_null_q95"] = round(float(np.quantile(nul, 0.95)), 4)
            rec[s + "_null_p"] = round(float((1 + (nul >= r).sum()) / (len(nul) + 1)), 4)
        rows.append(rec)
    if extra is not None:
        for name, x in extra.items():
            rec = {"level": level, "readout": name, "kind": "derived readout", "n_units": n}
            for s in STATS:
                Z = {"rho_raw": None, "rho_vol": Zv, "rho_vol_depth": Zvd, "rho_sizeadj": None}[s]
                y = rankdata(sizeadj) if s == "rho_sizeadj" else ry
                r = float(corr_rows(rankdata(x)[None, :], y, Z)[0][0])
                lo, hi = boot_ci(x, s)
                rec[s] = round(r, 4)
                rec[s + "_ci_lo"], rec[s + "_ci_hi"] = round(float(lo), 4), round(float(hi), 4)
                rec[s + "_p"] = float(t_p(r, n, kcov[s]))
            rec["rho_gene_vol"] = round(float(corr_rows(rankdata(x)[None, :], rankdata(vol))[0][0]), 4)
            rec["rho_gene_depth"] = round(float(corr_rows(rankdata(x)[None, :], rankdata(depth))[0][0]), 4)
            rows.append(rec)

    say(f"  {'readout':28s} " + " ".join(f"{s:>22s}" for s in STATS) + "   rho(x,vol)")
    for r in rows:
        cells = []
        for s in STATS:
            np_ = r.get(s + "_null_p")
            cells.append(f"{r[s]:+.2f} [{r[s + '_ci_lo']:+.2f},{r[s + '_ci_hi']:+.2f}]"
                         + (f" n{np_:.3f}" if np_ is not None else "       "))
        say(f"  {r['readout']:28s} " + " ".join(f"{c:>22s}" for c in cells)
            + f"   {r['rho_gene_vol']:+.2f}")

    # ---- set-level matched null ----
    set_rows = []
    srng = np.random.default_rng(5)
    for sname, members in SETS.items():
        mem = [g for g in members if g in pools]
        if len(mem) < len(members):
            say(f"  set {sname}: missing {set(members) - set(mem)} at {level}")
        for s in STATS:
            obs = float(np.mean([res[s][gi[g]] for g in mem]))
            draws = np.mean([res[s][pools[g][srng.integers(0, K_MATCH, N_SET)]] for g in mem], axis=0)
            p = float((1 + (draws >= obs).sum()) / (N_SET + 1))
            set_rows.append({"level": level, "set": sname, "n_genes": len(mem), "statistic": s,
                             "observed_mean_rho": round(obs, 4),
                             "null_median": round(float(np.median(draws)), 4),
                             "null_q95": round(float(np.quantile(draws, 0.95)), 4),
                             "null_p": round(p, 5)})
            say(f"  set [{s:13s}] {sname:58s} obs {obs:+.3f}  null median "
                f"{np.median(draws):+.3f}  q95 {np.quantile(draws, 0.95):+.3f}  p {p:.4f}")
    scan_rows = None
    if level == "hemilineage":
        scan_rows = []
        for j, g in enumerate(genes):
            d = {"gene": g, "in_s3e_floor": bool(floor[j])}
            for s in STATS + ["rho_gene_vol", "rho_gene_depth"]:
                d[s] = round(float(res[s][j]), 4)
            scan_rows.append(d)
        fi = np.where(floor)[0]
        for s in STATS:
            for k, j in enumerate(fi):
                scan_rows[j]["q_" + s] = round(float(scan_summary[s]["q"][k]), 6)
                scan_rows[j]["fwer_" + s] = bool(abs(res[s][j]) >= scan_summary[s]["bar"])
    return rows, set_rows, scan_rows, scan_summary


def read_csv(p):
    return list(csv.DictReader(open(p)))


def main() -> int:
    # ---- hemilineage level: the scan's own cohort ----
    cnt = {r["hemilineage"] for r in read_csv(os.path.join(REPO, "data", "derived", "dcv_appearance",
                                                         "banc_hemilineage_soma_dcv.csv"))
           if r["banc_med_dcv"] not in ("", "NA")}
    rows = [r for r in read_join() if r["hemilineage"] in cnt]
    hemis = [r["hemilineage"] for r in rows]
    size = {r["hemilineage"]: r for r in read_csv(SIZE_H)}
    assert all(h in size for h in hemis), "a scan hemilineage has no size covariate"
    dens = np.array([float(r["dcv_med"]) for r in rows])
    # the covariate file's density is built from banc.dcv on the same cohort; they must agree
    d2 = np.array([float(size[h]["med_density"]) for h in hemis])
    assert np.allclose(dens, d2, rtol=1e-9), "join density and covariate density disagree"
    vol = np.array([float(size[h]["med_soma_volume"]) for h in hemis])
    sadj = np.array([float(size[h]["med_density_size_adj"]) for h in hemis])
    depth = np.array([float(r["med_nUMI"]) for r in rows])
    assert len(hemis) == 32, f"expected the 32-unit cohort, got {len(hemis)}"
    mean, frac = load_pseudobulk(hemis, path=PSEUDO)

    # derived readouts: Nplp1 detected at 2,817 UMI (figure S3f x) and the trio geometric mean
    nd = {r["population"]: float(r["predicted_frac"]) for r in read_csv(RATES)
          if r["region"] == "nerve cord" and r["score"] == "Nplp1"}
    assert all(h in nd for h in hemis)
    extra = {"Nplp1 detected share (S4f)": np.array([nd[h] for h in hemis])}
    trio = np.vstack([mean[g] for g in ("amon", "Pal2", "7B2")])
    extra["trio geo-mean (amon, Pal2, 7B2)"] = np.exp(np.log(np.maximum(trio, 1e-6)).mean(0))
    say("gene_dcv_size_control.py -- does gene vs soma DCV density survive size and depth control?")
    say(f"partial controls: median BANC soma volume per unit; median Cachero nUMI per unit. "
        f"Matched null: K = {K_MATCH} genes nearest in (mean cp10k, detection) percentiles; "
        f"set null {N_SET:,} draws; bootstrap {N_BOOT:,} unit resamples.")
    r_h, s_h, scan_h, sum_h = analyse("hemilineage", hemis, dens, vol, depth, sadj, mean, frac, extra)

    # ---- hemilineage x neuromere ----
    import h5py
    with h5py.File(LOOM, "r") as f:
        dec = lambda k: np.array([x.decode() if isinstance(x, bytes) else str(x)  # noqa: E731
                                  for x in f["col_attrs"][k][:]])
        key = np.char.add(np.char.add(dec("hemilineage"), "|"), dec("soma_neuromere"))
        mat = dec("maturation") == "mature"
        numi = np.asarray(f["col_attrs"]["nUMI"][:], float)
    fz = {r["unit"]: r for r in read_csv(SIZE_F)}
    units_all = sorted(fz)
    mean_f, frac_f = load_pseudobulk(units_all, path=PSEUDO_FINE)
    probe = next(iter(mean_f.values()))
    keep, med_umi = [], []
    for i, u in enumerate(units_all):
        m = mat & (key == u)
        if np.isfinite(probe[i]) and m.sum() >= MIN_CELLS_FINE:
            keep.append(i); med_umi.append(float(np.median(numi[m])))
    units = [units_all[i] for i in keep]
    mean_f = {g: v[keep] for g, v in mean_f.items()}
    frac_f = {g: v[keep] for g, v in frac_f.items()}
    say(f"\nfine units: {len(units_all)} BANC units >= 10 neurons; {len(units)} with >= "
        f"{MIN_CELLS_FINE} mature Cachero cells")
    densf = np.array([float(fz[u]["med_density"]) for u in units])
    volf = np.array([float(fz[u]["med_soma_volume"]) for u in units])
    sadjf = np.array([float(fz[u]["med_density_size_adj"]) for u in units])
    r_f, s_f, _, sum_f = analyse("hemilineage x neuromere", units, densf, volf, np.array(med_umi),
                                 sadjf, mean_f, frac_f)
    say("  NB the fine units are not independent draws (neuromere copies of one hemilineage "
        "share lineage and type); read them as a check on the 32-unit result, not as extra power.")

    allrows = r_h + r_f
    cols = []
    for r in allrows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(allrows)
    with open(OUT_SETS, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(s_h[0].keys())); w.writeheader(); w.writerows(s_h + s_f)
    scols = list(scan_h[0].keys()) + [c for c in ("q_rho_raw", "fwer_rho_raw", "q_rho_vol", "fwer_rho_vol",
                                                  "q_rho_vol_depth", "fwer_rho_vol_depth",
                                                  "q_rho_sizeadj", "fwer_rho_sizeadj")
                                      if c not in scan_h[0]]
    with open(OUT_SCAN, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=scols, restval=""); w.writeheader(); w.writerows(scan_h)
    with open(OUT_TXT, "w") as fh:
        fh.write("\n".join(LOG) + "\n")
    print(f"wrote {OUT}, {OUT_SETS}, {OUT_SCAN}, {OUT_TXT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
