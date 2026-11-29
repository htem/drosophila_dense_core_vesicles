#!/usr/bin/env python3
"""Whole-transcriptome scan (Cachero cord) vs BANC DCV on the FINER unit, hemilineage x neuromere.

The 32-hemilineage scan is underpowered; the fine key gives ~105 units. Per gene:
Spearman of pseudobulk expression against unit median DCV count and DCV-rich fraction, BH q.
Sub-units of one hemilineage are not independent, so a block-permutation null (DCV shuffled
between hemilineages, neuromere sub-units kept together) shows how many genes pass by chance.
Connectome targets (A1-A10 collapsed to A) come from R/analysis/unit_dcv_targets_fine.R.

Run: /opt/miniconda3/bin/python3 -u python/single_cell/unit_dcv_gene_scan_fine.py
"""
from __future__ import annotations
import csv, gzip, os, sys
import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from hemilineage_dcv_gene_scan import (spearman, rho_p, bh,   # noqa: E402
                                       build_pseudobulk, load_pseudobulk,
                                       PSEUDO_FINE, SCAN_FINE, TARGETS_FINE)

MIN_DETECT = 10


def main() -> int:
    tg = {}
    for r in csv.DictReader(open(TARGETS_FINE)):
        tg[r["unit"]] = (float(r["med_dcv_count"]), float(r["frac_rich"]), float(r["n"]))
    units = sorted(tg)
    print(f"connectome targets: {len(units)} units on hemilineage x neuromere", flush=True)

    if not os.path.exists(PSEUDO_FINE):
        print("pseudobulking the loom on the fine key (one slow pass; cached after)", flush=True)
        build_pseudobulk(units, fine=True, out_path=PSEUDO_FINE)
    mean, frac = load_pseudobulk(units, path=PSEUDO_FINE)
    print(f"  {len(mean):,} genes loaded", flush=True)

    # drop units with no mature loom cells (NaN columns), else the NaN gene filter rejects every gene
    probe = next(iter(mean.values()))
    have = {i for i, x in enumerate(probe) if np.isfinite(x)}
    keep = [i for i, u in enumerate(units) if u in tg and i in have]
    print(f"  units dropped for having no mature Cachero cells: "
          f"{sum(1 for i, u in enumerate(units) if u in tg and i not in have)}", flush=True)
    cnt = np.array([tg[units[i]][0] for i in keep])
    rich = np.array([tg[units[i]][1] for i in keep])
    n_units = len(keep)
    if n_units < 40:
        sys.exit(f"only {n_units} units carry both sides -- refusing to report a 'finer key' "
                 f"result that is not actually finer than the 32-unit version")
    print(f"  units with BOTH modalities: {n_units}", flush=True)

    recs = []
    for g, v in mean.items():
        v = np.asarray(v)[keep]
        det = np.asarray(frac[g])[keep]
        if np.isnan(v).any() or (det > 0).sum() < MIN_DETECT or np.nanstd(v) == 0:
            continue
        r_cnt = spearman(v, cnt)
        recs.append({"gene": g,
                     "rho_dcv_count": round(r_cnt, 4),
                     "rho_dcv_rich": round(spearman(v, rich), 4),
                     "n_units": n_units,
                     "n_units_detected": int((det > 0).sum()),
                     "p": rho_p(r_cnt, n_units)})
    print(f"  scanned {len(recs):,} genes", flush=True)
    qs = bh([d["p"] for d in recs])
    for d, q in zip(recs, qs):
        d["q_BH"] = round(float(q), 6)
        d["p"] = round(d["p"], 8)
    recs.sort(key=lambda d: -abs(d["rho_dcv_count"]))
    with open(SCAN_FINE, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(recs[0].keys()))
        w.writeheader(); w.writerows(recs)
    # Block-permutation null: shuffle DCV between HEMILINEAGES, keeping neuromere sub-units
    # together. If the fine key only split correlated copies, the null would pass as many genes.
    rng = np.random.default_rng(1)
    hemi = np.array([units[i].split("|")[0] for i in keep])
    uh = sorted(set(hemi))
    null_counts = []
    for _ in range(20):
        perm = dict(zip(uh, rng.permutation(uh)))
        # move each unit's DCV to the unit holding the same neuromere of the permuted hemilineage
        src = {(units[i].split("|")[0], units[i].split("|")[1]): cnt[j]
               for j, i in enumerate(keep)}
        shuffled = np.array([src.get((perm[units[i].split("|")[0]], units[i].split("|")[1]),
                                     np.nan) for i in keep])
        ok = np.isfinite(shuffled)
        if ok.sum() < 40:
            continue
        ps = []
        for g, v in mean.items():
            v = np.asarray(v)[keep]
            if np.isnan(v).any() or np.nanstd(v) == 0:
                continue
            ps.append(rho_p(spearman(v[ok], shuffled[ok]), int(ok.sum())))
        qq = bh(ps)
        null_counts.append(int((np.asarray(qq) < 0.05).sum()))
    if null_counts:
        print(f"\n  BLOCK-PERMUTATION NULL (shuffle DCV between hemilineages, sub-units kept "
              f"together), {len(null_counts)} draws:")
        print(f"    genes at q < 0.05 under the null: median {int(np.median(null_counts))}, "
              f"max {max(null_counts)}", flush=True)

    sig = [d for d in recs if d["q_BH"] < 0.05]
    print(f"\nwrote {SCAN_FINE} ({len(recs):,} genes)")
    print(f"  q < 0.05: {len(sig)}   (the 32-unit run gave 20)")
    for d in sig[:12]:
        print("    %-16s rho=%+.3f  q=%.5f" % (d["gene"], d["rho_dcv_count"], d["q_BH"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
