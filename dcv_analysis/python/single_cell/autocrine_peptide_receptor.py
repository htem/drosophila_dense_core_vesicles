#!/usr/bin/env python3
"""How many central-brain neurons carry the receptor for a peptide they themselves express?

Allen et al. 2026 per-cell cache (GSE296540, KCs excluded; written by R/analysis/allen_brain_peptides.R),
under the curated pairs in data/reference/peptide_receptor_pairs.csv (published as Supplemental Data 3).
Per scorable (peptide, receptor) pair: n_pep, n_rec, n_both, fraction of peptide cells with the
receptor, expected n_both under independence, obs/exp and a hypergeometric P, both raw (>= 1 read)
and depth-matched (`ds_`, binomial thinning to the 10th-percentile library, 1,071 UMI), since
co-detection rises with depth. Summary: share of neurons with >= 1 autocrine-capable pair, overall,
among cells with a peptide that has a receptor, and in the amon & svr & Cadps cohort.
"Autocrine-capable" = transcripts for both; an upper bound, not evidence of self-signalling.
Peptides with no receptor and `contested` pairs are reported as unscorable, not dropped.

  .venv-umap/bin/python python/single_cell/autocrine_peptide_receptor.py
Writes data/derived/single_cell/allen_autocrine_{pairs,summary}.csv
"""
from __future__ import annotations
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import csv
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from single_cell.build_single_cell_np_tables import cfg_path  # noqa: E402

BROAD = ("amon", "svr", "Cadps")


def allen_percell() -> str:
    cands = [os.path.join(os.environ.get("DCV_ALLEN_ROOT", ""), "allen_percell_brain.csv.gz"),
             os.path.join(cfg_path("allen_root"), "allen_percell_brain.csv.gz")]
    p = next((c for c in cands if c and os.path.exists(c)), "")
    if not p:
        sys.exit("allen_percell_brain.csv.gz not found ($DCV_ALLEN_ROOT / paths.csv allen_root); "
                 "regenerate with R/analysis/allen_brain_peptides.R")
    return p


def main() -> None:
    pairs = list(csv.DictReader(open(os.path.join(REPO, "data", "reference", "peptide_receptor_pairs.csv"))))
    src = allen_percell()
    print("reading", src, flush=True)
    pc = pd.read_csv(src, low_memory=False)
    N = len(pc)
    det_cols = {c[4:] for c in pc.columns if c.startswith("det_")}
    dm = pc["depth_matched"].to_numpy(dtype=bool)
    N_ds = int(dm.sum())
    print(f"{N:,} cells, {N_ds:,} depth-matched; {len(det_cols)} detected genes in cache", flush=True)

    usable, unscorable = [], []
    for r in pairs:
        pep, rec = r["peptide"], r["receptor"]
        if rec in ("NA", "") or r["basis"] == "contested":
            unscorable.append((pep, rec, r["basis"]))
            continue
        if pep in det_cols and rec in det_cols:
            usable.append(r)
        else:
            unscorable.append((pep, rec, "gene not in per-cell cache: " +
                               ", ".join(g for g in (pep, rec) if g not in det_cols)))
    print(f"{len(usable)} scorable pairs; {len(unscorable)} not scorable", flush=True)
    for u in unscorable:
        print("   not scorable:", u)

    def d(g):  return pc[f"det_{g}"].to_numpy(dtype=bool)
    def ds(g): return pc[f"ds_{g}"].to_numpy(dtype=bool)

    rows = []
    any_auto = np.zeros(N, bool); any_auto_ds = np.zeros(N, bool)
    n_pairs_cell = np.zeros(N, int)
    peps_with_rec = sorted({r["peptide"] for r in usable})
    any_pep_scorable = np.zeros(N, bool); any_pep_scorable_ds = np.zeros(N, bool)
    for p in peps_with_rec:
        any_pep_scorable |= d(p); any_pep_scorable_ds |= ds(p)
    for r in usable:
        pep, rec = r["peptide"], r["receptor"]
        a, b = d(pep), d(rec)
        both = a & b
        a2, b2 = ds(pep) & dm, ds(rec) & dm
        both2 = a2 & b2
        any_auto |= both; any_auto_ds |= both2; n_pairs_cell += both
        n_pep, n_rec, n_both = int(a.sum()), int(b.sum()), int(both.sum())
        exp = n_pep * n_rec / N
        n_pep2, n_rec2, n_both2 = int(a2.sum()), int(b2.sum()), int(both2.sum())
        exp2 = n_pep2 * n_rec2 / N_ds if N_ds else np.nan
        rows.append({
            "peptide": pep, "receptor": rec, "confidence": r["confidence"],
            "n_cells": N, "n_pep": n_pep, "n_rec": n_rec, "n_both": n_both,
            "frac_pep_cells_with_receptor": n_both / n_pep if n_pep else np.nan,
            "frac_all_cells_both": n_both / N,
            "expected_both_independent": exp, "obs_over_exp": n_both / exp if exp else np.nan,
            "p_hypergeom_enriched": float(hypergeom.sf(n_both - 1, N, n_pep, n_rec)) if n_pep and n_rec else np.nan,
            "n_cells_ds": N_ds, "n_pep_ds": n_pep2, "n_rec_ds": n_rec2, "n_both_ds": n_both2,
            "frac_pep_cells_with_receptor_ds": n_both2 / n_pep2 if n_pep2 else np.nan,
            "obs_over_exp_ds": n_both2 / exp2 if exp2 else np.nan,
            "p_hypergeom_enriched_ds": float(hypergeom.sf(n_both2 - 1, N_ds, n_pep2, n_rec2)) if n_pep2 and n_rec2 else np.nan,
        })
    pairs_df = pd.DataFrame(rows).sort_values("frac_pep_cells_with_receptor", ascending=False)
    out1 = os.path.join(REPO, "data", "derived", "single_cell", "allen_autocrine_pairs.csv")
    pairs_df.to_csv(out1, index=False, float_format="%.6g")

    broad = np.ones(N, bool); broad_ds = dm.copy()
    for g in BROAD:
        broad &= d(g); broad_ds &= ds(g)
    summ = [
        ("autocrine_capable_frac_all_neurons", any_auto.mean(), N,
         "fraction of all central-brain neurons carrying >= 1 (peptide, cognate receptor) pair, raw detection"),
        ("autocrine_capable_frac_all_neurons_ds", any_auto_ds[dm].mean(), N_ds,
         "same, depth-matched (thinned to 1,071 UMI), over depth-matched cells"),
        ("autocrine_capable_frac_of_peptide_cells", any_auto[any_pep_scorable].mean(), int(any_pep_scorable.sum()),
         "among neurons expressing >= 1 peptide that HAS a deorphanised receptor: fraction also carrying a cognate receptor, raw"),
        ("autocrine_capable_frac_of_peptide_cells_ds", any_auto_ds[any_pep_scorable_ds & dm].mean(), int((any_pep_scorable_ds & dm).sum()),
         "same, depth-matched"),
        ("autocrine_capable_frac_of_broad_peptidergic", any_auto[broad].mean(), int(broad.sum()),
         "among neurons passing the broad peptidergic panel (amon & svr & Cadps): fraction with >= 1 pair, raw"),
        ("autocrine_capable_frac_of_broad_peptidergic_ds", any_auto_ds[broad_ds].mean(), int(broad_ds.sum()),
         "same, depth-matched"),
        ("peptide_cells_frac_all_neurons", any_pep_scorable.mean(), N,
         "fraction of all neurons expressing >= 1 scorable peptide (denominator context)"),
        ("n_pairs_scorable", len(usable), N, "peptide-receptor pairs scored"),
        ("n_pairs_unscorable", len(unscorable), N, "pairs not scorable (orphan peptide, contested receptor, or gene absent from cache)"),
        ("median_pairs_per_autocrine_cell", float(np.median(n_pairs_cell[any_auto])) if any_auto.any() else np.nan, int(any_auto.sum()),
         "median number of distinct pairs per autocrine-capable cell"),
        ("max_pairs_per_cell", int(n_pairs_cell.max()), N, "most pairs in one cell"),
    ]
    summ_df = pd.DataFrame(summ, columns=["quantity", "value", "n", "description"])
    out2 = os.path.join(REPO, "data", "derived", "single_cell", "allen_autocrine_summary.csv")
    summ_df.to_csv(out2, index=False, float_format="%.6g")
    print("wrote", out1, "and", out2, flush=True)
    print(summ_df.to_string(index=False))
    print()
    print(pairs_df[["peptide", "receptor", "n_pep", "n_rec", "n_both", "frac_pep_cells_with_receptor",
                    "obs_over_exp", "p_hypergeom_enriched", "frac_pep_cells_with_receptor_ds", "obs_over_exp_ds"]]
          .to_string(index=False))


if __name__ == "__main__":
    main()
