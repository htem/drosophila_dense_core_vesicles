#!/usr/bin/env python3
"""How much of each peptide's single-cell "expression" rests on a single (possibly ambient) read?

Detection in the single-cell chain is `value > 0`, so one read makes a cell positive (ASB,
2026-08-28: a rare peptide such as SIFa can be thrown by one spurious transcript). There is no
soup model (SoupX, CellBender, decontX) anywhere. This audit reports, per curated peptide: cells
positive at each read threshold in LEVELS, the share of positives resting on ONE read, and the
median reads among positives (a real producer carries tens to hundreds). It reports only; which
threshold the paper adopts is ASB's call.

Cells are pooled across the Cachero stages, NOT summed per stage: ambient contamination is a
property of the droplet suspension, not of developmental time, so pooling is correct here.

Raw counts: Allen brain from log1p(CP10K) as expm1(x) * nUMI / 1e4; Cachero cord from the loom.
    python3 python/single_cell/ambient_transcript_audit.py
Writes: data/derived/single_cell/ambient_transcript_audit.csv
"""
from __future__ import annotations
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import os
import subprocess
import sys

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from single_cell.build_single_cell_np_tables import resolve_gene_symbols  # noqa: E402  (the project gene-symbol rule)
from single_cell.np_rich_rule_prevalence import ALIASES, PEPTIDE_GENES, PEPTIDE_MATCH_SPELLINGS  # noqa: E402

OUT = os.path.join(REPO, "data", "derived", "single_cell", "ambient_transcript_audit.csv")
# Read thresholds reported per gene. 1 = the rule used everywhere today.
LEVELS = (1, 2, 3, 5, 10)


def allen_root() -> str:
    r = subprocess.run(["Rscript", "-e", 'source("R/startup/gcs_functions.R");cat(dcv_ext("allen_et_al_2026"))'],
                       capture_output=True, text=True, cwd=REPO)
    return r.stdout.strip().split("\n")[-1]


def audit_rows(cnt, genes, tissue):
    """One row per gene: how much of its 'expression' is a single read.

    `cnt` is cells x genes in READS. The brain arm back-converts log1p(CP10K) and is therefore
    integer up to rounding, which is why every comparison is against k - 0.5 rather than k; the cord
    arm reads true integer counts out of the loom and the same comparison is exact there.
    """
    n = cnt.shape[0]
    rows = []
    for j, g in enumerate(genes):
        v = cnt[:, j]
        pos = v > 0.5
        rows.append({
            "tissue": tissue, "gene": g, "n_cells": n, "n_pos": int(pos.sum()),
            "pct_cells_pos": 100 * pos.mean(),
            "pct_of_pos_single_read": 100 * float((v[pos] < 1.5).mean()) if pos.any() else np.nan,
            "median_reads_in_pos": float(np.median(v[pos])) if pos.any() else np.nan,
            "max_reads": float(v.max()),
            **{"pct_cells_ge_%d" % k: 100 * float((v >= k - 0.5).mean()) for k in LEVELS},
        })
    return rows


def cord_rows():
    """The same audit for the nerve cord (Cachero loom), on the mature, hemilineage-annotated cells
    that aminergic_np_coexpression.py scores. Returns [] with a loud warning if the 2.9 GB loom is
    absent, so an empty cord arm is never read as 'the cord is clean'.
    """
    try:
        import h5py
        sys.path.insert(0, os.path.join(REPO, "python"))
        from aminergic_np_coexpression import cfg_path
        loom = os.path.join(cfg_path("cachero_root"), "VNC.neurons.loom")
        if not os.path.exists(loom):
            raise FileNotFoundError(loom)
    except Exception as exc:                                   # noqa: BLE001
        print("WARNING: cord ambient arm SKIPPED (%s). The CSV then covers the BRAIN ONLY and a "
              "cord gene will simply be missing from it -- do not read that as a clean cord."
              % exc, file=sys.stderr)
        return []
    import re
    with h5py.File(loom, "r") as f:
        dec = lambda a: np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a[:]])
        gsym = dec(f["row_attrs"]["Gene"]); ca = f["col_attrs"]
        matur = dec(ca["maturation"]); hemi = dec(ca["hemilineage"])
        m = np.array([bool(re.search("mature", x, re.I)) and not re.search("immature", x, re.I)
                      for x in matur])
        m &= ~np.isin(hemi, ["NA", "nan", "", "Unclassified"])
        # The project gene-symbol rule (exact incl. the panel aliases, then a unique
        # case-insensitive match); columns keep the ATLAS symbol, as before.
        res = resolve_gene_symbols(PEPTIDE_GENES, gsym, aliases=ALIASES, context="Cachero VNC loom")
        want = [res[g] for g in PEPTIDE_GENES if g in res]
        cnt = np.column_stack([np.asarray(f["matrix"][res.index[g], :])[m].astype(np.float64)
                               for g in PEPTIDE_GENES if g in res])
    print("  %d of %d curated peptides present in the nerve-cord loom, %d mature cells"
          % (len(want), len(PEPTIDE_GENES), int(m.sum())))
    return audit_rows(cnt, want, "nerve cord")


def main() -> int:
    path = os.path.join(allen_root(), "allen_percell_expr_brain.csv.gz")
    if not os.path.exists(path):
        sys.exit("ambient_transcript_audit: %s ABSENT (R/analysis/allen_brain_peptides.R)" % path)
    hdr = pd.read_csv(path, nrows=0).columns.tolist()
    # MATCH ON SPELLINGS, REPORT ON GENES. An atlas may write `burs` where the panel writes
    # `Burs`; matching on the 52 panel spellings alone would drop that column silently and
    # under-report coverage as if the gene were absent.
    cols = [c for c in hdr if c.startswith("expr_") and c[5:] in set(PEPTIDE_MATCH_SPELLINGS)]
    if not cols:
        sys.exit("ambient_transcript_audit: no curated peptide columns in " + path)
    print("  %d of %d curated peptides present in the central-brain cache"
          % (len(cols), len(PEPTIDE_GENES)))
    df = pd.read_csv(path, usecols=["nUMI"] + cols, low_memory=False)
    umi = df["nUMI"].to_numpy(np.float64)[:, None]
    # log1p cp10k -> approximate raw counts. Integer-valued up to rounding, which is why every
    # comparison below is against k - 0.5 rather than k.
    cnt = np.expm1(df[cols].to_numpy(np.float32)) * umi / 1e4
    n = len(df)
    print("  %d central-brain neurons, median nUMI %.0f" % (n, np.median(umi)))

    rows = audit_rows(cnt, [c[5:] for c in cols], "central brain")
    rows += cord_rows()
    out = pd.DataFrame(rows).sort_values(["tissue", "pct_of_pos_single_read"],
                                         ascending=[True, False])

    # The paper's rule, at each read threshold: >= k reads of >= 1 curated peptide.
    rule = {k: 100 * float((cnt >= k - 0.5).any(1).mean()) for k in LEVELS}
    print("\n  'peptidergic by transcript' (>= 1 curated peptide), by read threshold:")
    for k in LEVELS:
        print("     >= %-2d read(s): %5.1f%%%s" % (k, rule[k], "   <- the rule in force" if k == 1 else ""))
    out.attrs["rule"] = rule
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    out.to_csv(OUT, index=False, float_format="%.4g")
    print("\n  wrote " + OUT)
    print(out.head(12)[["gene", "pct_cells_pos", "pct_of_pos_single_read",
                        "median_reads_in_pos", "max_reads"]].round(1).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
