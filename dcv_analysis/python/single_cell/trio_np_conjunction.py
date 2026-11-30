#!/usr/bin/env python3
"""Per-cell PROCESSING x CARGO conjunction: the trio detected AND >= 1 neuropeptide precursor.

ASB: "Add transcriptome bars that can be stated per cell, Amon + neuropeptide." With the rule
switch the processing term is the trio, so per cell: (a) amon/Pal2/7B2 detected (three forms) AND
(b) >= 1 canonical neuropeptide precursor detected, at one common depth.
The conjunction is much lower than the NP-only rate, so both (and trio-only) get their own
column and must never be swapped.
Depth: 1,071 UMI for every arm (the Croset lane's target), NOT figure 2(a)'s 2,817 UMI, so these
are not on the same depth as panel 2(a)'s bars.
Canonical panel: read from data/derived/single_cell/croset_prevalence_full_panel.csv (`canonical precursor`), so it
matches the NP-only rate's genes (spab, Nplp1, jeb excluded; ASB 2026-09-21).
Stage is confounded with region: brain is adult (Allen 2026), optic and cord are pupal.

Writes data/derived/single_cell/trio_np_conjunction_rates.csv.
"""
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import os
import sys

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from common.dcv_paths import dcv_path  # noqa: E402
PANEL_CLASS = os.path.join(REPO, "data/derived", "single_cell/croset_prevalence_full_panel.csv")
OUT = os.path.join(REPO, "data", "derived", "single_cell", "trio_np_conjunction_rates.csv")
TARGET = 1071.0
SEED = 0
TRIO = ["amon", "Pal2", "7B2"]

# thinning is imported from croset_replication.py (same draw, shallow cells excluded) so (a) and
# (b) are built the same way as the lane's table; no local fallback
try:
    from croset_replication import thin
except Exception as exc:                                        # noqa: BLE001
    sys.exit(f"cannot import thin() from python/single_cell/croset_replication.py ({exc}). NOT falling back "
             f"to a local reimplementation -- the point of importing it is that (a) and (b) be "
             f"formed by the same construction.")


def canonical_genes():
    """The canonical precursor panel, read from the lane's own classification table."""
    if not os.path.exists(PANEL_CLASS):
        sys.exit(f"{PANEL_CLASS} absent -- run python/single_cell/croset_replication.py first. The panel is "
                 f"NOT hand-listed here on purpose.")
    t = pd.read_csv(PANEL_CLASS)
    g = sorted(set(t.loc[t.classification == "canonical precursor", "gene"]))
    if not g:
        sys.exit(f"{PANEL_CLASS} carries no rows classified 'canonical precursor'.")
    return g


def forms(det, cols):
    """{form: per-cell bool} for "all 3", ">= 2 of 3" and "any of 3" trio genes detected.

    All three are reported: at this shallow depth "all 3" is especially punishing."""
    idx = [cols.index(g) for g in TRIO if g in cols]
    if len(idx) != len(TRIO):
        missing = [g for g in TRIO if g not in cols]
        sys.exit(f"trio incomplete in this arm (missing {missing}) -- refusing to build the "
                 f"conjunction from a subset of the module.")
    sub = det[:, idx]
    return {"all 3": sub.all(axis=1),
            ">= 2 of 3": sub.sum(axis=1) >= 2,
            "any of 3": sub.any(axis=1)}


def arm_rows(region, stage, det, cols, canon, n_input):
    """One row per processing form, plus the NP-only and trio-only rates that bound it."""
    npc = [c for c in canon if c in cols]
    if not npc:
        sys.exit(f"{region}: none of the canonical panel is in this arm's columns.")
    any_np = det[:, [cols.index(g) for g in npc]].any(axis=1)
    out = []
    for form, hit in forms(det, cols).items():
        both = hit & any_np
        out.append(dict(
            region=region, stage=stage, depth_umi=int(TARGET), processing_form=form,
            n_cells_input=int(n_input), n_cells_at_depth=int(det.shape[0]),
            n_canonical_np_genes=len(npc),
            # the three quantities, never merged into one column
            pct_trio_only=round(100 * float(hit.mean()), 3),
            pct_any_np_only=round(100 * float(any_np.mean()), 3),
            pct_conjunction=round(100 * float(both.mean()), 3),
            # conjunction as a share of each term alone
            frac_of_np_only=round(float(both.mean() / any_np.mean()), 4) if any_np.any() else "",
            frac_of_trio_only=round(float(both.mean() / hit.mean()), 4) if hit.any() else "",
        ))
    return out


rows = []

# ---- ADULT CENTRAL BRAIN: Allen's cached ds_ columns, already thinned to 1,071 -------------
p = os.path.join(dcv_path("allen_root"), "allen_percell_brain.csv.gz")
canon = canonical_genes()
head = pd.read_csv(p, nrows=1)
panel = [g for g in canon + TRIO if f"ds_{g}" in head.columns]
need = [c for c in ["nUMI", "tissue", "depth_matched"] if c in head.columns]
d = pd.read_csv(p, usecols=need + [f"ds_{g}" for g in panel])
n_in = len(d)
d = d[d.depth_matched.astype(bool) & (d.tissue == "central_brain")].reset_index(drop=True)
det = d[[f"ds_{g}" for g in panel]].to_numpy(bool)
rows += arm_rows("central brain", "adult", det, panel, canon, n_in)
print(f"central brain (adult): {len(d):,} of {n_in:,} cells at depth, "
      f"{len([g for g in canon if g in panel])} canonical NP genes present")

# ---- PUPAL OPTIC LOBE and PUPAL NERVE CORD: raw counts, thinned here ----------------------
for region, pq in (("optic lobe", "/tmp/optic/optic_panel_full.parquet"),
                   ("nerve cord", "/tmp/cord_panel_full.parquet")):
    if not os.path.exists(pq):
        print(f"{region}: {pq} absent -- ARM OMITTED, not substituted from a cache thinned to "
              f"a different target", file=sys.stderr)
        continue
    t = pd.read_parquet(pq)
    if region == "optic lobe" and "class" in t.columns:
        # neurons only (class "N", not "neuron"), matching the lane's optic row; the count
        # check below confirms the same cell set
        t = t[t["class"] == "N"].reset_index(drop=True)
        assert len(t) == 162709, f"optic neuron count {len(t)} != the lane's 162,709"
    panel = [g for g in canon + TRIO if g in t.columns]
    n_in = len(t)
    det, deep = thin(t[panel].to_numpy(np.int64), t.nUMI.to_numpy(float))
    # keep only cells that cleared the depth: thin() zeroes shallow rows, which would otherwise
    # count as negatives (the brain arm is already subset by `depth_matched`)
    rows += arm_rows(region, "pupal", det[deep], panel, canon, n_in)
    print(f"{region} (pupal): {int(deep.sum()):,} of {n_in:,} cells at depth, "
          f"{len([g for g in canon if g in panel])} canonical NP genes present")

out = pd.DataFrame(rows)
assert len(out), "no arm produced rows"
out.to_csv(OUT, index=False)
print(f"\nwrote {OUT} ({len(out)} rows)")
print(out[["region", "stage", "processing_form", "n_cells_at_depth", "pct_trio_only",
           "pct_any_np_only", "pct_conjunction", "frac_of_np_only"]].to_string(index=False))
