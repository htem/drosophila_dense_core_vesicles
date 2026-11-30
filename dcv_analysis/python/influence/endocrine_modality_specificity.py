#!/usr/bin/env python3
"""Is sensory drive onto endocrine cells ENDOCRINE-SPECIFIC, or just where they live?

Theresa's draft claims aorta and hemolymph sensory neurons strongly influence brain and VNC
endocrine cells, but also that they influence DCV-rich and DCV-poor motor neurons alike. This
tests endocrine specificity: per (sensory modality x region), a two-sided Mann-Whitney on raw
influence between endocrine neurons and region-matched controls, using the per-neuron influence
table written by endocrine_sensory_modality.py (pooled seeding, seed_side == "both").

--strict drops control neurons whose cell-type median soma NP-DCV density (`ct_median_np_dcv` in the
sets file) is at or above the BANC NP cut (data/thresholds/peptidergic_threshold.json `banc`, fitted on
soma_np_dcv_density), i.e. the DCV-rich types that are controls only because their output is high.
Like is compared with like: the sets file carries the NP median, and the cut is the NP cut. The
endocrine side is not rebuilt, so a result surviving --strict is a lower bound on the contrast.

Run:  python3 python/influence/endocrine_modality_specificity.py [--strict]
Writes data/banc/endocrine_modality_specificity[_strict].csv
"""
import json
import os
import pandas as pd
import pyarrow.feather as feather
from scipy.stats import mannwhitneyu

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA = os.path.join(ROOT, "data", "banc")
INF  = os.path.join(DATA, "endocrine_sensory_modality.feather")
SETS = os.path.join(DATA, "endocrine_sensory_modality_sets.csv")
OUT  = os.path.join(DATA, "endocrine_modality_specificity%s.csv"
                    % ("_strict" if "--strict" in __import__("sys").argv else ""))
MIN_N = 10
STRICT = "--strict" in __import__("sys").argv


def main():
    for p in (INF, SETS):
        if not os.path.exists(p):
            raise SystemExit(f"{p} absent -- it is Theresa's run; regenerate with "
                             "python/influence/endocrine_sensory_modality.py")
    sets = pd.read_csv(SETS, dtype={"root_id": str})
    inf = feather.read_table(INF).to_pandas()
    inf["root_id"] = inf["root_id"].astype(str)
    # --strict: remove control neurons at or above the paper's cut (see docstring). NP median vs NP cut.
    if STRICT:
        tj = json.load(open(os.path.join(ROOT, "data", "thresholds", "peptidergic_threshold.json")))
        if tj.get("density_metric") != "soma_np_dcv_density" or "ct_median_np_dcv" not in sets.columns:
            raise SystemExit("--strict compares the sets file's ct_median_np_dcv with the NP cut: the threshold json must say "
                             "density_metric soma_np_dcv_density and the sets file must carry ct_median_np_dcv (rerun "
                             "python/influence/endocrine_sensory_modality.py).")
        thr = float(tj["banc"])
        drop = sets[(sets.group == "control") & (sets.ct_median_np_dcv >= thr)]
        print(f"--strict: NP cut {thr:.6g}; dropping {len(drop):,} of "
              f"{(sets.group == 'control').sum():,} control neurons whose cell-type median soma NP-DCV density is at "
              f"or above it ({(sets.dcv_rich & (sets.group == 'control')).sum():,} flagged dcv_rich in the sets file, "
              "which uses the same cut with >)")
        sets = sets[~sets.root_id.isin(drop.root_id)]

    # Pooled seeding only; the per-side rows would double-count every neuron.
    d = inf[inf.seed_side == "both"].merge(
        sets[["root_id", "group", "region_grp"]], on="root_id", how="inner")

    rows = []
    for mod in sorted(d.modality.unique()):
        for reg in ["brain", "nerve cord"]:
            s = d[(d.modality == mod) & (d.region_grp == reg)]
            e = s[s.group == "endocrine"]["influence"]
            c = s[s.group == "control"]["influence"]
            if len(e) < MIN_N or len(c) < MIN_N:
                continue
            _, p = mannwhitneyu(e, c, alternative="two-sided")
            me, mc = e.median(), c.median()
            rows.append(dict(modality=mod, region=reg, n_endocrine=len(e), n_control=len(c),
                             median_endocrine=me, median_control=mc,
                             direction=("higher" if me > mc else
                                        "lower" if me < mc else "tied_at_zero"),
                             p_value=p))
    out = pd.DataFrame(rows)
    out.to_csv(OUT, index=False)
    hi = (out.direction == "higher").sum()
    lo = (out.direction == "lower").sum()
    tz = (out.direction == "tied_at_zero").sum()
    print(f"wrote {OUT} -- {len(out)} modality x region tests: "
          f"{hi} endocrine ABOVE the region-matched control, {lo} BELOW, {tz} tied at zero")
    if hi:
        print("  ABOVE: " + "; ".join(
            f"{r.modality} [{r.region}]" for r in out[out.direction == "higher"].itertuples()))


if __name__ == "__main__":
    main()
