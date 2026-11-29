#!/usr/bin/env python3
"""Define the SIFa CORE target set from per-neuron enrichment, with the reproducibility 3-axis filter.

Neurons are ranked by enrichment against the neuropil co-location null (sifa_enrichment.py); a cell
type is CORE only if it is reproducibly enriched:
  - >= 50% of the type's members apposed (obs >= MIN_OBS), on BOTH hemispheres  (reproducibility tenet)
  - among apposed members: median enrichment >= EMIN and median q < QMAX
  - dosage: median apposed-member obs >= OBS_FLOOR and median pct_own (obs/n_postsyn) >= PCT_FLOOR
The all-member apposed fraction is the parameter-free discriminator that exposes the optic-lobe columnar
lattice (only ~1-3% of members apposed, median member obs 0) as co-fasciculation, not targeting.
Outputs: data/derived/sifa/sifa_enrichment_by_type.csv (all types) and data/derived/sifa/sifa_core_targets.csv.

  <venv>/python python/cytonemes/sifa_core_set.py
"""
import argparse, numpy as np, pandas as pd
import pyarrow.feather as pf

# the .csv.gz that sifa_enrichment.py writes (not the plain .csv)
ENR = "data/derived/sifa/sifa_enrichment_by_neuron.csv.gz"
SIFAR = "data/derived/sifa/sifaR_known_types.csv"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--emin", type=float, default=2.0)
    ap.add_argument("--qmax", type=float, default=0.05)
    ap.add_argument("--min_obs", type=int, default=5, help="a member counts as apposed at obs >= this")
    ap.add_argument("--obs_floor", type=float, default=15.0, help="median apposed-member obs (dosage)")
    ap.add_argument("--pct_floor", type=float, default=0.01, help="median apposed-member obs/n_postsyn")
    ap.add_argument("--frac_app", type=float, default=0.5, help="min fraction of members apposed")
    args = ap.parse_args()

    d = pd.read_csv(ENR, dtype={"root_783": str})
    # Pool connectivity types ("_" + one lower-case letter, e.g. lLN2P_a) into their cell type
    # (ASB, 2026-09-28). This changes the result: it took the core set from 9 types to 6.
    d["cell_type"] = d.cell_type.astype(str).str.replace(r"_[a-z]$", "", regex=True)
    d["pct_own"] = d.obs_in_range / d.n_postsyn
    d["apposed"] = d.obs_in_range >= args.min_obs

    def agg(g):
        # per cell type: apposed-member counts, hemisphere coverage and median enrichment/dosage
        app = g[g.apposed]
        sides_app = set(app.side.dropna())
        return pd.Series(dict(
            n_total=g.root_783.nunique(),
            n_apposed=len(app),
            frac_apposed=len(app) / len(g),
            both_hemis=({"left", "right"} <= sides_app),
            n_sides_present=g.side.nunique(),
            med_enrich_app=app.enrichment.median() if len(app) else 0.0,
            med_obs_app=app.obs_in_range.median() if len(app) else 0.0,
            med_pct_own_app=app.pct_own.median() if len(app) else 0.0,
            med_q_app=app.qval.median() if len(app) else 1.0,
            med_obs_all=g.obs_in_range.median(),      # parameter-free discriminator (optic -> 0)
        ))

    ct = d.groupby(["cell_type", "super_class"]).apply(agg, include_groups=False).reset_index()
    # unilateral types (only one side exists in the brain) can't fail both_hemis for a missing side
    ct["hemi_ok"] = ct.both_hemis | (ct.n_sides_present <= 1)
    ct["core"] = (
        (ct.frac_apposed >= args.frac_app) & ct.hemi_ok &
        (ct.med_enrich_app >= args.emin) & (ct.med_q_app < args.qmax) &
        (ct.med_obs_app >= args.obs_floor) & (ct.med_pct_own_app >= args.pct_floor)
    )
    core = ct[ct.core].sort_values("med_enrich_app", ascending=False)

    # SIFaR receptor status for the core types (the receptor half of the story)
    sr = pd.read_csv(SIFAR)[["cell_type", "sifaR_log1p", "level"]]
    core = core.merge(sr, on="cell_type", how="left")
    ct = ct.merge(sr, on="cell_type", how="left")

    ct.to_csv("data/derived/sifa/sifa_enrichment_by_type.csv", index=False)
    core.to_csv("data/derived/sifa/sifa_core_targets.csv", index=False)

    show = ["cell_type", "super_class", "n_total", "n_apposed", "frac_apposed", "both_hemis",
            "med_enrich_app", "med_obs_app", "med_pct_own_app", "level"]
    pd.set_option("display.width", 200, "display.max_columns", 20)
    print(f"CORE SET: {len(core)} cell types (3-axis filter: frac_apposed>={args.frac_app} both hemis; "
          f"median enrichment>={args.emin} & q<{args.qmax}; median obs>={args.obs_floor} & pct_own>={args.pct_floor})\n")
    print(core[show].round(3).to_string(index=False))

    print("\n--- contrast: the co-located bulk that the filter (correctly) rejects ---")
    def line(name, mask):
        s = d[mask]
        st = ct[ct.cell_type.isin(s.cell_type.unique())]
        print(f"  {name:24s}: median all-member obs={s.obs_in_range.median():.0f}, "
              f"median enrichment={s.enrichment.median():.2f}, "
              f"types core={st.core.sum()}/{st.cell_type.nunique()}")
    line("optic columnar (T/Tm/Mi/L)", d.cell_type.astype(str).str.match(r"^(T\d|Tm|Mi|L\d|C\d|Dm)"))
    line("antennal lobe (lLN2/*PN)", d.cell_type.astype(str).str.match(r"^lLN2|.*_[al]PN$|.*vPN"))

    print("\n--- SIFaR cross-check: do the core types carry the receptor? ---")
    print(core[["cell_type", "super_class", "med_enrich_app", "level", "sifaR_log1p"]].to_string(index=False))
    print("(SIFaR level is NA where the type is not in the measured canary set; apposition and receptor "
          "are largely decoupled - proximity maps release, receptor defines response.)")


if __name__ == "__main__":
    main()
