#!/usr/bin/env python3
"""Calibrate DCV+ / DCV- on the LOAD measure, and screen for axon-channel cell types.

Neurons need >= 100 own DCV detections in axon + dendrite (ASB, 2026-08-28). `median_load_250`
(from compute_presynapse_dcv_load.py) sums exp(-d/250 nm) over a neuron's own vesicles within
3 um of each presynapse, so it is graded rather than a binary nearest-vesicle call; it tracks
volumetric DCV density (DCV per um3) and little else.

log10(load) is unimodal, so there is no natural cut: the DCV- / hinterland / DCV+ bands are the
pooled (axon + dendrite) tertiles, a stated convention. A neuron is an axon channel if its axon is
DCV+ and its dendrite DCV-; a cell type (>= 8 qualifying neurons) is called on its median loads.
Neuron volumes (fafbseg::flywire_l2volume) cover only part of FAFB; they add DCV per um3 but do
not affect the bands.

Inputs : data/fafb/fafb_783_presyn_load_by_compartment_all.csv  (python/presynapse/compute_presynapse_dcv_load.py --population)
         data/fafb/fafb_783_meta.feather, data/fafb/fafb_neuron_volumes.csv
         gs://brain-and-nerve-cord_exports/dcv/fafb_783_soma_dcv_density_scores_reannot_v2.parquet
Outputs: data/fafb/fafb_783_dcv_load_bands.csv           per neuron: loads, bands, channel call
         data/fafb/fafb_783_axon_channel_types_load.csv  the type-level screen (passing types)
         data/derived/presynapse/fafb_783_dcv_load_types_all.csv       every type, for the figure panel
Run    : python3 python/presynapse/dcv_load_channel_calibration.py
"""
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import os
import numpy as np
import pandas as pd
from fetch.fetch_data import o2_root   # O2 copy, else the public copy

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CMP = os.path.join(REPO, "data", "fafb", "fafb_783_presyn_load_by_compartment_all.csv")
META = os.path.join(REPO, "data", "fafb", "fafb_783_meta.feather")
VOL = os.path.join(REPO, "data", "fafb", "fafb_neuron_volumes.csv")
OUT_N = os.path.join(REPO, "data", "fafb", "fafb_783_dcv_load_bands.csv")
OUT_T = os.path.join(REPO, "data", "fafb", "fafb_783_axon_channel_types_load.csv")
OUT_T_ALL = os.path.join(REPO, "data", "derived", "presynapse", "fafb_783_dcv_load_types_all.csv")

MIN_DCV = 100          # ASB: >= 100 detections per neuron, axon + dendrite
MIN_MEMBERS = 8
LO_Q, HI_Q = 1 / 3, 2 / 3   # the bands ARE the pooled tertiles; see the docstring

for p in (CMP, META):
    if not os.path.exists(p):
        raise SystemExit(f"{p} is absent -- run its producer first; nothing is substituted.")

d = pd.read_csv(CMP, dtype={"pre": str})
w = d.pivot_table(index="pre", columns="pre_label",
                  values=["n_syn", "median_load_250"], aggfunc="first")
w.columns = [f"{a}_{b[:2]}" for a, b in w.columns]
w = w.join(d.groupby("pre").n_dcv.first()).reset_index()
g = w[w.n_dcv >= MIN_DCV].copy()
print(f"neurons with both compartments {len(w):,}; with >= {MIN_DCV} own DCVs {len(g):,}")

pooled = pd.concat([g.median_load_250_ax, g.median_load_250_de])
pooled = pooled[pooled > 0]
LO, HI = float(pooled.quantile(LO_Q)), float(pooled.quantile(HI_Q))
print(f"bands from the pooled compartment distribution: DCV- <= {LO:.3f} < hinterland < {HI:.3f} <= DCV+")


def band(x):
    """Load -> 'DCV-' / 'hinterland' / 'DCV+' using the pooled tertiles LO, HI."""
    return np.where(x <= LO, "DCV-", np.where(x >= HI, "DCV+", "hinterland"))


g["band_axon"] = band(g.median_load_250_ax)
g["band_dend"] = band(g.median_load_250_de)
g["channel"] = np.where((g.band_axon == "DCV+") & (g.band_dend == "DCV-"), "axon_channel",
               np.where((g.band_dend == "DCV+") & (g.band_axon == "DCV-"), "dendrite_channel",
                        "neither"))
print(g.channel.value_counts().to_string())

meta = pd.read_feather(META)
meta["pre"] = meta.fafb_783_id.astype(str)
g = g.merge(meta[["pre", "cell_type"]].drop_duplicates("pre"), on="pre", how="left")
if os.path.exists(VOL):
    v = pd.read_csv(VOL, dtype={"root_783": str}).rename(columns={"root_783": "pre"})
    g = g.merge(v.assign(neuron_vol_um3=v.volume_nm3 / 1e9)[["pre", "neuron_vol_um3"]],
                on="pre", how="left")
    g["dcv_per_um3"] = g.n_dcv / g.neuron_vol_um3
    print(f"neuron volume available for {int(g.neuron_vol_um3.notna().sum()):,} of {len(g):,} "
          f"({100 * g.neuron_vol_um3.notna().mean():.0f}%) -- fafbpipeline is extending this")
g.to_csv(OUT_N, index=False)

# type-median soma DCV density (largest soma per neuron), for the panel's colour scale
# The O2 pin first (no download; the 2026-11-03 figure 3 NP rebuild failed here because dcvssl has no gcsfs), then GCS.
PIN = os.path.join(o2_root(),
                   "pinned_exports_v2_20261027", "fafb_783_soma_dcv_density_scores_reannot_v2.parquet")
try:
    if os.path.exists(PIN):
        sd = pd.read_parquet(PIN)
        print(f"somatic density from the O2 pin {PIN}")
    else:
        print(f"  WARNING no O2 pin at {PIN} -- reading the soma scores from GCS")
        import gcsfs
        fs = gcsfs.GCSFileSystem(token="google_default")
        with fs.open("brain-and-nerve-cord_exports/dcv/fafb_783_soma_dcv_density_scores_reannot_v2.parquet", "rb") as f:
            sd = pd.read_parquet(f)
    sd["pre"] = sd.fafb_783_id.astype(str)
    sd = sd.sort_values("soma_vol_nm3", ascending=False).drop_duplicates("pre")
    gg = g.merge(sd[["pre", "dcv_density_score"]], on="pre", how="left")
    soma = (gg.dropna(subset=["cell_type", "dcv_density_score"])
              .groupby("cell_type").dcv_density_score.median()
              .rename("soma_dcv_density").reset_index())
    print(f"somatic density joined for {len(soma):,} cell types")
except Exception as e:                       # noqa: BLE001
    print(f"  WARNING somatic density unavailable ({e}) -- the type table omits it and figure 6 "
          f"will color every point gray rather than guessing")
    soma = None

t = (g.dropna(subset=["cell_type"]).groupby("cell_type")
       .agg(n_neurons=("pre", "size"),
            frac_axon_channel=("channel", lambda s: (s == "axon_channel").mean()),
            med_load_axon=("median_load_250_ax", "median"),
            med_load_dend=("median_load_250_de", "median")).reset_index())
t = t[t.n_neurons >= MIN_MEMBERS].copy()
t["band_axon"] = band(t.med_load_axon)
t["band_dend"] = band(t.med_load_dend)
t["axon_channel"] = (t.band_axon == "DCV+") & (t.band_dend == "DCV-")
t["lo_band"], t["hi_band"] = LO, HI
if soma is not None:
    t = t.merge(soma, on="cell_type", how="left")
# write EVERY type too: the figure panel draws the whole cloud against the bands
t.sort_values("frac_axon_channel", ascending=False).to_csv(OUT_T_ALL, index=False)
sel = t[t.axon_channel].sort_values("frac_axon_channel", ascending=False)
sel.to_csv(OUT_T, index=False)
print(f"\n{len(t):,} types with >= {MIN_MEMBERS} qualifying neurons; "
      f"{len(sel)} have a DCV+ axon and a DCV- dendrite at the type median:")
print(sel.head(20).to_string(index=False, float_format=lambda x: f"{x:.3g}"))
print("wrote", os.path.relpath(OUT_N, REPO), "and", os.path.relpath(OUT_T, REPO))
