"""Rebuild handoff/f6_channels62.npz, the 62 -> 61 channel mask that python/influence/fig7_al_reallocation.py reads.

The historical producer (fig6_al_recompute62.py, step 1 of R/figures/FIGURE7_PRODUCERS.md) is not in this repository. The
mask it wrote keeps the 61 channels that every committed antennal-lobe table carries. This script recovers it from tracked
inputs only:
  chan  the 62 channel names of the sweep cache, in its column order (handoff/f6_sweeps22_unsigned_sil.npz, GL; written by
        python/influence/fig7_al_sil_sweeps.py)
  keep  True where the name is one of the 61 channels of data/derived/fig6_al_glomerulus_flavour_unsigned_sil.csv
Stops unless exactly 61 are kept. Check downstream: fig7_al_reallocation.py stops unless its drive reallocated equals the
committed fig6_al_lhon_vs_kc_within_neuron_unsigned_sil.csv, and its non-pool rows should reproduce the committed tables.
Run from the repo root, after fig7_al_sil_sweeps.py: python3 python/influence/fig7_al_channels62.py
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from dcv_paths import REPO  # noqa: E402

B = REPO + "/"
U = np.load(B + "handoff/f6_sweeps22_unsigned_sil.npz", allow_pickle=True)
chan = np.array([str(c) for c in U["GL"]])
assert len(chan) == 62 and U["XB"].shape[1] == 62, (len(chan), U["XB"].shape)
fl = set(pd.read_csv(B + "data/derived/fig6_al_glomerulus_flavour_unsigned_sil.csv").channel.astype(str))
keep = np.isin(chan, sorted(fl))
if keep.sum() != 61 or len(fl) != 61:
    sys.exit(f"expected 61 kept channels, got {int(keep.sum())} of {len(chan)} (flavour table has {len(fl)})")
np.savez_compressed(B + "handoff/f6_channels62.npz", chan=chan, keep=keep)
print(f"wrote handoff/f6_channels62.npz: 62 channels, dropped {chan[~keep].tolist()}")
