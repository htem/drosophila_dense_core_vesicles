"""Figure S15 sensitivity sweep, BANC cluster arm (Figure 7i): the cluster x readout reallocation map
re-solved over a pin x gain grid.

Imports python/influence/neuromod_cluster_flow_unsigned_sil.py and runs it UNCHANGED, reassigning only its module-level
PIN, GAIN and output paths before each main() call, so graph, silencing, gain and stability gate are the
production code. Grid: pin {0.75, 0.851677, 0.95, 0.99} x gain {1.1583, 1.3416, 1.5540}; the main setting
(0.851677, x1.3416) is read from the production table.

Run:    python python/influence/neuromod_sensitivity_banc.py PIN GAIN     (one setting; several may run side by side)
        python python/influence/neuromod_sensitivity_banc.py --merge
Writes: handoff/fig6_sens_banc/{flow,stab}_p<PIN>_g<GAIN>.csv (per setting, production schema)
        data/derived/influence/neuromod_sensitivity_banc_unsigned_sil.csv.gz (merged: cluster x channel x readout x setting)
        data/derived/influence/neuromod_sensitivity_banc_stability_unsigned_sil.csv (merged stability record)
"""
from __future__ import annotations
import sys, os
from pathlib import Path
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import neuromod_cluster_flow_unsigned_sil as M

from common.dcv_paths import REPO
ROOT = Path(REPO)
D = ROOT / "handoff/fig6_sens_banc"
PIN_MAIN, GAIN_MAIN = 0.851677, 1.3416
PINS = [0.75, PIN_MAIN, 0.95, 0.99]
GAINS = [1.1583, GAIN_MAIN, 1.5540]
KEEP = ["cluster", "status", "n_part", "pin", "gain_used", "sensory", "effector", "readout_kind",
        "flow_base", "flow_mod", "n_channels_solved", "n_channels_unstable"]


def tag(p, g):
    return f"p{p:.4f}_g{g:.4f}"


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "--merge":
        flows, stabs = [], []
        for p in PINS:
            for g in GAINS:
                if abs(p - PIN_MAIN) < 1e-9 and abs(g - GAIN_MAIN) < 1e-9:
                    f = pd.read_csv(M.OUT); s = pd.read_csv(M.STAB); src = "production table"
                else:
                    f = pd.read_csv(D / f"flow_{tag(p, g)}.csv"); s = pd.read_csv(D / f"stab_{tag(p, g)}.csv"); src = "sensitivity sweep"
                f = f[[c for c in KEEP if c in f.columns]].copy(); f["pin"] = p; f["gain_used"] = g; f["source"] = src
                s["pin"] = p; s["gain_used"] = g
                flows.append(f); stabs.append(s)
        F = pd.concat(flows, ignore_index=True); S = pd.concat(stabs, ignore_index=True)
        F.to_csv(ROOT / "data/derived/influence/neuromod_sensitivity_banc_unsigned_sil.csv.gz", index=False, float_format="%.9g")   # gz, 9 sf: 35 clusters as plain csv would exceed the 50 MB file limit
        S.to_csv(ROOT / "data/derived/influence/neuromod_sensitivity_banc_stability_unsigned_sil.csv", index=False)
        print(S.groupby(["pin", "gain_used"]).stable.agg(["sum", "size"]).to_string())
        sys.exit(0)
    p, g = float(a[0]), float(a[1])
    D.mkdir(parents=True, exist_ok=True)
    M.PIN, M.GAIN = p, g
    M.OUT = D / f"flow_{tag(p, g)}.csv"; M.STAB = D / f"stab_{tag(p, g)}.csv"
    M.NPZ = D / f"fields_{tag(p, g)}.npz"; M.RUNJ = D / f"run_{tag(p, g)}.json"
    M.main()
