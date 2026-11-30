"""Figure S15 sensitivity sweep, antennal-lobe arm (Figure 7d, the MIP example): does the per-channel rank
change under a gain on lLN2P_b's partners depend on the pin and the gain step?

Network, unsigned operator SW.Wu (pin 0.851677), sets and row gain SW.op() are imported from
python/influence/al_neuromod_sweeps_sil.py; the statistic is al_neuromod_example_gain.py's (mean |x| per readout per channel,
ranked over the 61 kept channels; delta_rank = rank_base - rank_mod). Only pin and gain change here.
Grid: pin {0.75, 0.851677, 0.95, 0.99} x gain {1/1.554, 1/1.3416, 1/1.1583, 1.1583, 1.3416, 1.554}.
The baseline is re-solved per pin and checked against handoff/f6_sweeps22_unsigned_sil.npz at the main pin.
Stability before any solve: rho of the full gained operator bounds every channel operator (non-negative,
principal submatrices); if it is >= 1, all 62 channel operators are measured and the setting is written
status=unstable unless all are < 1.

Run:   OMP_NUM_THREADS=1 python python/influence/neuromod_sensitivity_al_mip.py
Writes data/derived/influence/neuromod_sensitivity_al_mip_unsigned_sil.csv (pin x gain x readout x channel)
"""
import os
import sys, time, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# al_neuromod_sweeps_sil.py writes data/derived/ tables at MODULE LEVEL, so a bare import would overwrite committed
# outputs. Suppress every to_csv into data/derived/ or handoff/ while importing.
_to_csv = pd.DataFrame.to_csv
def _no_write(self, path=None, *a, **k):
    if path is not None and ("/data/derived/" in str(path) or "/handoff/" in str(path)):
        print("  [guard] suppressed import-time write to", path, flush=True); return None
    return _to_csv(self, path, *a, **k)
pd.DataFrame.to_csv = _no_write
try:
    import al_neuromod_sweeps_sil as SW
finally:
    pd.DataFrame.to_csv = _to_csv
from influence import influence_common as ic

B = SW.B; t0 = time.time()
PIN_MAIN = 0.851677
PINS = [0.75, PIN_MAIN, 0.95, 0.99]
STEPS = [1.1583, 1.3416, 1.5540]
GAINS = [round(1 / g, 6) for g in STEPS[::-1]] + STEPS
ARM = "lLN2P_b"
OUT = B + "data/derived/influence/neuromod_sensitivity_al_mip_unsigned_sil.csv"

r0 = ic.rho(SW.Wu); assert abs(r0 - PIN_MAIN) < 1e-5, r0
U = np.load(B + "handoff/f6_sweeps22_unsigned_sil.npz", allow_pickle=True)
CHN = np.load(B + "handoff/f6_channels62.npz", allow_pickle=True); keep = CHN["keep"].astype(bool)
chan = np.array([str(c) for c in CHN["chan"]])
cat = pd.read_csv(B + "data/derived/influence/al_neuromod_rerank_unsigned_sil.csv").drop_duplicates("channel").set_index("channel").category
ro, is_kc = SW.ro, SW.is_kc.astype(bool)
rows = []
for p in PINS:
    A0 = (SW.Wu * (p / r0)).tocsr()
    XB = np.abs(ic.silenced_steady(A0, SW.S, SW.sens, SW.CN)[ro])
    if abs(p - PIN_MAIN) < 1e-9:
        print("  baseline cache check at main pin: max |diff| %.2e" % np.abs(XB - np.abs(U["XB"])).max(), flush=True)
    for g in GAINS:
        A = SW.op(A0, g, ARM)
        r = ic.rho(A); how = "full"
        if r >= 1:
            rk = np.array([ic.spectral_radius(ic.channel_operator(A, SW.sens, SW.CN[k])) for k in range(len(SW.CN))])
            r = float(rk.max()); how = "per-channel max"
        base = dict(arm=ARM, pin=p, gain=g, direction="up" if g > 1 else "down", rho=r, rho_how=how)
        if r >= 1:
            rows.append(dict(base, status="unstable"))
            print("  pin %.4f gain %.4f rho %.4f (%s) UNSTABLE, not solved" % (p, g, r, how), flush=True); continue
        X = np.abs(ic.silenced_steady(A, SW.S, SW.sens, SW.CN)[ro])
        for lab, msk in [("lateral horn", ~is_kc), ("Kenyon cells", is_kc)]:
            b = XB[msk][:, keep].mean(0); a = X[msk][:, keep].mean(0)
            rb = (-b).argsort().argsort() + 1; ra = (-a).argsort().argsort() + 1
            for j, c in enumerate(chan[keep]):
                rows.append(dict(base, status="ok", readout=lab, channel=c, category=cat.get(c, "unlabelled"),
                                 abs_base=b[j], abs_mod=a[j], rank_base=int(rb[j]), rank_mod=int(ra[j]),
                                 delta_rank=int(rb[j] - ra[j])))
        print("  pin %.4f gain %.4f rho %.4f (%.0fs)" % (p, g, r, time.time() - t0), flush=True)
    pd.DataFrame(rows).to_csv(OUT, index=False)
print("wrote %s in %.0fs" % (OUT, time.time() - t0), flush=True)
