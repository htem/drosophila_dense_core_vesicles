"""Figure 7: re-solve the unsigned AL gain ladder under silencing, gated per channel operator.

Gating on the full operator's radius (al_neuromod_sweeps_sil.py) is a valid but loose bound and allows only
x1.2. The rule gates each channel-specific operator, and silencing removes the sensory nodes that carry the
leading unsigned mode, so per-channel radii are lower: all 22 modulators are stable per channel at x1.3416.
Chosen ladder: /1.3416, /1.1583, x1.1583, x1.3416; its top rung is the signed ladder's inner rung, so the
signed-matched control is read at one shared gain. Per-channel radii and critical gains (bisection) are
added to data/derived/al_neuromod_unsigned_ladder_sil.csv (columns per_channel_*).
Re-solves the unsigned steady states, the signed-matched controls and the exemplar's gain x tau grid, then
REPLACES the gain arrays in handoff/f6_sweeps22_unsigned_sil.npz (old x1.2 arrays kept as g12_*); tau arms
do not depend on gain and are untouched. Refuses to run while al_neuromod_sweeps_sil.py holds its lock file.
"""
import numpy as np, pandas as pd, scipy.sparse as sp, time, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import al_neuromod_sweeps_sil as SW
from al_neuromod_sweeps_sil import (B, Wp, Wu, S, sens, CN, ro, MODS, SETS, CLASS, op, GAINS_S, TAUS, DT, TMAX, TMAX_PATCH, EX, MASK, Pool, NWORK, G, r_s)
from influence import influence_common as ic

NEW_F = 1.3416
GAINS_N = [round(1/NEW_F, 4), round(1/np.sqrt(NEW_F), 4), round(np.sqrt(NEW_F), 4), NEW_F]

def rho_k_max(args):  # (modulator, gain) -> worst channel-operator radius and its channel
    m, g = args
    A = op(Wu, g, m)
    rk = np.array([ic.spectral_radius(ic.channel_operator(A, sens, CN[k])) for k in range(len(CN))])
    return args, float(rk.max()), str(G["chans"][int(rk.argmax())])

def crit_per_channel(m, pool_):  # critical per-channel gain by bisection on [1.3416, 1.8] (pool_ unused)
    lo, hi = 1.3416, 1.8
    for _ in range(9):
        mid = np.sqrt(lo*hi)
        _, r, _ = rho_k_max((m, mid))
        if r < 1.0: lo = mid
        else: hi = mid
    return lo

def job(j):  # one solve: unsigned / signed steady state at a gain, or the exemplar's gain x tau latency grid
    kind = j[0]
    if kind == "amp_u":
        _, m, g = j; return j, ic.silenced_steady(op(Wu, g, m), S, sens, CN)[ro]
    if kind == "amp_s":
        _, m, g = j; return j, ic.silenced_steady(op(Wp, g, m), S, sens, CN)[ro]
    if kind == "grid":
        _, g, t = j
        A = op(Wu, g, EX)
        xs = XBU if g == 1.0 else ic.silenced_steady(A, S, sens, CN)
        L = ic.silenced_latency(A, S, t, SETS[EX][2], xs, sens, CN, DT, TMAX, MASK); patched = False
        if np.isnan(L[ro]).any():
            L = ic.silenced_latency(A, S, t, SETS[EX][2], xs, sens, CN, DT, TMAX_PATCH, MASK); patched = True
        return j, (L[ro], patched, np.abs(xs[ro]))

U = dict(np.load(B+"handoff/f6_sweeps22_unsigned_sil.npz", allow_pickle=True))
XBU = ic.silenced_steady(Wu, S, sens, CN)
assert np.allclose(XBU[ro], U["XB"])

if __name__ == "__main__":
    t0 = time.time()
    LOCK = B+"handoff/f6_al_sil_sweeps.lock"
    assert not os.path.exists(LOCK), "al_neuromod_sweeps_sil.py still running"
    open(LOCK, "w").write(str(os.getpid()))
    with Pool(NWORK) as pool_:
        # per-channel radii at x1.3416 and x1.8 for all 22
        RK = {}
        for a, r, bnd in pool_.imap_unordered(rho_k_max, [(m, g) for m in MODS for g in [1.3416, 1.8]]):
            RK[a] = (r, bnd)
        print("per-channel max rho: x1.34 worst %.4f, x1.8 worst %.4f (%.0fs)"
              % (max(RK[(m, 1.3416)][0] for m in MODS), max(RK[(m, 1.8)][0] for m in MODS), time.time()-t0), flush=True)
        assert all(RK[(m, 1.3416)][0] < 1.0 for m in MODS)
        CRIT = {m: (np.inf if RK[(m, 1.8)][0] < 1.0 else crit_per_channel(m, pool_)) for m in MODS}
        fmax = min(CRIT.values()); binding = min(CRIT, key=CRIT.get)
        L = pd.read_csv(B+"data/derived/al_neuromod_unsigned_ladder_sil.csv")
        L["per_channel_rho_max_x1.34"] = L.modulator.map({m: RK[(m, 1.3416)][0] for m in MODS})
        L["per_channel_rho_max_x1.8"] = L.modulator.map({m: RK[(m, 1.8)][0] for m in MODS})
        L["per_channel_critical_gain"] = L.modulator.map(CRIT)
        L["per_channel_max_symmetric_factor"] = fmax; L["per_channel_binding_modulator"] = binding
        L["chosen_factor_per_channel_gate"] = NEW_F
        L["note"] = ("full-operator gate gives x1.2; PER-CHANNEL gate (the rule) gives max symmetric factor %.3f (%s); "
                     "chosen x1.3416 = the signed ladder's inner rung, worst per-channel rho %.4f" % (fmax, binding, max(RK[(m, 1.3416)][0] for m in MODS)))
        L.to_csv(B+"data/derived/al_neuromod_unsigned_ladder_sil.csv", index=False)
        print("per-channel critical gains: %s -> max symmetric %.4f (%s) (%.0fs)" % ({m: round(v, 3) for m, v in CRIT.items()}, fmax, binding, time.time()-t0), flush=True)

        jobs = [("amp_u", m, NEW_F) for m in MODS if m != EX] + [("amp_u", EX, g) for g in GAINS_N] \
             + [("amp_s", m, NEW_F) for m in MODS if m != EX] \
             + [("grid", g, t) for g in GAINS_N for t in TAUS + [1.0]] + [("grid", 1.0, t) for t in TAUS]
        # keep the old x1.2 gain arrays under the prefix g12_
        for k in [k for k in U if k.startswith(("amp_", "samp_", "grid", "gridamp"))]:
            U["g12_"+k] = U.pop(k)
        GRIDP = {}
        for n, (j, res) in enumerate(pool_.imap_unordered(job, jobs)):
            if j[0] == "amp_u": U["amp_%s_%s" % (j[1], round(j[2], 4))] = res
            elif j[0] == "amp_s": U["samp_%s_%s" % (j[1], round(j[2], 4))] = res
            else:
                g, t = round(j[1], 4), round(j[2], 4)
                U["grid_%s_%s" % (g, t)] = res[0]; GRIDP[(g, t)] = res[1]; U["gridamp_%s" % g] = res[2]
            if n % 15 == 0:
                print("  %d/%d (%.0fs)" % (n+1, len(jobs), time.time()-t0), flush=True)
        # the exemplar's signed-matched control at x1.3416 is already a level of the signed cache
        ZS = np.load(B+"handoff/f6_sweeps22_sil.npz", allow_pickle=True)
        U["samp_%s_%s" % (EX, NEW_F)] = ZS["amp_%s_%s" % (EX, NEW_F)]
        U["grid_1.0_1.0"] = U["LB"]; GRIDP[(1.0, 1.0)] = False; U["gridamp_1.0"] = np.abs(XBU[ro])
        U["gains"] = np.array(GAINS_N); U["gains_signed_matched"] = np.array(GAINS_N); U["gains_full_operator_gate"] = np.array([0.8333, 0.9129, 1.0954, 1.2])
        U["grid_patched"] = np.array([[g, t, float(p)] for (g, t), p in GRIDP.items()])
        np.savez_compressed(B+"handoff/f6_sweeps22_unsigned_sil.npz", **U)
        print("DONE: unsigned cache re-laddered to %s; grid patched %s (%.0fs)" % (GAINS_N, [k for k, v in GRIDP.items() if v], time.time()-t0), flush=True)
    os.remove(LOCK)
