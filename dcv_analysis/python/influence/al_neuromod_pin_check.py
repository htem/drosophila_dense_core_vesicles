# writes data/derived/influence/al_neuromod_pin_check_unsigned_sil.csv (read by R/text/numbers.R).
# Inputs: handoff/f6_W22_signed.npz and handoff/f6_setup22_sil.npz (gitignored scratch written by the figure 7 AL
# pipeline: python/influence/al_neuromod_sweeps_sil.py / python/influence/neuromod_offpath.py name them). Run: NWORK=8 python3 python/influence/al_neuromod_pin_check.py
# ONE EDIT on restore: the output path review/ -> data/derived/ (the prune moved review/ to data/derived/; every other
# script was rewritten the same way). Otherwise identical to 536d2ba12 (2026-10-24).
#
"""Which pin for the unsigned AL operator: 0.99 (the stated convention, used by the whole-brain screen) or
0.852 (the signed operator's radius)? Decided by measurement (silencing rule: every sensory channel but the stimulated one is silenced): the spectral
radius of every channel-specific operator W_k' (62 channels) for every modulator (22) at gain x1.3416 on the
silenced unsigned operator pinned at 0.99. If all 1,364 radii are < 1, pin 0.99 is adopted; else 0.852 stays.
Also records the per-channel critical gain (bisection) for modulators unstable at x1.8, and the max-row-sum
Perron bound as a sanity check (rho(|A|) <= max row sum).
In:  handoff/f6_W22_signed.npz (signed operator, rho(|W|) = 0.99), handoff/f6_setup22_sil.npz (sets, axes,
     sensory mask, channels).   Run with NWORK=<workers> (default 8).
Out: data/derived/influence/al_neuromod_pin_check_unsigned_sil.csv (one row per modulator x pin x level).
"""
from common.fork_safe import fork_pool   # stops on macOS unless BLAS is single-threaded (Accelerate + fork deadlocks)
import numpy as np, pandas as pd, scipy.sparse as sp, time, os, sys
import multiprocessing as mp
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from influence import influence_common as ic
B = ic.B
NWORK = int(os.environ.get("NWORK", "8"))
TOP = 1.3416

Z = np.load(B+"handoff/f6_setup22_sil.npz", allow_pickle=True)
Wp = sp.load_npz(B+"handoff/f6_W22_signed.npz").tocsr()
sens = Z["sensory"]; cls = Z["cls"]; ctype = Z["ctype"]; chans = Z["chans"]; chan_cls = Z["chan_cls"]
CN = [np.flatnonzero((cls == c) & (ctype == t)) for t, c in zip(chans, chan_cls)]
MODS = [str(m) for m in Z["mods"]]
SETS = {m: (Z["set_%s" % m], str(Z["axis_%s" % m])) for m in MODS}
N = Wp.shape[0]
r_env = ic.rho(abs(Wp)); r_s = float(Z["rho_signed"])
assert abs(r_env - 0.99) < 1e-6, r_env
W99 = abs(Wp).tocsr()                                   # unsigned, pin 0.99 (|W| of the paper's operator)
W85 = (abs(Wp) * (r_s / r_env)).tocsr()                 # unsigned, pin = signed radius (the first run)

def op(A0, g, m):  # gain g on modulator m's set, on its own axis (row: D @ A0, col: A0 @ D)
    if g == 1.0: return A0
    site, axis = SETS[m]
    D = sp.diags(np.where(np.isin(np.arange(N), site), g, 1.0))
    return ((D @ A0) if axis == "row" else (A0 @ D)).tocsr()

def rho_k(args):  # (pin, modulator, gain) -> radius of each channel operator, Perron bound of the worst
    pin, m, g = args
    A = op(W99 if pin == 0.99 else W85, g, m)
    rk = np.array([ic.spectral_radius(ic.channel_operator(A, sens, CN[k])) for k in range(len(CN))])
    bound = max(ic.perron_bound(ic.channel_operator(A, sens, CN[k])) for k in (int(rk.argmax()),))
    return args, rk, bound

def crit(pin, m, pool_, lo=1.0, hi=1.8):  # critical gain by geometric bisection (pool_ is unused)
    for _ in range(10):
        mid = np.sqrt(lo*hi)
        _, rk, _ = rho_k((pin, m, mid))
        if rk.max() < 1.0: lo = mid
        else: hi = mid
    return lo

if __name__ == "__main__":
    t0 = time.time()
    jobs = [(0.99, m, g) for m in MODS for g in [1.0, TOP, 1.8]]
    rows = []; R = {}
    with fork_pool(NWORK) as pool_:
        for n, (a, rk, bound) in enumerate(pool_.imap_unordered(rho_k, jobs)):
            R[a] = rk
            rows.append(dict(pin=a[0], modulator=a[1], n_set=len(SETS[a[1]][0]), gain_axis=SETS[a[1]][1], level=a[2],
                             rho_max_over_channels=float(rk.max()), rho_min_over_channels=float(rk.min()),
                             binding_channel=str(chans[int(rk.argmax())]), perron_bound_binding_channel=bound,
                             n_unstable_channels=int((rk >= 1.0).sum()), stable_all_channels=bool((rk < 1.0).all()), silenced=True))
            if n % 11 == 0: print("  %d/%d (%.0fs)" % (n+1, len(jobs), time.time()-t0), flush=True)
        worst_top = max(R[(0.99, m, TOP)].max() for m in MODS)
        ok99 = all(R[(0.99, m, TOP)].max() < 1.0 for m in MODS)
        print("pin 0.99: worst per-channel rho at x%.4f = %.4f -> %s" % (TOP, worst_top, "ALL STABLE" if ok99 else "UNSTABLE"), flush=True)
        CRIT = {}
        for m in MODS:
            if R[(0.99, m, 1.8)].max() >= 1.0:
                CRIT[m] = crit(0.99, m, pool_)
                print("  critical gain %s: %.4f (%.0fs)" % (m, CRIT[m], time.time()-t0), flush=True)
            else:
                CRIT[m] = np.inf
    df = pd.DataFrame(rows)
    df["per_channel_critical_gain"] = df.modulator.map(CRIT)
    fmax = min(CRIT.values()); binding = min(CRIT, key=CRIT.get)
    df["max_symmetric_factor"] = fmax; df["binding_modulator"] = binding
    df["ladder_x1.3416_stable_all_modulators"] = ok99
    df["decision"] = ("pin 0.99 adopted: every channel operator stable at x1.3416 for all 22 modulators (worst %.4f)" % worst_top) if ok99 \
                     else ("pin 0.99 REJECTED: %d modulators have a channel operator with rho >= 1 at x1.3416; keep 0.852" % sum(R[(0.99, m, TOP)].max() >= 1 for m in MODS))
    df.to_csv(B+"data/derived/influence/al_neuromod_pin_check_unsigned_sil.csv", index=False)
    print(df.decision[0]); print("max symmetric factor at pin 0.99: %.4f (%s)" % (fmax, binding))
    print("DONE %.0fs" % (time.time()-t0))
