"""Figure 7 antennal-lobe sweeps under the SILENCING RULE, 22-modulator pool, signed and unsigned operators.

Silencing (influence_common.py): for channel k every sensory neuron outside k is deleted, the baseline is
re-solved on W_k and latencies are integrated with non-k sensory nodes clamped at zero; outputs carry `_sil`.
Pool: 8 AL LNs, VP2+Z_lvPN (as CB3623), the ORN_DM1/DM5 source (_src, row gain) and receptor (_rcp, column
gain on their own neurons) forms, and the 9 DCV-rich AL centrifugal types (data/derived/influence/al_neuromod_centrifugal_pool.csv:
>= 40% of >= 3-synapse output onto the AL, >= 200 output synapses); those outside the AL subnetwork are added
to the node set. Each modulator: row gain and tau on its direct postsynaptic partners (own neurons excluded).
Sign: FAFB_top_nt only, because that is what handoff/f6_setup.npz (every committed panel) used.
Stability: signed, rho of all 62 channel operators measured per (modulator, gain) and a level is solved
only if all are < 1; unsigned, the full-operator radius bounds every channel operator (Perron), and the
ladder is the largest symmetric one stable for all 22 (pin = the signed radius). The signed operator is also
solved on the unsigned ladder (`samp_*`) as a ladder-strength control.
Only the top gain and tau level per modulator are solved, plus all levels and the gain x tau grid for the
exemplar lLN2P_b (panel d); the panels read nothing else. A lock file (handoff/f6_al_sil_sweeps.lock)
refuses a second concurrent run.
Outputs: handoff/f6_setup22_sil.npz, f6_W22_signed.npz, f6_sweeps22_sil.npz (signed), f6_sweeps22_unsigned_sil.npz
(unsigned + signed-matched), data/derived/al_neuromod_stability_sil.csv, data/derived/al_neuromod_unsigned_ladder_sil.csv.
About two hours on 8 cores (NWORK).
"""
from common.fork_safe import fork_pool   # stops on macOS unless BLAS is single-threaded (Accelerate + fork deadlocks)
import numpy as np, pandas as pd, scipy.sparse as sp, time, os, sys, json
import multiprocessing as mp
Pool = fork_pool   # fork, not spawn: workers must inherit XB and the network without re-importing
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from influence import influence_common as ic
B = ic.B
NWORK = int(os.environ.get("NWORK", "8"))
GAINS_S = [1/1.8, 1/1.3416, 1.3416, 1.8]
TAUS = [1/3, 1/1.7321, 1.7321, 3.0]
DT, TMAX, TMAX_PATCH = 0.05, 150.0, 400.0
EX = "lLN2P_b"
LN8 = ["lLN10", "lLN2P_b", "lLN2T_c", "lLN2T_e", "lLN2X03", "v2LN30", "v2LN32", "v2LN36"]

t0 = time.time()
pool = pd.read_csv(B+"data/derived/influence/al_neuromod_centrifugal_pool.csv")
POOL9 = pool[(pool.frac_output_into_AL >= 0.40) & (pool.out_synapses >= 200) & pool.dcv_rich].cell_type.tolist()
EXTRA = pool[pool.cell_type.isin(POOL9) & ~pool.in_subnetwork].cell_type.tolist()
assert len(POOL9) == 9, POOL9
G = ic.build_al_network(extra_types=EXTRA)
Wp, S, sens, CN = G["W"], G["S"], G["sensory"], G["chan_nodes"]
cls, ctype, ro, is_kc = G["cls"], G["ctype"], G["ro"], G["is_kc"]
N = Wp.shape[0]
r_s = ic.rho(Wp); r_env = ic.rho(abs(Wp))
assert abs(r_env - 0.99) < 1e-6
Wu = (abs(Wp) * (r_s / r_env)).tocsr()                      # unsigned, pinned to the signed radius
print("nodes %d edges %d | rho signed %.5f envelope %.5f | extra %s (%.0fs)"
      % (N, G["n_edges"], r_s, r_env, {t: int((ctype == t).sum()) for t in EXTRA}, time.time()-t0), flush=True)

# ---- the 22 modulators -------------------------------------------------------------------------
SETS = {}
for m in LN8:
    _, p = ic.partners(Wp, ctype, m); SETS[m] = (p, "row", p)
_, cb = ic.partners(Wp, ctype, "CB3623"); SETS["VP2+Z_lvPN"] = (cb, "row", cb)
for t in ["ORN_DM1", "ORN_DM5"]:
    own, post = ic.partners(Wp, ctype, t)
    SETS[t+"_src"] = (post, "row", post); SETS[t+"_rcp"] = (own, "col", own)
for t in POOL9:
    _, p = ic.partners(Wp, ctype, t); SETS[t] = (p, "row", p)
MODS = ["VP2+Z_lvPN"] + LN8 + ["ORN_DM1_src", "ORN_DM1_rcp", "ORN_DM5_src", "ORN_DM5_rcp"] + POOL9
assert len(MODS) == 22
CLASS = {m: ("AL centrifugal" if m in POOL9 else "AL projection neuron" if m == "VP2+Z_lvPN"
             else "olfactory receptor neuron" if m.startswith("ORN_") else "AL local neuron") for m in MODS}
print("sets:", {m: len(SETS[m][0]) for m in MODS}, flush=True)

def op(A0, g, m):  # gain g on modulator m's set, on its own axis (row: D @ A0, col: A0 @ D)
    if g == 1.0:
        return A0
    site, axis, _ = SETS[m]
    D = sp.diags(np.where(np.isin(np.arange(N), site), g, 1.0))
    return ((D @ A0) if axis == "row" else (A0 @ D)).tocsr()

# ---- unsigned ladder on the 22 (full-operator radius; Perron bound for every channel operator) --
# NB runs at IMPORT and writes data/derived/al_neuromod_unsigned_ladder_sil.csv; importers rely on this module-level
# setup (SETS, op, Wu ...), so guard the write when importing (see neuromod_sensitivity_al_mip.py).
def crit_gain(m):
    if ic.rho(op(Wu, 1.8, m)) < 1.0:
        return np.inf
    lo, hi = 1.0, 1.8
    for _ in range(18):
        mid = np.sqrt(lo*hi)
        if ic.rho(op(Wu, mid, m)) < 1.0: lo = mid
        else: hi = mid
    return lo
CRIT = {m: crit_gain(m) for m in MODS}
fmax = min(CRIT.values()); binding = min(CRIT, key=CRIT.get)
CHOSEN_F = max(f for f in [1.05, 1.1, 1.15, 1.2, 1.25, 1.3, 1.34, 1.5, 1.8] if f <= fmax * 0.985)
GAINS_U = [round(1/CHOSEN_F, 4), round(1/np.sqrt(CHOSEN_F), 4), round(np.sqrt(CHOSEN_F), 4), CHOSEN_F]
lad_rows = [dict(modulator=m, modulator_class=CLASS[m], n_set=len(SETS[m][0]), gain_axis=SETS[m][1], pin=round(r_s, 4),
                 critical_gain=CRIT[m], max_symmetric_factor=fmax, binding_modulator=binding, chosen_factor=CHOSEN_F,
                 rho_at_chosen_top=ic.rho(op(Wu, CHOSEN_F, m)), silenced=True,
                 note="full-operator radius; every channel operator is a principal submatrix so its radius is <= this (Perron-Frobenius)")
            for m in MODS]
pd.DataFrame(lad_rows).to_csv(B+"data/derived/al_neuromod_unsigned_ladder_sil.csv", index=False)
print("unsigned ladder: max symmetric factor %.4f (binding %s) -> chosen x%.3g, levels %s (%.0fs)"
      % (fmax, binding, CHOSEN_F, GAINS_U, time.time()-t0), flush=True)

# ---- signed stability, per channel, per (modulator, gain) --------------------------------------
def rho_channels(args):  # (basis, modulator, gain) -> radius of every channel operator
    basis, m, g = args
    A = op(Wp if basis == "signed" else Wu, g, m)
    return args, np.array([ic.spectral_radius(ic.channel_operator(A, sens, CN[k])) for k in range(len(CN))])

MASK = ic.clamp_mask(N, sens, CN)
XB = {}

def job(j):  # one solve: baseline, steady state ("amp"), latency ("lat") or exemplar gain x tau ("grid")
    kind = j[0]
    if kind == "base":
        _, basis = j; A0 = Wp if basis == "signed" else Wu
        return j, ic.silenced_steady(A0, S, sens, CN)
    if kind == "amp":
        _, basis, m, g = j
        A0 = Wp if basis in ("signed", "signed_matched") else Wu
        return j, ic.silenced_steady(op(A0, g, m), S, sens, CN)[ro]
    if kind == "lat":
        _, basis, m, t = j; A0 = Wp if basis == "signed" else Wu
        return j, ic.silenced_latency(A0, S, t, SETS[m][2], XB[basis], sens, CN, DT, TMAX, MASK)[ro]
    if kind == "grid":
        _, g, t = j
        A = op(Wu, g, EX)
        xs = XB["unsigned"] if g == 1.0 else ic.silenced_steady(A, S, sens, CN)
        L = ic.silenced_latency(A, S, t, SETS[EX][2], xs, sens, CN, DT, TMAX, MASK); patched = False
        if np.isnan(L[ro]).any():
            L = ic.silenced_latency(A, S, t, SETS[EX][2], xs, sens, CN, DT, TMAX_PATCH, MASK); patched = True
        return j, (L[ro], patched, np.abs(xs[ro]))
    raise ValueError(kind)

if __name__ == "__main__":
    LOCK = B+"handoff/f6_al_sil_sweeps.lock"
    if os.path.exists(LOCK) and time.time() - os.path.getmtime(LOCK) < 4*3600:
        sys.exit("another al_neuromod_sweeps_sil.py run holds %s (younger than 4 h); refusing to start" % LOCK)
    open(LOCK, "w").write(str(os.getpid()))
    np.savez_compressed(B+"handoff/f6_setup22_sil.npz", nodes=G["nodes"], cls=cls, ctype=ctype, sign=G["sign"],
                        ro=ro, is_kc=is_kc, sensory=sens, chans=G["chans"], chan_cls=G["chan_cls"],
                        mods=np.array(MODS), mod_class=np.array([CLASS[m] for m in MODS]),
                        rho_signed=r_s, rho_envelope=r_env, rho_unpinned=G["rho_abs_unpinned"], extra_types=np.array(EXTRA),
                        **{"set_%s" % m: SETS[m][0] for m in MODS}, **{"axis_%s" % m: SETS[m][1] for m in MODS})
    sp.save_npz(B+"handoff/f6_W22_signed.npz", Wp)
    # baselines BEFORE the pool forks: workers inherit XB by fork and never see later assignments
    XB["signed"] = ic.silenced_steady(Wp, S, sens, CN); XB["unsigned"] = ic.silenced_steady(Wu, S, sens, CN)
    assert (XB["unsigned"] >= 0).all()
    print("baselines solved (%.0fs)" % (time.time()-t0), flush=True)
    with Pool(NWORK) as pool_:
        # 1. stability: signed per channel at every level of its ladder plus the unsigned top level (the
        # matched control); unsigned top level per channel, for the record (bounded by the full radius)
        stab_jobs = [("signed", m, g) for m in MODS for g in GAINS_S] + [("signed", m, GAINS_U[-1]) for m in MODS] \
                  + [("unsigned", m, GAINS_U[-1]) for m in MODS]
        rows = []; STABLE = {}
        for k, (a, rk) in enumerate(pool_.imap_unordered(rho_channels, stab_jobs)):
            basis, m, g = a
            STABLE[a] = bool((rk < 1.0).all())
            rows.append(dict(basis=basis, modulator=m, modulator_class=CLASS[m], knob="gain", level=round(g, 4), n_set=len(SETS[m][0]),
                             ladder="signed" if g in [round(x, 4) for x in GAINS_S] or g in GAINS_S else "unsigned",
                             rho_max_over_channels=float(rk.max()), rho_min_over_channels=float(rk.min()),
                             binding_channel=str(G["chans"][int(rk.argmax())]), n_unstable_channels=int((rk >= 1.0).sum()),
                             stable=STABLE[a], solved=STABLE[a], silenced=True))
            if k % 40 == 0:
                print("  stability %d/%d (%.0fs)" % (k+1, len(stab_jobs), time.time()-t0), flush=True)
        for m in MODS:
            for t in TAUS:
                rows.append(dict(basis="both", modulator=m, modulator_class=CLASS[m], knob="time constant", level=round(t, 4), n_set=len(SETS[m][0]),
                                 ladder="tau", rho_max_over_channels=np.nan, rho_min_over_channels=np.nan, binding_channel="",
                                 n_unstable_channels=0, stable=True, solved=True, silenced=True))
        ST = pd.DataFrame(rows); ST.to_csv(B+"data/derived/al_neuromod_stability_sil.csv", index=False)
        print("stability written; unstable (basis, modulator, level): %s (%.0fs)"
              % ([a for a, ok in STABLE.items() if not ok], time.time()-t0), flush=True)

        # 2. steady states
        TOP_S = {m: max([g for g in GAINS_S if STABLE[("signed", m, g)]] or [np.nan]) for m in MODS}
        assert all(np.isfinite(TOP_S[m]) for m in MODS), TOP_S
        amp_jobs = [("amp", "signed", m, TOP_S[m]) for m in MODS if m != EX] + [("amp", "signed", EX, g) for g in GAINS_S if STABLE[("signed", EX, g)]] \
                 + [("amp", "unsigned", m, GAINS_U[-1]) for m in MODS if m != EX] + [("amp", "unsigned", EX, g) for g in GAINS_U] \
                 + [("amp", "signed_matched", m, GAINS_U[-1]) for m in MODS if STABLE[("signed", m, GAINS_U[-1])]]
        print("signed top stable level per modulator: %s" % TOP_S, flush=True)
        OUT = {"signed": {}, "unsigned": {}, "signed_matched": {}}
        for k, (j, X) in enumerate(pool_.imap_unordered(job, amp_jobs)):
            OUT[j[1]]["amp_%s_%s" % (j[2], round(j[3], 4))] = X
            if k % 20 == 0:
                print("  steady %d/%d (%.0fs)" % (k+1, len(amp_jobs), time.time()-t0), flush=True)
        def save(tag, extra):
            np.savez_compressed(B+"handoff/f6_sweeps22_%s.npz" % tag, ro=ro, is_kc=is_kc, taus=np.array(TAUS),
                                mods=np.array(MODS), mod_class=np.array([CLASS[m] for m in MODS]), GL=G["chans"], chan_cls=G["chan_cls"],
                                n_set=np.array([len(SETS[m][0]) for m in MODS]), silenced=True, **extra)
        save("sil", dict(XB=XB["signed"][ro], gains=np.array(GAINS_S), pin=r_env, **OUT["signed"]))
        save("unsigned_sil", dict(XB=XB["unsigned"][ro], gains=np.array(GAINS_U), pin=r_s, gains_signed_matched=np.array(GAINS_U),
                                  **OUT["unsigned"], **{"s"+k: v for k, v in OUT["signed_matched"].items()}))
        print("steady states saved (%.0fs)" % (time.time()-t0), flush=True)

        # 3. latencies: baselines, tau arms on both bases, the unsigned exemplar grid
        lat_jobs = [("lat", b, m, TAUS[-1]) for b in ("signed", "unsigned") for m in MODS if m != EX] \
                 + [("lat", b, EX, t) for b in ("signed", "unsigned") for t in TAUS] \
                 + [("grid", g, t) for g in GAINS_U for t in TAUS + [1.0]] + [("grid", 1.0, t) for t in TAUS]
        LB = {}
        for b in ("signed", "unsigned"):
            LB[b] = ic.silenced_latency(Wp if b == "signed" else Wu, S, 1.0, np.array([], int), XB[b], sens, CN, DT, TMAX, MASK)[ro]
        print("baseline latencies: never-crossing signed %.3f%% unsigned %.3f%% (%.0fs)"
              % (100*np.isnan(LB["signed"]).mean(), 100*np.isnan(LB["unsigned"]).mean(), time.time()-t0), flush=True)
        LAT = {"signed": {}, "unsigned": {}}; GRID = {}; GRIDP = {}; GRIDA = {}
        for k, (j, res) in enumerate(pool_.imap_unordered(job, lat_jobs)):
            if j[0] == "lat":
                LAT[j[1]]["lat_%s_%s" % (j[2], round(j[3], 4))] = res
            else:
                g, t = round(j[1], 4), round(j[2], 4)
                GRID["grid_%s_%s" % (g, t)] = res[0]; GRIDP[(g, t)] = res[1]; GRIDA["gridamp_%s" % g] = res[2]
            if k % 20 == 0:
                print("  latency %d/%d (%.0fs)" % (k+1, len(lat_jobs), time.time()-t0), flush=True)
        GRID["grid_1.0_1.0"] = LB["unsigned"]; GRIDP[(1.0, 1.0)] = False; GRIDA["gridamp_1.0"] = np.abs(XB["unsigned"][ro])
        save("sil", dict(XB=XB["signed"][ro], LB=LB["signed"], gains=np.array(GAINS_S), pin=r_env, **OUT["signed"], **LAT["signed"]))
        save("unsigned_sil", dict(XB=XB["unsigned"][ro], LB=LB["unsigned"], gains=np.array(GAINS_U), pin=r_s,
                                  gains_signed_matched=np.array(GAINS_U), **OUT["unsigned"],
                                  **{"s"+k: v for k, v in OUT["signed_matched"].items()}, **LAT["unsigned"], **GRID, **GRIDA,
                                  grid_patched=np.array([[g, t, float(p)] for (g, t), p in GRIDP.items()])))
        print("DONE: wrote f6_sweeps22_sil.npz, f6_sweeps22_unsigned_sil.npz; grid patched %s (%.0fs)"
              % ([k for k, v in GRIDP.items() if v], time.time()-t0), flush=True)
    os.remove(LOCK)
