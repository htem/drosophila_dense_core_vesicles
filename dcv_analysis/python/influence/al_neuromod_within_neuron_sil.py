"""Figure 7f-g: lateral horn vs Kenyon cell departure, computed WITHIN each readout neuron, per AL modulator.

Two statistics, each per readout neuron then averaged:
  rank departure = 1 - Spearman(channel ranks before, after)
  share moved    = 1/2 sum |share change| of that neuron's summed |influence| across channels
Knobs: gain x1.3416 (rank and share) and tau x3 (rank of latency to half-max); unsigned and signed
operators, other sensory channels silenced. Within-neuron so neuron reordering is not mixed with channel
reordering. Receptor-side (_rcp) forms are excluded: under silencing they act only in their own channel.
In:  handoff/f6_sweeps22_unsigned_sil.npz, f6_sweeps22_sil.npz (signed latency),
     f6_sweeps22_signed_gain134_sil.npz (signed gain, al_neuromod_signed_gain134_sil.py)
Out: data/derived/influence/al_neuromod_lhon_vs_kc_within_neuron_sil.csv (one row per basis, knob, statistic, modulator)
"""
import numpy as np, pandas as pd
import os
B = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))) + os.sep  # repo root
U  = np.load(B + "handoff/f6_sweeps22_unsigned_sil.npz", allow_pickle=True)
SL = np.load(B + "handoff/f6_sweeps22_sil.npz", allow_pickle=True)
SG = np.load(B + "handoff/f6_sweeps22_signed_gain134_sil.npz", allow_pickle=True)
is_kc = U["is_kc"].astype(bool)
for z in (SL, SG): assert (z["is_kc"].astype(bool) == is_kc).all(), "readout order differs between caches"
mods_all = [str(m) for m in U["mods"]]
MODS = [m for m in mods_all if not m.endswith("_rcp")]
# set SIZE = number of modulated neurons (count the stored node indices, do not sum them)
NSET = dict(zip(mods_all, [int(x) for x in U["n_set"]]))
READ = [("lateral horn", ~is_kc), ("Kenyon cell", is_kc)]

def wn_rank(a, b):
    keep = (a.std(1) > 0) & (b.std(1) > 0) & np.isfinite(a).all(1) & np.isfinite(b).all(1)
    ra = a[keep].argsort(1).argsort(1); rb = b[keep].argsort(1).argsort(1); n = a.shape[1]
    return float(1 - (1 - 6 * ((ra - rb) ** 2).sum(1) / (n * (n ** 2 - 1))).mean())

def wn_share(a, b):
    a = a / np.maximum(a.sum(1, keepdims=True), 1e-300); b = b / np.maximum(b.sum(1, keepdims=True), 1e-300)
    return float(0.5 * np.abs(a - b).sum(1).mean())

rows = []
def add(basis, knob, stat, m, level, f):
    v = {lab: f(msk) for lab, msk in READ}
    rows.append(dict(knob=knob, statistic=stat, modulator=m, kc=v["Kenyon cell"], lhon=v["lateral horn"],
                     n_set=NSET[m], kc_over_lhon=v["Kenyon cell"] / v["lateral horn"], level=level,
                     basis=basis, silenced=True, aggregation="within neuron, mean over readout neurons"))
for m in MODS:
    A, L = U["amp_%s_1.3416" % m], U["lat_%s_3.0" % m]
    add("unsigned", "gain", "rank departure", m, 1.3416, lambda k: wn_rank(np.abs(U["XB"][k]), np.abs(A[k])))
    add("unsigned", "gain", "share moved",    m, 1.3416, lambda k: wn_share(np.abs(U["XB"][k]), np.abs(A[k])))
    add("unsigned", "time constant", "rank departure", m, 3.0, lambda k: wn_rank(U["LB"][k], L[k]))
    As, Ls = SG["amp_%s_1.3416" % m], SL["lat_%s_3.0" % m]
    add("signed", "gain", "rank departure", m, 1.3416, lambda k: wn_rank(np.abs(SG["XB"][k]), np.abs(As[k])))
    add("signed", "gain", "share moved",    m, 1.3416, lambda k: wn_share(np.abs(SG["XB"][k]), np.abs(As[k])))
    add("signed", "time constant", "rank departure", m, 3.0, lambda k: wn_rank(SL["LB"][k], Ls[k]))
D = pd.DataFrame(rows)
D.to_csv(B + "data/derived/influence/al_neuromod_lhon_vs_kc_within_neuron_sil.csv", index=False)
print("wrote data/derived/influence/al_neuromod_lhon_vs_kc_within_neuron_sil.csv: %d rows, %d modulators" % (len(D), len(MODS)))
