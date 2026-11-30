"""Figure 7(f) table, unsigned and silenced basis: how the 61 sensory channels re-rank under each AL
modulator, by GAIN (steady-state |x|) and by TIME CONSTANT (latency to half-maximum).

Reads handoff/f6_sweeps22_unsigned_sil.npz (al_neuromod_sweeps_sil.py + al_neuromod_sil_unsigned_ladder2.py; the
convention is settings/influence_convention.csv). Per (knob, readout, modulator, level, channel):
  gain  mean |x*| over ALL readout neurons (unreachable pairs count as 0: reach is part of what a channel
        delivers); rank among the 61 channels, 1 = largest.
  tau   mean latency to half-max over REACHED pairs only (an unreachable pair records latency 0 and would
        rank a sparse channel fastest); rank 1 = earliest. Kept in the abs_influence_* columns so the R
        builder reads both knobs with one code path; `quantity` says which.
delta_rank = rank_base - rank_mod: positive = the channel moves up (louder / earlier).
Receptor-side forms (ORN_DM1_rcp, ORN_DM5_rcp) are dropped: under silencing they act only in their own
channel's solve, so they cannot re-rank channels. Descriptive table, no test.
Out: data/derived/influence/al_neuromod_rerank_unsigned_sil.csv and data/derived/al_neuromod_rerank_unsigned_sil_category.csv.
"""
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import numpy as np, pandas as pd
from common.dcv_paths import REPO
B = REPO + "/"
U  = np.load(B+"handoff/f6_sweeps22_unsigned_sil.npz", allow_pickle=True)
CH = np.load(B+"handoff/f6_channels62.npz", allow_pickle=True)
Z  = np.load(B+"handoff/f6_setup22_sil.npz", allow_pickle=True)
assert bool(U["silenced"])
assert [str(g) for g in U["GL"]] == [str(c) for c in CH["chan"]]
keep = CH["keep"].astype(bool); assert keep.sum() == 61
chan = np.array([str(c) for c in CH["chan"]])[keep]
fn   = np.array([str(c) for c in CH["fn"]])[keep]
ccls = np.array([str(c) for c in CH["chan_cls"]])[keep]
HT = {"cooling", "dry", "humid", "evaporation", "heating"}
cat = np.array(["hygro/thermo" if f in HT else f for f in fn])
is_kc = U["is_kc"].astype(bool)
MODS_ALL = [str(m) for m in U["mods"]]; NSET = dict(zip(MODS_ALL, [int(n) for n in U["n_set"]]))
MODS = [m for m in MODS_ALL if not m.endswith("_rcp")]; assert len(MODS) == 20
GAINS = [round(float(g), 4) for g in U["gains"]]; TAUS = [round(float(t), 4) for t in U["taus"]]
XB, LB = U["XB"][:, keep], U["LB"][:, keep]
assert (XB >= 0).all()
reach = XB > 0
# the modulator that is itself a channel: the ORN_<glom>_src forms act on ORN_<glom>'s partners
self_ch = {m: m.replace("_src", "") for m in MODS if m.startswith("ORN_")}
READ = {"lateral horn": ~is_kc, "Kenyon cell": is_kc}

def levels(m, prefix, lv):  # the levels of knob `prefix` actually cached for modulator m
    return [l for l in lv if "%s_%s_%s" % (prefix, m, l) in U.files]

def mean_gain(X, mask):           # mean |x| over ALL readout neurons
    return np.abs(X[mask]).mean(0)
def mean_lat(L, mask):            # mean latency over REACHED pairs
    return np.nanmean(np.where(reach[mask], L[mask], np.nan), 0)

rows = []
for knob, prefix, lv, base, stat, qty in [("gain", "amp", GAINS, XB, mean_gain, "mean |influence| over readout neurons"),
                                          ("time constant", "lat", TAUS, LB, mean_lat, "mean latency to half max over reached pairs")]:
    for rname, rmask in READ.items():
        b = stat(base, rmask); rk_b = pd.Series(-b if knob == "gain" else b).rank(method="min").astype(int).values
        n_reach = reach[rmask].sum(0)
        for m in MODS:
            for l in levels(m, prefix, lv):
                A = U["%s_%s_%s" % (prefix, m, l)][:, keep]
                v = stat(A, rmask); rk_m = pd.Series(-v if knob == "gain" else v).rank(method="min").astype(int).values
                rows.append(pd.DataFrame({
                    "knob": knob, "quantity": qty, "readout": rname, "modulator": m, "level": l, "gain": l if knob == "gain" else 1.0,
                    "n_set": NSET[m], "silenced": True, "basis": "unsigned",
                    "channel": chan, "category": cat, "function_detailed": fn, "channel_class": ccls,
                    "self_channel": [c == self_ch.get(m, "") for c in chan], "n_reach": n_reach,
                    "abs_influence_base_61ch": b, "abs_influence_mod_61ch": v, "fold_61ch": v / b,
                    "rank_base": rk_b, "rank_mod": rk_m, "delta_rank": rk_b - rk_m}))
T = pd.concat(rows, ignore_index=True)
assert T.groupby(["knob", "readout", "modulator", "level"]).size().eq(61).all()
T.to_csv(B+"data/derived/influence/al_neuromod_rerank_unsigned_sil.csv", index=False)
C = (T.groupby(["knob", "readout", "modulator", "level", "category"])
       .agg(n_channels=("channel", "size"), median_delta_rank=("delta_rank", "median"), mean_delta_rank=("delta_rank", "mean"),
            n_up=("delta_rank", lambda v: int((v > 0).sum())), n_down=("delta_rank", lambda v: int((v < 0).sum())))
       .reset_index())
C.to_csv(B+"data/derived/al_neuromod_rerank_unsigned_sil_category.csv", index=False)
print("wrote al_neuromod_rerank_unsigned_sil.csv (%d rows; %s) and _category (%d rows)"
      % (len(T), dict(T.groupby("knob").apply(lambda d: d[["modulator", "level"]].drop_duplicates().shape[0])), len(C)))

# print the feeding-state arms at the lateral horn, both knobs (console only)
for knob, m, l in [("gain", "lLN2P_b", GAINS[0]), ("gain", "ORN_DM1_src", GAINS[-1]), ("gain", "ORN_DM5_src", GAINS[-1]),
                   ("time constant", "lLN2P_b", TAUS[-1]), ("time constant", "ORN_DM1_src", TAUS[-1])]:
    d = T[(T.knob == knob) & (T.readout == "lateral horn") & (T.modulator == m) & (T.level == l)].sort_values("delta_rank")
    print("\n%s %s %s | moving >= 3 ranks: %d up, %d down; max |delta| %d" % (knob, m, l, (d.delta_rank >= 3).sum(), (d.delta_rank <= -3).sum(), d.delta_rank.abs().max()))
    print("  fell most:", ", ".join("%s(%s) %+d" % (r.channel, r.category[:6], r.delta_rank) for r in d.head(5).itertuples()))
    print("  rose most:", ", ".join("%s(%s) %+d" % (r.channel, r.category[:6], r.delta_rank) for r in d.tail(5).itertuples()))
    print("  category medians:", ", ".join("%s %+.1f" % (k, v) for k, v in d.groupby("category").delta_rank.median().sort_values().items()))
