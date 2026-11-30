"""Figure 7 (antennal lobe): drive reallocated by raising a modulator's partners' gain, from the cached solves.

Ramin Khajeh / ASB (2026-11-12): Figure 7 reports ONE measure, the reallocation of a readout's sensory drive
among the sensory channels, the measure the BANC panels (Figure 7h-j) already use. For each readout neuron n and
sensory channel k, p_nk is channel k's share of n's summed steady-state influence over the 61 channels:
    p_nk = x_nk / sum_j x_nj,      R_n = 1/2 * sum_k |p'_nk - p_nk| * 100%   (drive reallocated)
x = |steady state| on the unsigned, input-normalised, silenced operator pinned at 0.852 (settings/influence_convention.csv),
before (XB) and after (amp_<modulator>_<gain>) a row-gain change on the modulator's direct partners. Nothing is re-solved:
every number is read from handoff/f6_sweeps22_unsigned_sil.npz, the cache written by python/influence/al_neuromod_sweeps_sil.py.

Outputs (data/derived/):
  al_neuromod_realloc_by_modulator.csv  modulator x readout: R (mean over readout neurons, %), n readout neurons, n partners
  al_neuromod_realloc_by_channel.csv    modulator x readout x channel: share change (points), the Figure 7d heatmap
  al_neuromod_realloc_by_category.csv   modulator x readout x odour category: change in the category's share (percentage
                                    points, mean over readout neurons) under gain x1.3416
  al_neuromod_realloc_mip.csv           lLN2P_b (MIP) x direction (raised x1.3416 / lowered /1.3416) x readout x channel and
                                    category: share before/after (%), change (points)
Check: R / 100 must equal the "share moved" rows of al_neuromod_lhon_vs_kc_within_neuron_unsigned_sil.csv (the same
quantity, computed independently by python/influence/al_neuromod_within_neuron_unsigned_sil.py); the script stops if they differ.

Run from the repo root: python3 python/influence/al_neuromod_reallocation.py
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from influence import influence_common as ic  # noqa: E402

B = ic.B
U = np.load(B + "handoff/f6_sweeps22_unsigned_sil.npz", allow_pickle=True)
CH = np.load(B + "handoff/f6_channels62.npz", allow_pickle=True)
keep = CH["keep"].astype(bool)
chan = np.array([str(c) for c in CH["chan"]])[keep]
assert keep.sum() == 61, keep.sum()

is_kc = U["is_kc"].astype(bool)
READOUTS = {"lateral horn": ~is_kc, "Kenyon cells": is_kc}
XB = np.abs(U["XB"])[:, keep]

# odour category per channel, display label as Figure 7 (e) draws it
FL = pd.read_csv(B + "data/derived/influence/al_neuromod_glomerulus_flavour_unsigned_sil.csv")
CAT = FL.drop_duplicates("channel").set_index("channel")["cat"]
missing = [c for c in chan if c not in CAT.index]
if missing:
    sys.exit(f"no odour category for channels {missing}")
cat = CAT.reindex(chan).to_numpy()

MODS = sorted(FL.modulator.unique())
assert len(MODS) == 20, MODS
# extra modulators solved on the same operator by python/influence/al_neuromod_extra_modulators.py (TRN_VP3b, ASB 2026-11-12)
XU = np.load(B + "handoff/f7_extra_mods_unsigned_sil.npz", allow_pickle=True)
assert np.array_equal(np.asarray(XU["ro"]), np.asarray(U["ro"])), "extra solves use different readout rows"
XMODS = [str(m) for m in XU["mods"]]
AMP = {m: np.abs(U[f"amp_{m}_1.3416"]) for m in MODS}
AMP.update({m: np.abs(XU[f"amp_{m}_1.3416"]) for m in XMODS})
ALL_MODS = MODS + XMODS
NSET = pd.Series([int(x) for x in U["n_set"]] + [int(x) for x in XU["n_set"]],
                 index=[str(m) for m in U["mods"]] + XMODS, name="n_partners")


def rank_departure(Xb, Xa):
    """1 - Spearman of a neuron's channel vector before vs after, mean over neurons with any variation
    (python/influence/al_neuromod_within_neuron_unsigned_sil.py's definition)."""
    ok = (Xb.std(1) > 0) & (Xa.std(1) > 0)
    rb = Xb[ok].argsort(1).argsort(1); ra = Xa[ok].argsort(1).argsort(1); n = Xb.shape[1]
    return float(1 - (1 - 6 * ((rb - ra) ** 2).sum(1) / (n * (n ** 2 - 1))).mean())
GAIN = "1.3416"


def shares(X):
    """per readout neuron, each channel's share of its summed influence (rows with no input are dropped by the caller)"""
    s = X.sum(1, keepdims=True)
    return X / np.where(s > 0, s, np.nan)


PB = shares(XB)


def realloc(X, msk):
    """mean over the readout neurons in msk of R_n (percent) and the per-channel mean share change (points)"""
    P = shares(X)
    ok = msk & np.isfinite(PB).all(1) & np.isfinite(P).all(1)
    d = P[ok] - PB[ok]
    return 50 * np.abs(d).sum(1).mean(), 100 * d.mean(0), 100 * PB[ok].mean(0), 100 * P[ok].mean(0), int(ok.sum())


rows_m, rows_c, rows_g = [], [], []
for m in ALL_MODS:
    X = AMP[m][:, keep]
    for lab, msk in READOUTS.items():
        R, dk, _, _, n = realloc(X, msk)
        rows_m.append(dict(modulator=m, readout=lab, gain=float(GAIN), drive_reallocated_pct=R, n_readout=n,
                           rank_departure=rank_departure(XB[msk], X[msk])))
        for c in pd.unique(cat):
            rows_c.append(dict(modulator=m, readout=lab, category=c, n_channels=int((cat == c).sum()),
                               share_change_pts=float(dk[cat == c].sum())))
        for j, ch in enumerate(chan):
            rows_g.append(dict(modulator=m, readout=lab, channel=ch, category=cat[j], share_change_pts=float(dk[j])))
M = pd.DataFrame(rows_m)
C = pd.DataFrame(rows_c)

# check against the independently computed "share moved" (same quantity, fraction). That table is over all 62
# channels (no `keep` mask), so the check recomputes on 62; the outputs above use the 61 the figure draws.
W = pd.read_csv(B + "data/derived/influence/al_neuromod_lhon_vs_kc_within_neuron_unsigned_sil.csv")
W = W[(W.knob == "gain") & (W.statistic == "share moved")]
XB62 = np.abs(U["XB"])
P62 = XB62 / np.maximum(XB62.sum(1, keepdims=True), 1e-300)
c62 = []
for m in MODS:
    X = np.abs(U[f"amp_{m}_{GAIN}"]); P = X / np.maximum(X.sum(1, keepdims=True), 1e-300)
    r = 0.5 * np.abs(P - P62).sum(1)
    c62.append({"modulator": m, "lateral horn": r[~is_kc].mean(), "Kenyon cells": r[is_kc].mean(),
                "rank_lh": rank_departure(XB62[~is_kc], X[~is_kc]), "rank_kc": rank_departure(XB62[is_kc], X[is_kc])})
chk = pd.DataFrame(c62).set_index("modulator").join(W.set_index("modulator")[["lhon", "kc"]], how="inner")
RK = pd.read_csv(B + "data/derived/influence/al_neuromod_lhon_vs_kc_within_neuron_unsigned_sil.csv")
RK = RK[(RK.knob == "gain") & (RK.statistic == "rank departure")].set_index("modulator")
rerr = max((chk["rank_lh"] - RK.loc[chk.index, "lhon"]).abs().max(), (chk["rank_kc"] - RK.loc[chk.index, "kc"]).abs().max())
print(f"rank departure check (62 channels) against the same table: max |diff| {rerr:.2e}")
if rerr > 1e-9:
    sys.exit("rank departure does not reproduce the independent table: stop")
err = max((chk["lateral horn"] - chk["lhon"]).abs().max(), (chk["Kenyon cells"] - chk["kc"]).abs().max())
print(f"check against al_neuromod_lhon_vs_kc_within_neuron_unsigned_sil.csv share moved: {len(chk)} modulators, max |diff| {err:.2e}")
if len(chk) != 20 or err > 1e-6:
    sys.exit("reallocation does not reproduce the independent share-moved table: stop")

M = M.merge(NSET, left_on="modulator", right_index=True, how="left")
M.to_csv(B + "data/derived/influence/al_neuromod_realloc_by_modulator.csv", index=False)
C.to_csv(B + "data/derived/influence/al_neuromod_realloc_by_category.csv", index=False)
pd.DataFrame(rows_g).to_csv(B + "data/derived/influence/al_neuromod_realloc_by_channel.csv", index=False)   # Figure 7d (glomerulus level, ASB 2026-11-12)

# the MIP example: lLN2P_b partners' gain raised and lowered
rows_e = []
for g, d in [("1.3416", "raised"), ("0.7454", "lowered")]:
    X = np.abs(U[f"amp_lLN2P_b_{g}"])[:, keep]
    for lab, msk in READOUTS.items():
        R, dk, pb, pa, n = realloc(X, msk)
        for j, c in enumerate(chan):
            rows_e.append(dict(direction=d, gain=float(g), readout=lab, channel=c, category=cat[j],
                               share_before_pct=pb[j], share_after_pct=pa[j], share_change_pts=dk[j],
                               drive_reallocated_pct=R, n_readout=n))
E = pd.DataFrame(rows_e)
E.to_csv(B + "data/derived/influence/al_neuromod_realloc_mip.csv", index=False)

# ---- rank versus reallocation (ASB 2026-11-12: one measure in the main figure, the other in S21, both interpreted) ----
# Rank departure (1 - Spearman rho of a neuron's channel vector before/after, al_neuromod_lhon_vs_kc_within_neuron_unsigned_sil.csv)
# weighs every channel equally; drive reallocated weighs channels by share. Why they order the two readouts differently:
# how many channels drive a readout neuron. Effective number of channels = 1 / sum_k p_k^2 at baseline (neurons with no drive
# dropped), and the share of the top three channels.
from scipy.stats import mannwhitneyu, spearmanr  # noqa: E402
ok = XB.sum(1) > 0
neff = 1 / (PB[ok] ** 2).sum(1)
top3 = np.sort(PB[ok], 1)[:, ::-1][:, :3].sum(1)
kc_ok = is_kc[ok]
Rw = M.pivot(index="modulator", columns="readout", values="drive_reallocated_pct")
rk = M.pivot(index="modulator", columns="readout", values="rank_departure").rename(columns={"lateral horn": "lhon", "Kenyon cells": "kc"})
rk = rk.loc[Rw.index]   # the 61 channels of the figure, every modulator including the extra solves
summ = dict(
    eff_channels_lh_median=float(np.median(neff[~kc_ok])), eff_channels_kc_median=float(np.median(neff[kc_ok])),
    eff_channels_mwu_p=float(mannwhitneyu(neff[~kc_ok], neff[kc_ok]).pvalue),
    top3_share_lh_median_pct=float(100 * np.median(top3[~kc_ok])), top3_share_kc_median_pct=float(100 * np.median(top3[kc_ok])),
    n_lh=int((~kc_ok).sum()), n_kc=int(kc_ok.sum()),
    realloc_kc_gt_lh_n=int((Rw["Kenyon cells"] > Rw["lateral horn"]).sum()),
    rank_lh_gt_kc_n=int((rk.lhon > rk.kc).sum()), n_modulators=int(len(Rw)),
    rho_rank_realloc_lh=float(spearmanr(Rw["lateral horn"], rk.lhon)[0]),
    rho_rank_realloc_kc=float(spearmanr(Rw["Kenyon cells"], rk.kc)[0]))
pd.DataFrame([summ]).to_csv(B + "data/derived/influence/al_neuromod_realloc_vs_rank.csv", index=False)
print(pd.Series(summ).to_string())

print(M.pivot(index="modulator", columns="readout", values="drive_reallocated_pct").round(2).to_string())
four = E[E.channel.isin(["ORN_DM1", "ORN_DM4", "ORN_DM2", "ORN_DM5"])]
print(four.pivot_table(index="channel", columns=["direction", "readout"], values="share_change_pts").round(3).to_string())
print("wrote al_neuromod_realloc_by_modulator.csv, al_neuromod_realloc_by_category.csv, al_neuromod_realloc_mip.csv")
