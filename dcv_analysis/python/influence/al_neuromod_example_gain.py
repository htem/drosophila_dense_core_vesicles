"""Figure 7 exemplar re-test: the two peptide examples (MIP, sNPF) gained like every other modulator.

Sets:  MIP   lLN2P_b's direct postsynaptic partners (set_lLN2P_b).
       sNPF  union of direct postsynaptic partners of the 14 ORN types with protein-level sNPF
             (gt_np_data snpf == 1; Carlsson et al. 2010), those ORNs themselves excluded.
Row gain x1.3416 and /1.3416 on each set (the partners weigh their inputs more or less), on the unsigned,
silenced operator pinned to the signed radius, built by importing python/influence/al_neuromod_sweeps_sil.py (not copied).
Stability is checked before solving; lLN2P_b at both gains is re-solved and compared with the cache.
Out: data/derived/influence/al_neuromod_example_gain_unsigned_sil.csv (readout x arm x level x channel: mean |x| before/after,
     rank, delta_rank = rank_base - rank_mod, positive = moves up) and ..._category.csv (median per odour category).
"""
import os, sys, time, numpy as np, pandas as pd, scipy.sparse as sp
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from fetch.fetch_data import np_truth_file
import al_neuromod_sweeps_sil as SW   # builds network, SETS, op() at import; NB also rewrites data/derived/al_neuromod_unsigned_ladder_sil.csv
from influence import influence_common as ic
B = SW.B; t0 = time.time()
U = np.load(B+"handoff/f6_sweeps22_unsigned_sil.npz", allow_pickle=True)
CH = np.load(B+"handoff/f6_channels62.npz", allow_pickle=True); keep = CH["keep"].astype(bool)
chan = np.array([str(c) for c in CH["chan"]])
GT = pd.read_csv(np_truth_file("gt_np_data.csv"), low_memory=False)   # local clone, else fetched
SNPF = sorted(set(GT.cell_type.astype(str)[GT.cell_type.astype(str).str.startswith("ORN_") & (GT.snpf.astype(str) == "1")]))
assert len(SNPF) == 14, SNPF
src = np.flatnonzero(np.isin(SW.ctype, SNPF))
post = np.flatnonzero(np.asarray(abs(SW.Wp[:, src]).sum(1)).ravel() > 0)
SW.SETS["sNPF_orns"] = (np.setdiff1d(post, src), "row", np.setdiff1d(post, src))
ARMS = {"lLN2P_b": "MIP (lLN2P_b partners)", "sNPF_orns": "sNPF (partners of the 14 sNPF ORN types)"}
LEVELS = [round(1/1.3416, 4), 1.3416]
print("sNPF ORN types present:", int(np.isin(SNPF, np.unique(SW.ctype)).sum()), "of 14 | neurons", len(src),
      "| set", len(SW.SETS["sNPF_orns"][0]), "| lLN2P_b set", len(SW.SETS["lLN2P_b"][0]), flush=True)

XB = np.abs(U["XB"]); ro, is_kc = SW.ro, SW.is_kc.astype(bool)
assert XB.shape[0] == len(ro)
cat = pd.read_csv(B+"data/derived/influence/al_neuromod_rerank_unsigned_sil.csv").drop_duplicates("channel").set_index("channel").category
rows = []
for m in ARMS:
    for g in LEVELS:
        A = SW.op(SW.Wu, g if g != 0.7454 else 1/1.3416, m)   # use the exact inverse, not the rounded label
        # Stability gate (settings/influence_convention.csv): rho(W_k') < 1 for every channel k. The full
        # operator's rho bounds every channel operator, so it suffices when < 1; otherwise measure each one.
        r = ic.rho(A)
        if r >= 1:
            rk = np.array([ic.spectral_radius(ic.channel_operator(A, SW.sens, SW.CN[k])) for k in range(len(SW.CN))])
            print("   %s x%.4f: full rho %.4f >= 1 -> per-channel max %.4f" % (m, g, r, rk.max()), flush=True)
            assert rk.max() < 1, (m, g, rk.max()); r = float(rk.max())
        X = np.abs(ic.silenced_steady(A, SW.S, SW.sens, SW.CN)[ro])
        if m == "lLN2P_b":
            k = "amp_lLN2P_b_%s" % ("0.7454" if g < 1 else "1.3416")
            print("   cache check %s: max |diff| %.2e" % (k, np.abs(X - np.abs(U[k])).max()), flush=True)
        for lab, msk in [("lateral horn", ~is_kc), ("Kenyon cells", is_kc)]:
            b = XB[msk][:, keep].mean(0); a = X[msk][:, keep].mean(0)
            rb = (-b).argsort().argsort() + 1; ra = (-a).argsort().argsort() + 1
            for j, c in enumerate(chan[keep]):
                rows.append(dict(arm=m, arm_label=ARMS[m], level=g, direction="up" if g > 1 else "down",
                                 readout=lab, channel=c, category=cat.get(c, "unlabelled"),
                                 in_set_channel=bool(np.isin(SW.CN[np.flatnonzero(chan == c)[0]], src).any()) if m == "sNPF_orns" else False,
                                 abs_base_61ch=b[j], abs_mod_61ch=a[j], fold_61ch=a[j]/b[j] if b[j] > 0 else np.nan,
                                 rank_base=int(rb[j]), rank_mod=int(ra[j]), delta_rank=int(rb[j] - ra[j]), rho_full=r))
        print("  %-10s gain %.4f  rho %.4f  (%.0fs)" % (m, g, r, time.time()-t0), flush=True)
D = pd.DataFrame(rows); D.to_csv(B+"data/derived/influence/al_neuromod_example_gain_unsigned_sil.csv", index=False)
C = D.groupby(["arm","direction","level","readout","category"]).agg(n_channels=("channel","size"),
      median_delta_rank=("delta_rank","median"), median_fold=("fold_61ch","median")).reset_index()
C.to_csv(B+"data/derived/al_neuromod_example_gain_unsigned_sil_category.csv", index=False)
print("wrote data/derived/al_neuromod_example_gain_unsigned_sil{,_category}.csv in %.0fs" % (time.time()-t0), flush=True)
