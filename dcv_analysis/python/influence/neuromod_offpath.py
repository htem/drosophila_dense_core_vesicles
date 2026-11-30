"""Figure S15 (h): do the Figure 7 neuromodulation effects need the modulator, or its partners, ON the
shortest sensory -> readout path?

ASB 2026-10-18: the Figure 7 thought experiment claims flow can be altered even when the DCV-rich neuron, and
its direct targets, are NOT on the shortest path. For every reported manipulation (modulator m; partner set P,
m's direct postsynaptic partners whose INPUTS are gained) and every (sensory channel k -> readout r) pair, the
shortest path from k's neurons to r's neurons is found on the model's own unmodulated graph (unsigned pinned
operator, edges >= 3 synapses, input-normalised; every sensory neuron outside k deleted, as under silencing):
  (a) HOP     fewest edges; node v is on SOME shortest path iff d_S(v) + d_T(v) = d*.
  (b) STRONG  length = sum of -log W_ij (the path carrying the largest weight product): the single best path,
              and the near-tie set d_S(v) + d_T(v) <= 1.01 d*.
d_T is computed once per readout on the graph with ALL sensory neurons removed; this is exact, because a
shortest path from a source set has no interior source node and other channels are deleted anyway
(back_at_sources() handles the sources themselves).
Classes per (manipulation, k, r, definition): ON-PATH-MODULATOR (a neuron of m on the path), ON-PATH-PARTNER
(none of m, some of P), OFF-PATH (neither). Endpoints count (conservative: makes OFF-PATH rarer). Gain knob: a
partner is on-path only if an edge INTO it is a path edge (the gain scales its inputs); time-constant knob:
any path node (class_*_node columns).
Per-target check: a readout is a pool, so its nearest neuron is close by construction; each readout neuron is
also classified by its OWN shortest paths, giving the share of r's baseline drive (off_drive_*) and of the
gain-induced change (off_change_*) landing on neurons whose paths avoid m and P.
Efferent rule (an efferent neuron's axon leaves the volume): an efferent neuron is never a modulator (source); the BANC arm
drops efferent cluster members exactly as neuromod_cluster_flow_unsigned_sil.py does (its n_part is asserted), and the
screen arm takes partners() and the gate status from the FAFB screen, where wholly efferent types are excluded.
Effect sizes are read from the tables Figure 7 draws, never recomputed: AL (data/derived/influence/al_neuromod_rerank_unsigned_sil.csv,
|delta_rank|, paper threshold >= 3 ranks); SCREEN (per-channel share change RE-SOLVED with neuromod_screen_final_sil.py's
operator and solver, checked against the committed sum_abs_pp before writing); BANC
(data/derived/influence/neuromod_cluster_sensory_effector_flow_unsigned_sil.csv, share_in_effector_change and rank change).
"Large" = |effect| >= the 90th percentile within experiment and knob.

Run:   python python/influence/neuromod_offpath.py al | banc | screen | summary | examples      (screen: run detached)
Writes data/derived/influence/neuromod_offpath_{al,banc,screen}.csv (one row per manipulation x channel x readout x knob),
       data/derived/influence/neuromod_offpath_summary.csv (what S15 (h) draws), data/derived/influence/neuromod_offpath_examples.csv,
       handoff/neuromod_offpath_screen_paths.csv (the screen channels' shortest paths; gitignored).
"""
from __future__ import annotations
from common.fork_safe import fork_pool   # stops on macOS unless BLAS is single-threaded (Accelerate + fork deadlocks)
import sys, os, time, json
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.sparse.csgraph import dijkstra

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common.dcv_paths import REPO

B = REPO + "/"
TIE = 0.01
N_PROC = int(os.environ.get("SCREEN_THREADS", "9"))
CLASSES = ["ON-PATH-MODULATOR", "ON-PATH-PARTNER", "OFF-PATH"]


# ---------------------------------------------------------------------------------------- graph ----
def fwd(Wk):
    """W_k[post, pre] -> forward adjacency A[pre, post] with weights W."""
    A = Wk.T.tocsr().astype(np.float64); A.eliminate_zeros(); return A

def neglog(A):  # weights in (0, 1) -> path lengths -log W
    L = A.copy(); assert (L.data > 0).all() and (L.data < 1).all(), "weights must lie in (0, 1)"
    L.data = -np.log(L.data); return L

def drop_nodes(A, rm):  # zero the rows and columns of nodes rm
    d = np.ones(A.shape[0]); d[rm] = 0.0; D = sp.diags(d)
    M = (D @ A @ D).tocsr(); M.eliminate_zeros(); return M


class ChannelPaths:
    """Forward distances from channel k's neurons on the silenced graph A_k (hop and strong)."""
    def __init__(self, A_k, src):
        self.src = np.asarray(src, int)
        self.A = A_k; self.L = neglog(A_k)
        self.dh = dijkstra(A_k, unweighted=True, indices=self.src, min_only=True)
        self.dw, self.pred, _ = dijkstra(self.L, indices=self.src, min_only=True, return_predecessors=True)
        self.order_w = np.argsort(self.dw)

    def best_path(self, tgt):
        t = tgt[np.argmin(self.dw[tgt])]; p = [t]
        while self.pred[p[-1]] >= 0: p.append(self.pred[p[-1]])
        return p[::-1]


class ReadoutPaths:
    """Backward distances to readout r's neurons on the graph with every sensory neuron removed."""
    def __init__(self, A0, L0, tgt):
        self.tgt = np.asarray(tgt, int)
        self.bh = dijkstra(A0.T.tocsr(), unweighted=True, indices=self.tgt, min_only=True)
        self.bw = dijkstra(L0.T.tocsr(), indices=self.tgt, min_only=True)


def back_at_sources(Cp, bh0, bw0):
    """d_T at the source nodes themselves: one step out to a non-sensory neighbour, then d_T."""
    A, L, s = Cp.A, Cp.L, Cp.src
    bh = np.full(len(s), np.inf); bw = np.full(len(s), np.inf)
    As, Ls = A[s], L[s]
    for i in range(len(s)):
        a, b = As.indptr[i], As.indptr[i + 1]
        if b > a:
            nb = As.indices[a:b]
            bh[i] = (1 + bh0[nb]).min(); bw[i] = (Ls.data[a:b] + bw0[nb]).min()
    return bh, bw


def path_sets(Cp, Rp):
    """Node masks for the three path definitions (hop set, strong near-tie set, strong best path)."""
    bh = Rp.bh.copy(); bw = Rp.bw.copy()
    sh, sw = back_at_sources(Cp, Rp.bh, Rp.bw)
    bh[Cp.src] = np.minimum(bh[Cp.src], sh); bw[Cp.src] = np.minimum(bw[Cp.src], sw)
    tgt = Rp.tgt
    dh_star = Cp.dh[tgt].min(); dw_star = Cp.dw[tgt].min()
    if not np.isfinite(dh_star):
        return None
    on_h = np.isfinite(Cp.dh) & np.isclose(Cp.dh + bh, dh_star)
    on_t = np.isfinite(Cp.dw) & (Cp.dw + bw <= dw_star * (1 + TIE) + 1e-12)
    best = Cp.best_path(tgt)
    on_b = np.zeros(len(Cp.dh), bool); on_b[best] = True
    return dict(hop=on_h, tie=on_t, best=on_b, d_hop=float(dh_star), d_strong=float(dw_star),
                n_hop_nodes=int(on_h.sum()), n_tie_nodes=int(on_t.sum()), best_path=best)


def classify(mask, mod_nodes, part_nodes, src=None):
    """src given = the GAIN rule: the gain scales a partner's INPUTS, so a partner touches a path only when
    an edge INTO it is a path edge, i.e. it is a non-source node of the path. src None = the NODE rule
    (any path node, sources included), which is the right one for the time-constant knob."""
    if mask[mod_nodes].any(): return CLASSES[0]
    p = part_nodes if src is None else np.setdiff1d(part_nodes, src)
    if mask[p].any(): return CLASSES[1]
    return CLASSES[2]

def classes(PS, mod_nodes, part_nodes, src):  # class per path definition, under the gain rule and the node rule
    out = {}
    for name, key in [("hop", "hop"), ("strong", "best"), ("strong_tie", "tie")]:
        out["class_" + name] = classify(PS[key], mod_nodes, part_nodes, src)
        out["class_" + name + "_node"] = classify(PS[key], mod_nodes, part_nodes, None)
    return out

def edge_rule(Xm, Xa, src):
    """Per-target flags under the gain rule: a source neuron in P does not put P on the path."""
    Xk = Xa.copy(); Xk[src] = Xm[src]; return Xk


# ------------------------------------------------------------------------- per-target flags ----
def dag_flags(Cp, X):
    """Hop: X_flag[v, m] = some shortest path from the channel to v passes through a node with X[., m].
    X is (N, M) bool. Propagated level by level along the shortest-path DAG (u -> w, d(w) = d(u) + 1)."""
    d = Cp.dh
    if getattr(Cp, "dag", None) is None:               # cached: the screen calls this 2 x 13 times per type
        A = Cp.A.tocoo()
        ok = np.isfinite(d[A.row]) & np.isfinite(d[A.col]) & (d[A.col] == d[A.row] + 1)
        Cp.dag = sp.csr_matrix((np.ones(ok.sum()), (A.col[ok], A.row[ok])), shape=A.shape)   # D[w, u]
    D = Cp.dag
    F = X.copy()
    dmax = int(np.nanmax(np.where(np.isfinite(d), d, np.nan)))
    for lv in range(1, dmax + 1):
        rows = np.flatnonzero(d == lv)
        if len(rows) == 0: continue
        F[rows] |= (D[rows] @ F.astype(np.float32)) > 0
    return F

def tree_flags(Cp, X):
    """Strong: X_flag[v, m] = the single best path to v passes through a node with X[., m]. Ancestor flags
    by pointer doubling on the predecessor tree (exact: after step i a node holds every ancestor within 2^i)."""
    p = Cp.pred.copy(); root = p < 0; p[root] = np.flatnonzero(root)
    F = X.copy()
    for _ in range(64):
        F = F | F[p]
        p2 = p[p]
        if np.array_equal(p2, p): break
        p = p2
    return F

def target_fractions(Fm_h, Fa_h, Fm_w, Fa_w, tgt, wts):
    """Share of weight `wts` (over readout neurons tgt) whose own path avoids m and P, per manipulation."""
    w = np.asarray(wts, float); tot = w.sum()
    if tot <= 0: return np.full(Fa_h.shape[1], np.nan), np.full(Fa_h.shape[1], np.nan)
    off_h = (~Fa_h[tgt]).astype(float).T @ w / tot
    off_w = (~Fa_w[tgt]).astype(float).T @ w / tot
    return off_h, off_w


# ------------------------------------------------------------------------------------- AL arm ----
def arm_al():
    t0 = time.time()
    from influence import influence_common as ic
    Z = np.load(B + "handoff/f6_setup22_sil.npz", allow_pickle=True)
    U = np.load(B + "handoff/f6_sweeps22_unsigned_sil.npz", allow_pickle=True)
    CH = np.load(B + "handoff/f6_channels62.npz", allow_pickle=True)
    Wp = sp.load_npz(B + "handoff/f6_W22_signed.npz")
    r_s, r_env = float(Z["rho_signed"]), float(Z["rho_envelope"])
    Wu = (abs(Wp) * (r_s / r_env)).tocsr()               # exactly al_neuromod_sweeps_sil.Wu
    assert abs(ic.rho(Wu) - r_s) < 1e-6
    cls, ctype, sens = Z["cls"].astype(str), Z["ctype"].astype(str), Z["sensory"].astype(bool)
    chans = [str(c) for c in Z["chans"]]; chan_cls = [str(c) for c in Z["chan_cls"]]
    assert chans == [str(c) for c in CH["chan"]]
    CN = [np.flatnonzero((cls == c) & (ctype == t)) for t, c in zip(chans, chan_cls)]
    ro, is_kc = Z["ro"], Z["is_kc"].astype(bool)
    READ = {"lateral horn": ro[~is_kc], "Kenyon cell": ro[is_kc]}
    T = pd.read_csv(B + "data/derived/influence/al_neuromod_rerank_unsigned_sil.csv")
    T = T[((T.knob == "gain") & (T.level == 1.3416)) | ((T.knob == "time constant") & (T.level == 3.0))]
    MODS = sorted(T.modulator.unique()); assert len(MODS) == 20
    SRC_TYPE = {m: ("CB3623" if m == "VP2+Z_lvPN" else m.replace("_src", "")) for m in MODS}
    mod_nodes = {m: np.flatnonzero(ctype == SRC_TYPE[m]) for m in MODS}
    part_nodes = {m: Z["set_" + m] for m in MODS}
    for m in MODS:
        assert len(mod_nodes[m]) > 0, m
        _, p = ic.partners(Wp, ctype, SRC_TYPE[m]); assert np.array_equal(np.sort(p), np.sort(part_nodes[m])), m
    N = Wu.shape[0]
    Xm = np.zeros((N, len(MODS)), bool); Xa = np.zeros((N, len(MODS)), bool)
    for i, m in enumerate(MODS):
        Xm[mod_nodes[m], i] = True; Xa[mod_nodes[m], i] = True; Xa[part_nodes[m], i] = True
    A0 = fwd(ic.channel_operator(Wu, sens, np.array([], int))); L0 = neglog(A0)
    RP = {r: ReadoutPaths(A0, L0, t) for r, t in READ.items()}
    XB = np.abs(U["XB"]); ro_pos = {n: i for i, n in enumerate(ro)}
    keep = CH["keep"].astype(bool)
    rows, ex = [], []
    for k, ch in enumerate(chans):
        if not keep[k]: continue
        Cp = ChannelPaths(fwd(ic.channel_operator(Wu, sens, CN[k])), CN[k])
        Xk = edge_rule(Xm, Xa, CN[k])
        Fm_h, Fa_h = dag_flags(Cp, Xm), dag_flags(Cp, Xk)
        Fm_w, Fa_w = tree_flags(Cp, Xm), tree_flags(Cp, Xk)
        for r, tgt in READ.items():
            PS = path_sets(Cp, RP[r])
            if PS is None: continue
            pos = np.array([ro_pos[j] for j in tgt])
            off_dh, off_dw = target_fractions(Fm_h, Fa_h, Fm_w, Fa_w, tgt, XB[pos, k])
            for i, m in enumerate(MODS):
                ch_rows = {}
                for knob, key in [("gain", "amp_%s_1.3416" % m)]:
                    dX = np.abs(np.abs(U[key][pos, k]) - XB[pos, k])
                    ch_rows[knob] = target_fractions(Fm_h, Fa_h, Fm_w, Fa_w, tgt, dX)
                base = dict(arm="AL", manipulation=m, channel=ch, readout=r, n_mod=len(mod_nodes[m]),
                            n_part=len(part_nodes[m]), self_channel=(SRC_TYPE[m] == ch),
                            d_hop=PS["d_hop"], d_strong=PS["d_strong"], n_hop_nodes=PS["n_hop_nodes"],
                            n_tie_nodes=PS["n_tie_nodes"], best_path_len=len(PS["best_path"]) - 1,
                            **classes(PS, mod_nodes[m], part_nodes[m], CN[k]),
                            off_drive_hop=off_dh[i], off_drive_strong=off_dw[i],
                            off_change_hop=ch_rows["gain"][0][i], off_change_strong=ch_rows["gain"][1][i],
                            best_path=" > ".join(f"{ctype[v]}" for v in PS["best_path"]),
                            best_path_ids=" > ".join(str(Z["nodes"][v]) for v in PS["best_path"]))
                rows.append(base)
        print(f"[al] {ch:10s} done ({time.time()-t0:.0f}s)", flush=True)
    P = pd.DataFrame(rows)
    E = T[["knob", "readout", "modulator", "channel", "delta_rank", "rank_base", "rank_mod", "fold_61ch"]].rename(
        columns={"modulator": "manipulation"})
    O = E.merge(P, on=["manipulation", "channel", "readout"], how="left", validate="many_to_one")
    assert O.class_hop.notna().all(), O[O.class_hop.isna()].head()
    O["effect"] = O.delta_rank.abs().astype(float); O["effect_name"] = "|delta rank| of channel among 61"
    O["paper_threshold_large"] = O.effect >= 3
    O.loc[O.knob != "gain", ["off_change_hop", "off_change_strong"]] = np.nan   # the change weights are |x'-x*| of the GAIN solve
    O.to_csv(B + "data/derived/influence/neuromod_offpath_al.csv", index=False)
    print(f"[al] wrote data/derived/influence/neuromod_offpath_al.csv ({len(O)} rows, {time.time()-t0:.0f}s)", flush=True)


# ----------------------------------------------------------------------------------- BANC arm ----
def arm_banc():
    t0 = time.time()
    import neuromod_cluster_flow_unsigned_sil as CF
    import neuromod_arms as F
    import neuromod_function_shifts_banc as BB
    from neuromod_cluster_sensory_effector_flow import canon, MEMB, SENS_MIN, EFF_MIN, banc_members, efferent_mask
    G = BB.build(); mg, idx, n = G["meta"], G["idx"], G["n"]
    Wa_raw = G["Wabs"].tocsr(); rho_raw = CF.rho_arnoldi(Wa_raw)
    Wa = (Wa_raw * (CF.PIN / rho_raw)).tocsr()
    print(f"[banc] n={n} nnz={Wa.nnz} rho_raw={rho_raw:.6f} ({time.time()-t0:.0f}s)", flush=True)
    # channels, effector pools and readout pools: neuromod_cluster_flow_unsigned_sil.main(), verbatim
    sens = mg[mg.super_class.astype(str).str.startswith("sensory") & mg.body_part_sensory.notna()].copy()
    sens["bp"] = sens.body_part_sensory.map(canon)
    sc = sens.bp.value_counts(); sens_bps = sorted(sc[sc >= SENS_MIN].index)
    all_sens_rows = np.array([idx[f] for f in sens.fid], dtype=int)
    chan_rows = {b: np.array([idx[f] for f in sens.loc[sens.bp == b, "fid"]], dtype=int) for b in sens_bps}
    eff = mg[mg.body_part_effector.notna() & (mg.body_part_effector.astype(str) != "unknown")].copy()
    _sc = eff.super_class.astype(str)
    eff["kind"] = np.where(_sc == "motor", "motor", np.where(_sc.str.contains("visceral_circulatory"), "visceral_circulatory", "other"))
    eff = eff[eff.kind != "other"]
    eff["bp"] = eff.body_part_effector.astype(str) + np.where(eff.kind == "motor", " (motor)", " (visceral)")
    ec = eff.bp.value_counts(); eff_bps = sorted(ec[ec >= EFF_MIN].index)
    eff_rows = {b: np.array([idx[f] for f in eff.loc[eff.bp == b, "fid"]], dtype=int) for b in eff_bps}
    cls_ = mg.cell_class.astype(str); scl_ = mg.super_class.astype(str); cty_ = mg.cell_type.astype(str)
    nmr_ = mg.neuromere.astype(str) if "neuromere" in mg.columns else pd.Series("nan", index=mg.index)
    POOLS = {
        "Kenyon cells": cls_ == "kenyon_cell",
        "PAM DANs": (cls_ == "mushroom_body_dopaminergic_neuron") & cty_.str.startswith("PAM"),
        "PPL1 DANs": (cls_ == "mushroom_body_dopaminergic_neuron") & cty_.str.startswith("PPL1"),
        "MBONs": cls_ == "mushroom_body_output_neuron",
        "CX input": cls_ == "central_complex_input_neuron",
        "CX output": cls_ == "central_complex_output_neuron",
        "lateral horn": cls_.str.contains("lateral_horn"),
        "descending neurons": cls_ == "descending_neuron",
        "ascending neurons": cls_ == "ascending_neuron",
        "neurosecretory cells": cls_.str.contains("neurosecretory"),
        "circadian neurons": cls_ == "circadian_neuron",
        "visual projection": scl_ == "visual_projection",
        "optic lobe intrinsic": scl_ == "optic_lobe_intrinsic",
    }
    for nm in ["T1", "T2", "T3"] + ["A%d" % k for k in range(1, 11)]:
        m_ = scl_.str.startswith("ventral_nerve_cord") & (nmr_ == nm)
        if int(m_.sum()) >= 20: POOLS["VNC " + nm] = m_
    pool_rows = {p_: np.array([idx[f] for f in mg.loc[m_, "fid"] if f in idx], dtype=int) for p_, m_ in POOLS.items()}
    readouts = list(eff_bps) + [p_ for p_ in POOLS if len(pool_rows[p_]) > 0]
    ro_rows = {**eff_rows, **pool_rows}
    D = pd.read_csv(B + "data/derived/influence/neuromod_cluster_sensory_effector_flow_unsigned_sil.csv")
    D = D[D.status == "ok"]
    assert set(D.sensory) == set(sens_bps) and set(D.effector) == set(readouts), "pools differ from the committed table"
    memb = pd.read_csv(MEMB)
    mb = banc_members(memb)
    type_rows = {ct: np.array([idx[f] for f in g.fid], dtype=int) for ct, g in mg.groupby(mg.cell_type.astype(str))}
    clusters = sorted(D.cluster.unique(), key=lambda c: int(c[1:]))
    mod_nodes, part_nodes = {}, {}
    is_eff = efferent_mask(mg, idx, n)     # as in the producer: efferent members are not sources
    for c in clusters:
        present = [t for t in sorted(set(mb.loc[mb.cluster == c, "cell_type"].astype(str))) if t in type_rows]
        src_all = np.unique(np.concatenate([type_rows[t] for t in present]))
        src = src_all[~is_eff[src_all]]
        mod_nodes[c] = src; part_nodes[c] = F.partners_of(G, src, own_rows=src_all)   # members are never partners
        assert len(part_nodes[c]) == int(D.loc[D.cluster == c, "n_part"].iloc[0]), c
    Xm = np.zeros((n, len(clusters)), bool); Xa = np.zeros((n, len(clusters)), bool)
    for i, c in enumerate(clusters):
        Xm[mod_nodes[c], i] = True; Xa[mod_nodes[c], i] = True; Xa[part_nodes[c], i] = True
    A_full = fwd(Wa)
    A0 = drop_nodes(A_full, all_sens_rows); L0 = neglog(A0)
    RP = {}
    for e in readouts:
        RP[e] = ReadoutPaths(A0, L0, ro_rows[e])
    print(f"[banc] {len(readouts)} readout backward searches ({time.time()-t0:.0f}s)", flush=True)
    names = mg.set_index(mg.fid.astype(str)).cell_type.astype(str).reindex(G["nodes"]).fillna("?").values
    rows = []
    for k in sens_bps:
        keep = np.ones(n, bool); keep[all_sens_rows] = False; keep[chan_rows[k]] = True
        A_k = drop_nodes(A_full, np.flatnonzero(~keep))
        Cp = ChannelPaths(A_k, chan_rows[k])
        # baseline drive per neuron for the per-target weighting: the committed producer's solve
        Wk = sp.diags(keep.astype(float)) @ Wa @ sp.diags(keep.astype(float))
        s = np.zeros(n); s[chan_rows[k]] = 1.0
        x0, res = CF.solve(Wk.tocsr(), s); assert res < 1e-6, (k, res)
        Xk = edge_rule(Xm, Xa, chan_rows[k])
        Fm_h, Fa_h = dag_flags(Cp, Xm), dag_flags(Cp, Xk)
        Fm_w, Fa_w = tree_flags(Cp, Xm), tree_flags(Cp, Xk)
        for e in readouts:
            PS = path_sets(Cp, RP[e])
            if PS is None: continue
            tgt = ro_rows[e]
            off_dh, off_dw = target_fractions(Fm_h, Fa_h, Fm_w, Fa_w, tgt, np.abs(x0[tgt]))
            for i, c in enumerate(clusters):
                rows.append(dict(arm="BANC", manipulation=c, sensory=k, effector=e, n_mod=len(mod_nodes[c]),
                                 n_part=len(part_nodes[c]), d_hop=PS["d_hop"], d_strong=PS["d_strong"],
                                 n_hop_nodes=PS["n_hop_nodes"], n_tie_nodes=PS["n_tie_nodes"],
                                 best_path_len=len(PS["best_path"]) - 1,
                                 **classes(PS, mod_nodes[c], part_nodes[c], chan_rows[k]),
                                 off_drive_hop=off_dh[i], off_drive_strong=off_dw[i],
                                 best_path=" > ".join(names[v] for v in PS["best_path"]),
                                 best_path_ids=" > ".join(str(G["nodes"][v]) for v in PS["best_path"])))
        print(f"[banc] {k:24s} done ({time.time()-t0:.0f}s)", flush=True)
    P = pd.DataFrame(rows)
    E = D[["cluster", "cluster_name", "sensory", "effector", "readout_kind", "flow_base", "flow_mod", "log2_ratio",
           "share_in_effector_baseline", "share_in_effector_perturbed", "share_in_effector_change"]].rename(columns={"cluster": "manipulation"})
    rb = E.groupby(["manipulation", "effector"]).share_in_effector_baseline.rank(ascending=False, method="min")
    rm = E.groupby(["manipulation", "effector"]).share_in_effector_perturbed.rank(ascending=False, method="min")
    E["delta_rank"] = (rb - rm).astype(int)
    O = E.merge(P, on=["manipulation", "sensory", "effector"], how="left", validate="one_to_one")
    O = O[O.class_hop.notna()].copy()      # an unreachable (k, r) pair has no path and no effect to explain
    O["knob"] = "gain"; O["readout"] = O.effector; O["channel"] = O.sensory
    O["effect"] = O.share_in_effector_change.abs() * 100; O["effect_name"] = "|change in channel's share of readout drive|, pp"
    O["paper_threshold_large"] = np.nan
    O.to_csv(B + "data/derived/influence/neuromod_offpath_banc.csv", index=False)
    print(f"[banc] wrote data/derived/influence/neuromod_offpath_banc.csv ({len(O)} rows, {time.time()-t0:.0f}s)", flush=True)


# --------------------------------------------------------------------------------- screen arm ----
_SG = {}

def _screen_one(t):
    from influence import influence_common as IC
    from neuromod_screen_unsigned import partners
    G, Wk, xb_full, ro, CPS, PSS, stat, gain, S = (_SG[k] for k in ["G", "Wk", "xb", "ro", "CPS", "PSS", "stat", "gain", "S"])
    src, ps = partners(G, t)
    if stat[t] != "ok" or not len(ps):
        return dict(manipulation=t, status=stat[t] if len(ps) else "no partners")
    N = G["N"]
    Xm = np.zeros((N, 1), bool); Xm[src] = True
    Xa = Xm.copy(); Xa[ps] = True
    X = np.zeros((len(ro), len(Wk))); res = []
    out = []
    for j in range(len(Wk)):
        x, r = IC.solve_channel_iterative(IC.scale_rows(Wk[j], ps, gain), S[:, j], x0=xb_full[:, j])
        X[:, j] = x[ro]; res.append(r)
    xb = xb_full[ro]
    sb = np.abs(xb).sum(0); sb = 100 * sb / sb.sum(); sa = np.abs(X).sum(0); sa = 100 * sa / sa.sum()
    rb = (-sb).argsort().argsort() + 1; ra = (-sa).argsort().argsort() + 1
    for j in range(len(Wk)):
        Cp, PS = CPS[j], PSS[j]
        Xk = edge_rule(Xm, Xa, Cp.src)
        Fm_h, Fa_h = dag_flags(Cp, Xm), dag_flags(Cp, Xk)
        Fm_w, Fa_w = tree_flags(Cp, Xm), tree_flags(Cp, Xk)
        od = target_fractions(Fm_h, Fa_h, Fm_w, Fa_w, ro, np.abs(xb[:, j]))
        oc = target_fractions(Fm_h, Fa_h, Fm_w, Fa_w, ro, np.abs(X[:, j] - xb[:, j]))
        out.append(dict(channel_index=j, pp_change=float(sa[j] - sb[j]), share_base=float(sb[j]), share_mod=float(sa[j]),
                        delta_rank=int(rb[j] - ra[j]),
                        **classes(PS, src, ps, Cp.src),
                        off_drive_hop=float(od[0][0]), off_drive_strong=float(od[1][0]),
                        off_change_hop=float(oc[0][0]), off_change_strong=float(oc[1][0])))
    return dict(manipulation=t, status="ok", n_mod=len(src), n_part=len(ps), max_residual=float(max(res)),
                sum_abs_pp=float(np.abs(sa - sb).sum()), per_channel=out)


def arm_screen():
    t0 = time.time()
    import multiprocessing as mp
    from influence import influence_common as IC
    from neuromod_screen_unsigned import build
    from neuromod_screen_final_sil import convention, OUT_RHO, OUT_BASE, OUT_MAIN
    pin, gain_top, _ = convention()
    G = build(); N, ro, CH, S = G["N"], G["ro"], G["CH"], G["S"]
    W = (G["Wu"] * (pin / 0.99)).tocsr()
    is_sens = G["is_sens"]
    chan_rows = [np.flatnonzero(S[:, j] > 0) for j in range(len(CH))]
    Wk = [IC.channel_operator(W, is_sens, r) for r in chan_rows]
    xb_full = np.load(OUT_BASE)
    Dr = pd.read_csv(OUT_RHO); stat = dict(zip(Dr.cell_type, Dr.status))
    M = pd.read_csv(OUT_MAIN); M = M[(M.gain_used == gain_top)]
    A0 = drop_nodes(fwd(W), np.flatnonzero(is_sens)); L0 = neglog(A0)
    RP = ReadoutPaths(A0, L0, ro)
    CPS = [ChannelPaths(fwd(Wk[j]), chan_rows[j]) for j in range(len(CH))]
    PSS = [path_sets(CPS[j], RP) for j in range(len(CH))]
    for Cp in CPS: dag_flags(Cp, np.zeros((N, 1), bool))      # build the DAG caches before the fork
    print(f"[screen] N={N} channels={len(CH)} d_hop*={[p['d_hop'] for p in PSS]} hop-set sizes={[p['n_hop_nodes'] for p in PSS]} "
          f"({time.time()-t0:.0f}s)", flush=True)
    _SG.update(G=G, Wk=Wk, xb=xb_full, ro=ro, CPS=CPS, PSS=PSS, stat=stat, gain=gain_top, S=S)
    ct = G["ct"]
    ex = [dict(channel=CH[j], d_hop=p["d_hop"], d_strong=p["d_strong"], n_hop_nodes=p["n_hop_nodes"],
               n_tie_nodes=p["n_tie_nodes"], best_path=" > ".join(ct[v] for v in p["best_path"])) for j, p in enumerate(PSS)]
    pd.DataFrame(ex).to_csv(B + "handoff/neuromod_offpath_screen_paths.csv", index=False)
    TY = list(G["TYPES"]); rows = []; done = 0
    if os.environ.get("SCREEN_LIMIT"): TY = TY[:int(os.environ["SCREEN_LIMIT"])]
    # OFFPATH_REFRESH=1: carry the committed table's rows for every manipulation still 'ok' with unchanged n_mod and
    # n_part (a row depends only on the fixed operator, baselines, paths and its own m and P), re-solve the rest,
    # and first re-solve OFFPATH_RECHECK (default 8) carried types, stopping unless they match the committed rows.
    REFRESH = os.environ.get("OFFPATH_REFRESH", "") == "1"
    OUT_SCREEN = B + "data/derived/influence/neuromod_offpath_screen.csv"
    PRIOR, RECHECK = pd.DataFrame(), []
    if REFRESH:
        PRIOR = pd.read_csv(OUT_SCREEN)
        nm, np_ = dict(zip(Dr.cell_type, Dr.n_src)), dict(zip(Dr.cell_type, Dr.n_part))
        keep = PRIOR.manipulation.map(stat).eq("ok") & PRIOR.manipulation.map(nm).eq(PRIOR.n_mod) \
            & PRIOR.manipulation.map(np_).eq(PRIOR.n_part)
        gone = sorted(set(PRIOR.manipulation[~keep]))
        PRIOR = PRIOR[keep].copy()
        kept = sorted(set(PRIOR.manipulation))
        n_chk = int(os.environ.get("OFFPATH_RECHECK", "8"))
        RECHECK = [kept[i] for i in np.linspace(0, len(kept) - 1, n_chk).astype(int)] if n_chk else []
        TY = RECHECK + [t for t in TY if t not in set(kept) and stat.get(t) == "ok"]
        print(f"[screen] refresh: {len(kept)} manipulations carried, {len(gone)} dropped or re-derived "
              f"({', '.join(gone[:40])}), {len(TY)} to solve incl. {len(RECHECK)} re-checks", flush=True)
    PART = B + "handoff/neuromod_offpath_screen_partial.csv"
    with fork_pool(N_PROC) as pool:
        for r in pool.imap_unordered(_screen_one, TY, chunksize=2):
            done += 1
            if r["status"] == "ok":
                for c in r["per_channel"]:
                    rows.append(dict(arm="screen", manipulation=r["manipulation"], channel=CH[c["channel_index"]], readout="central brain intrinsic",
                                     n_mod=r["n_mod"], n_part=r["n_part"], max_residual=r["max_residual"], sum_abs_pp_check=r["sum_abs_pp"],
                                     d_hop=PSS[c["channel_index"]]["d_hop"], d_strong=PSS[c["channel_index"]]["d_strong"],
                                     n_hop_nodes=PSS[c["channel_index"]]["n_hop_nodes"], n_tie_nodes=PSS[c["channel_index"]]["n_tie_nodes"],
                                     best_path_len=len(PSS[c["channel_index"]]["best_path"]) - 1,
                                     **{k: v for k, v in c.items() if k != "channel_index"}))
            if done % 50 == 0:
                print(f"  screen {done}/{len(TY)} ({time.time()-t0:.0f}s)", flush=True)
                pd.DataFrame(rows).to_csv(PART, index=False)
    O = pd.DataFrame(rows)
    if REFRESH:
        new = O[O.manipulation.isin(RECHECK)].set_index(["manipulation", "channel"]).sort_index()
        old = PRIOR[PRIOR.manipulation.isin(RECHECK)].set_index(["manipulation", "channel"]).sort_index()
        assert new.index.equals(old.index), "re-checked rows do not align with the committed rows"
        for c in ("pp_change", "off_drive_hop", "off_drive_strong", "off_change_hop", "off_change_strong"):
            dev = (new[c] - old[c]).abs().max()
            print(f"[check] {c}: max |diff| {dev:.2e} over {len(RECHECK)} re-solved types", flush=True)
            if not dev <= 1e-6: sys.exit(f"OFFPATH REFRESH ABORTED: {c} differs from the committed table ({dev:.2e})")
        for c in ("class_hop", "class_hop_node", "class_strong", "class_strong_node", "class_strong_tie", "class_strong_tie_node"):
            if not (new[c].astype(str) == old[c].astype(str)).all(): sys.exit(f"OFFPATH REFRESH ABORTED: {c} differs")
        O = pd.concat([PRIOR[O.columns.intersection(PRIOR.columns)], O[~O.manipulation.isin(RECHECK)]], ignore_index=True)
    chk = O.drop_duplicates("manipulation").merge(M[["cell_type", "sum_abs_pp"]], left_on="manipulation", right_on="cell_type")
    err = (chk.sum_abs_pp_check - chk.sum_abs_pp).abs().max()
    print(f"[screen] reproduction of committed sum_abs_pp over {len(chk)} types: max |diff| {err:.2e}", flush=True)
    assert err < 1e-4, err
    O["knob"] = "gain"; O["effect"] = O.pp_change.abs(); O["effect_name"] = "|change in channel's share of readout drive|, pp"
    O["paper_threshold_large"] = np.nan
    O.to_csv(B + "data/derived/influence/neuromod_offpath_screen.csv", index=False)
    print(f"[screen] wrote data/derived/influence/neuromod_offpath_screen.csv ({len(O)} rows, {(time.time()-t0)/60:.0f} min)", flush=True)


# ------------------------------------------------------------------------------------ summary ----
def summary():
    out = []
    for arm, f in [("AL", "al"), ("FAFB screen", "screen"), ("BANC clusters", "banc")]:
        p = B + f"data/derived/influence/neuromod_offpath_{f}.csv"
        if not os.path.exists(p):
            print("missing", p); continue
        D = pd.read_csv(p)
        for knob, d in D.groupby("knob"):
            q90 = d.effect.quantile(0.9)
            groups = {"large (top 10%)": d.effect >= q90, "other (below top 10%)": d.effect < q90, "all": d.effect >= -1}
            if d.paper_threshold_large.notna().any():
                groups["large (paper: >= 3 ranks)"] = d.paper_threshold_large.astype(bool)
                groups["small (< 3 ranks)"] = ~d.paper_threshold_large.astype(bool)
            for gname, msk in groups.items():
                g = d[msk]
                row = dict(arm=arm, knob=knob, group=gname, n=len(g), q90=q90, frac_of_pairs=len(g) / len(d),
                           median_d_hop=g.d_hop.median(), median_best_path_len=g.best_path_len.median())
                sfx = "_node" if knob == "time constant" else ""     # tau slows a node; gain scales the edges INTO a node
                row["rule"] = "node (sources count)" if sfx else "gain edge (a partner counts when an edge into it is a path edge)"
                for pdef in ["hop", "strong", "strong_tie"]:
                    vc = g["class_" + pdef + sfx].value_counts(normalize=True)
                    for c in CLASSES:
                        row[f"{pdef}_{c}"] = float(vc.get(c, 0.0))
                for col in ["off_drive_hop", "off_drive_strong", "off_change_hop", "off_change_strong"]:
                    if col in g: row["median_" + col] = g[col].median()
                out.append(row)
    S = pd.DataFrame(out); S.to_csv(B + "data/derived/influence/neuromod_offpath_summary.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 40):
        print(S[["arm", "knob", "group", "n", "q90", "hop_OFF-PATH", "strong_OFF-PATH", "strong_tie_OFF-PATH",
                 "hop_ON-PATH-PARTNER", "hop_ON-PATH-MODULATOR", "median_off_drive_hop", "median_off_drive_strong"]].round(3).to_string())

# ----------------------------------------------------------------------------------- examples ----
def examples():
    """Worked AL examples: the largest gain re-rankings that are OFF-PATH under BOTH definitions, with the
    shortest route that DOES pass a partner (min over non-source p in P of d_S(p) + d_T(p)) for contrast."""
    from influence import influence_common as ic
    D = pd.read_csv(B + "data/derived/influence/neuromod_offpath_al.csv")
    g = D[(D.knob == "gain") & (D.class_hop == "OFF-PATH") & (D.class_strong == "OFF-PATH")].sort_values("effect", ascending=False).head(3)
    Z = np.load(B + "handoff/f6_setup22_sil.npz", allow_pickle=True)
    Wp = sp.load_npz(B + "handoff/f6_W22_signed.npz")
    Wu = (abs(Wp) * (float(Z["rho_signed"]) / float(Z["rho_envelope"]))).tocsr()
    cls, ctype, sens = Z["cls"].astype(str), Z["ctype"].astype(str), Z["sensory"].astype(bool)
    chans = [str(c) for c in Z["chans"]]; chan_cls = [str(c) for c in Z["chan_cls"]]
    ro, is_kc = Z["ro"], Z["is_kc"].astype(bool)
    READ = {"lateral horn": ro[~is_kc], "Kenyon cell": ro[is_kc]}
    A0 = fwd(ic.channel_operator(Wu, sens, np.array([], int))); L0 = neglog(A0)
    out = []
    for _, r in g.iterrows():
        k = chans.index(r.channel); src = np.flatnonzero((cls == chan_cls[k]) & (ctype == r.channel))
        Cp = ChannelPaths(fwd(ic.channel_operator(Wu, sens, src)), src)
        Rp = ReadoutPaths(A0, L0, READ[r.readout])
        part = np.setdiff1d(Z["set_" + r.manipulation], src)
        th = Cp.dh[part] + Rp.bh[part]; tw = Cp.dw[part] + Rp.bw[part]
        ph = part[np.argmin(tw)]
        # the strongest route through that partner: best path to it, then best path on to the readout
        dwT, predT, _ = dijkstra(L0.T.tocsr(), indices=Rp.tgt, min_only=True, return_predecessors=True)
        head = Cp.best_path(np.array([ph])); tail = [ph]
        while predT[tail[-1]] >= 0: tail.append(predT[tail[-1]])
        via = head + tail[1:]
        dstar_w = Cp.dw[Rp.tgt].min()
        out.append(dict(manipulation=r.manipulation, channel=r.channel, readout=r.readout, delta_rank=int(r.delta_rank),
                        rank_base=int(r.rank_base), rank_mod=int(r.rank_mod), fold=float(r.fold_61ch), n_part=int(r.n_part),
                        d_hop=r.d_hop, n_hop_nodes=int(r.n_hop_nodes), best_path=r.best_path,
                        best_path_weight=float(np.exp(-dstar_w)),
                        shortest_hops_via_partner=float(np.min(th)), n_partners_reachable=int(np.isfinite(th).sum()),
                        strongest_route_via_partner=" > ".join(ctype[v] for v in via),
                        strongest_route_via_partner_weight=float(np.exp(-np.min(tw))),
                        weight_ratio_best_over_via=float(np.exp(np.min(tw) - dstar_w)),
                        off_change_hop=r.off_change_hop, off_change_strong=r.off_change_strong))
    E = pd.DataFrame(out); E.to_csv(B + "data/derived/influence/neuromod_offpath_examples.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_colwidth", 90):
        print(E.T.to_string())


if __name__ == "__main__":
    a = sys.argv[1]
    {"al": arm_al, "banc": arm_banc, "screen": arm_screen, "summary": summary, "examples": examples}[a]()
