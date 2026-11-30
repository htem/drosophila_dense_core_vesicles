#!/usr/bin/env python3
"""neurite_trunk_wholecell.py -- WHOLE-CELL NP-DCV packets (replacement Poisson caller on the piece tree) and the cable features
they sit at (figure 3 row 2, panel h; ASB 2026-11-11: "h just be whole cell"). Static EM: positions only.

CABLE   a5 pieces (FAFB <= 0.5 um; BANC finer) of the soma-excluded skeleton (keep: > 5 um geodesic and > 10 um Euclidean
        from the root, as every whole-arbour table). Graph = kept piece tree.
NP-DCVs SOMA_EXCLUDE (default True, ASB 2026-11-24): NP-DCVs in the soma zone (nearest SWC node <= 5 um geodesic from the root,
        or <= 10 um Euclidean from it: the same a5 rule as the cable) are dropped BEFORE the scan; the rest go to their nearest
        kept piece. (False = every NP-DCV snapped to its nearest kept piece, which piles the soma-zone NP-DCVs onto the first
        kept pieces and creates artificial packets next to the nucleus.)
CALLER  the primary-neurite Poisson scan (python/presynapse/primary_neurite_packets2.py pcalls: W 10 um, alpha 1e-4, m 5) on the tree:
        window(v) = pieces within HW = 0.5 um geodesic; c(v) = NP-DCVs in it, len(v) = its cable; baseline(v) = median of the
        window densities c/len over the pieces within W = 10 um geodesic, floored at 0.5 x the neuron's mean density;
        significant when P(Poisson(baseline x len) >= c) < alpha. COMPONENT = a connected component of the union of the
        significant pieces' windows holding >= m NP-DCVs.
        CAP_UM (default 1 um, ASB 2026-11-24): each component is split into PACKETS of at most CAP_UM of cable by greedy
        growth (split_capped): seed = the unassigned piece with the largest window count c; add the adjacent unassigned
        component piece with the most NP-DCVs while the packet's cable stays <= CAP_UM; keep the packet if it holds >= m
        NP-DCVs; repeat until every piece is assigned. PEAK = the seed. (CAP_UM None = the whole component is the packet and
        its peak is the significant piece with the largest c.) Radius R = the largest geodesic distance from the peak to a
        packet piece (>= HW).
FEATURES (a packet window = the ball of radius R around the peak; the null uses the same R around each null piece)
        presyn / postsyn   an own presynapse / postsynapse within 1 um of a window piece centre
        mito               a window piece within 0.5 um of an own mitochondrion box (FAFB Pettit QC-passed; BANC mito_demix)
        branch             a branch point of the skeleton after nat::prune_twigs(twig_length = 5000 nm) -- re-implemented
                           here node for node (prune_twigs: each leaf whose farthest ancestral branch point lies within
                           5 um is cut back to it; branchpoints = degree > 2 on the pruned tree); checked against nat on a
                           sample (nat_check_<ds>_*.csv, compared on the laptop)
        near_nucleus       a window piece within NUC_X = 10 um of the nucleus surface (sphere: nucleus centre, radius from
                           the nucleus segmentation volume; FAFB CAVE nuclei_v1 at 783, BANC banc_nucleus_ref_export;
                           missing radius -> dataset median). The soma zone is excluded, so this is the first ~5-8 um of
                           cable beyond it.
        bouton_k / swell0_k  SWELLING (axonal pieces, SWC label 2): maximal connected stretch of pieces whose radius exceeds
                           k x the median radius of the axonal pieces within 5 um geodesic, cable 0.5-3 um, k in 1.3/1.5/2.
                           bouton = a swelling with >= 1 own presynapse within 1 um; swell0 = a swelling without.
        calibre            mean window radius / the neuron's median kept-piece radius
NULL    per packet K = 20 pieces drawn uniformly among the kept pieces within 10 um geodesic of the peak (the +-10 um shift);
        *_cal = the null pieces whose window mean radius falls in the packet window's within-neuron radius tercile;
        nuc_geo = K pieces anywhere on the neuron at the packet's geodesic distance from the soma (+-1 um).
OUTPUT  parts -> merge: wc_packets_<ds>.csv.gz (one row per packet: features, nulls), wc_swell_<ds>.csv.gz (one row per
        swelling: k, cable, peak ratio, mean radius, presynapse, overlaps a packet, NP-DCVs), wc_neurons_<ds>.csv.gz,
        wc_points_<ds>.csv.gz (spot-check candidates: nat branch points, k 1.5 boutons, one random kept piece and one random
        axonal piece per neuron), nat_check_<ds>.csv.gz (python branch-point nodes for the nat comparison sample).

  python neurite_trunk_wholecell.py run <ds> <prep dir> <post dir> <cohort csv> <soma csv> <nuclei csv> <out> <task> <ntask>
         [soma_exclude=1|0] [cap=<um>|none]          (defaults: SOMA_EXCLUDE, CAP_UM)
  python neurite_trunk_wholecell.py prep_post <ds> <prep dir> <post dir> <ntask>
  python neurite_trunk_wholecell.py merge <out> <ds>
"""
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import glob
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import poisson

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
HW, W_UM, ALPHA, M_MIN, FLOOR = 0.5, 10.0, 1e-4, 5, 0.5
SOMA_EXCLUDE, CAP_UM = True, 1.0                            # soma-zone NP-DCVs dropped before the scan; packets <= 1 um cable
K_NULL, SHIFT_UM, GEO_TOL = 20, 10.0, 1.0
SYN_NM, MITO_NM = 1000.0, 500.0
NUC_X = (5.0, 10.0, 15.0)
TWIG_NM = 5000.0
KS = (1.3, 1.5, 2.0)
SW_MED_UM, SW_MIN, SW_MAX = 5.0, 0.5, 3.0
AXON_LAB = 2
SEED = 20261111


def balls(src, R, a, b, w, n):
    """Geodesic balls on a forest given as directed edge arrays (a -> b, weight w, both directions present).
    Returns (s, v, d): every piece v within R of each source s (s itself at 0)."""
    src = np.asarray(src, np.int64)
    S, V, D = [src], [src], [np.zeros(len(src))]
    order = np.argsort(a, kind="stable")
    a_s, b_s, w_s = a[order], b[order], w[order]
    start = np.searchsorted(a_s, np.arange(n + 1))
    fs, fv, fd, fp = src, src, np.zeros(len(src)), np.full(len(src), -1, np.int64)
    while len(fs):
        cnt = start[fv + 1] - start[fv]
        rep = np.repeat(np.arange(len(fv)), cnt)
        if not len(rep):
            break
        off = np.arange(len(rep)) - np.repeat(np.cumsum(cnt) - cnt, cnt)
        e = start[fv][rep] + off
        nv, nd = b_s[e], fd[rep] + w_s[e]
        ok = (nd <= R) & (nv != fp[rep])                    # a tree: never step back to the previous piece
        fs, fp, fv, fd = fs[rep][ok], fv[rep][ok], nv[ok], nd[ok]
        S.append(fs); V.append(fv); D.append(fd)
    return np.concatenate(S), np.concatenate(V), np.concatenate(D)


def nat_branchpoints(pi, root, xyz, twig_nm=TWIG_NM):
    """nat::prune_twigs(x, twig_length) then nat::branchpoints(), on an SWC tree (pi = parent index, -1 at the root)."""
    n = len(pi)
    deg = np.bincount(pi[pi >= 0], minlength=n) + (pi >= 0)
    bp = deg > 2
    leaves = np.where((deg == 1) & (np.arange(n) != root))[0]
    seg = np.zeros(n)
    seg[pi >= 0] = np.linalg.norm(xyz[pi >= 0] - xyz[pi[pi >= 0]], axis=1)
    keep_nodes = []
    for lf in leaves:                                       # farthest ancestral branch point within twig_nm (nat: x > 0)
        d, v, best = 0.0, lf, -1
        while pi[v] >= 0:
            d += seg[v]
            v = pi[v]
            if d > twig_nm:
                break
            if bp[v]:
                best = v
        keep_nodes.append(lf if best < 0 else best)
    keep = np.zeros(n, bool)
    keep[root] = True
    for v in keep_nodes:                                    # root paths to kept leaves and to the cut-back branch points
        while v >= 0 and not keep[v]:
            keep[v] = True
            v = pi[v]
    kp = pi.copy()
    kp[~keep] = -2
    deg2 = np.bincount(kp[(kp >= 0) & keep], minlength=n) + ((kp >= 0) & keep)
    return np.where(keep & (deg2 > 2))[0]


def soma_zone(T, D):
    """NP-DCVs in the soma zone: nearest SWC node <= PERI_UM geodesic from the root, or <= SOMA_EUC_UM Euclidean from it
    (the a5 rule that also removes the soma-zone cable from `keep`)."""
    from presynapse import offsyn_cluster_detector as A
    if not len(D):
        return np.zeros(0, bool)
    ni = cKDTree(T["xyz"]).query(D)[1]
    return (T["geo"][ni] <= A.PERI_UM) | (np.linalg.norm(D - T["xyz"][T["root"]], axis=1) / 1000.0 <= A.SOMA_EUC_UM)


def piece_graph(T):
    """Kept-piece tree as directed edge arrays (both directions), the +-HW windows of every kept piece, neighbour lists."""
    pcs, keep = T["pcs"], T["keep"]
    ln = pcs["len"].astype(float)
    npc = len(ln)
    kept = np.where(keep)[0]
    par = pcs["par"]
    c_ = kept[(par[kept] >= 0)]
    c_ = c_[keep[par[c_]]]
    ww = (ln[c_] + ln[par[c_]]) / 2
    ea, eb, ew = np.r_[c_, par[c_]], np.r_[par[c_], c_], np.r_[ww, ww]
    s, v, _ = balls(kept, HW, ea, eb, ew, npc)
    wl = np.bincount(s, weights=ln[v], minlength=npc)
    nbr = [[] for _ in range(npc)]
    for a_, b_ in zip(ea.tolist(), eb.tolist()):
        nbr[a_].append(b_)
    return dict(npc=npc, kept=kept, keep=keep, ln=ln, ea=ea, eb=eb, ew=ew, s=s, v=v, wl=wl, nbr=nbr)


def split_capped(mem, cnt, wc, ln, nbr, cap):
    """Greedy split of one component into packets of <= cap um of cable: seed = the unassigned piece with the largest window
    count (ties: most NP-DCVs); add the adjacent unassigned component piece with the most NP-DCVs while the cable stays <= cap;
    keep the packet if it holds >= M_MIN NP-DCVs; repeat until every piece is assigned. Returns [(seed, members)]."""
    import heapq
    free = set(mem.tolist())
    out = []
    while free:
        seed = max(free, key=lambda x: (wc[x], cnt[x]))
        free.discard(seed)
        if ln[seed] > cap:                                   # a single piece longer than the cap cannot form a packet
            continue
        grp, L = [seed], ln[seed]
        heap = [(-cnt[u], u) for u in nbr[seed] if u in free]
        heapq.heapify(heap)
        while heap:
            _, u = heapq.heappop(heap)
            if u not in free or L + ln[u] > cap:
                continue
            grp.append(u); L += ln[u]; free.discard(u)
            for w in nbr[u]:
                if w in free:
                    heapq.heappush(heap, (-cnt[w], w))
        if cnt[grp].sum() >= M_MIN:
            out.append((int(seed), np.array(grp, np.int64)))
    return out


def scan_components(G, cnt):
    """The Poisson scan on piece counts cnt. Returns ([(peak, members)] for components with >= M_MIN NP-DCVs, wc, sig);
    peak = the significant member piece with the largest window count."""
    npc, kept, keep, ln, s, v, wl = G["npc"], G["kept"], G["keep"], G["ln"], G["s"], G["v"], G["wl"]
    ea, eb, ew = G["ea"], G["eb"], G["ew"]
    mean_d = cnt[kept].sum() / ln[kept].sum()
    wc = np.bincount(s, weights=cnt[v], minlength=npc)
    pre = keep & (wc >= 1) & (poisson.sf(wc - 1, FLOOR * mean_d * np.maximum(wl, 1e-9)) < ALPHA)
    cand = np.where(pre)[0]
    sig = np.zeros(npc, bool)
    if len(cand):
        dens = np.where(wl > 0, wc / np.maximum(wl, 1e-9), 0.0)
        s2, v2, _ = balls(cand, W_UM, ea, eb, ew, npc)
        base = pd.Series(dens[v2]).groupby(s2).median().reindex(cand).to_numpy()
        base = np.maximum(base, FLOOR * mean_d)
        sig[cand[poisson.sf(wc[cand] - 1, base * wl[cand]) < ALPHA]] = True
    if not sig.any():
        return [], wc, sig
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components
    U = np.zeros(npc, bool)
    U[v[sig[s]]] = True
    m = U[ea] & U[eb]
    Gm = csr_matrix((np.ones(m.sum()), (ea[m], eb[m])), shape=(npc, npc))
    _, lab_c = connected_components(Gm, directed=False)
    comp = -np.ones(npc, np.int64)
    comp[U] = lab_c[U]
    out = []
    for cid in np.unique(comp[U]):
        mem = np.where(comp == cid)[0]
        if cnt[mem].sum() < M_MIN:
            continue
        sg = mem[sig[mem]]
        out.append((int(sg[np.argmax(wc[sg])]), mem))
    return out, wc, sig


def call_packets(G, cnt, cap=CAP_UM):
    """Packets on piece counts cnt: the scan's components, split at cap um of cable (cap None: whole components).
    Returns [dict(peak, n_dcv, R, members, comp_cable_um)]."""
    comps, wc, _ = scan_components(G, cnt)
    ln, ea, eb, ew, npc = G["ln"], G["ea"], G["eb"], G["ew"], G["npc"]
    out = []
    for peak, mem in comps:
        L_comp = float(ln[mem].sum())
        parts = [(peak, mem)] if cap is None else split_capped(mem, cnt, wc, ln, G["nbr"], cap)
        for pk, pm in parts:
            _, vv, dd = balls([pk], float(ln[pm].sum()) + 1.0, ea, eb, ew, npc)
            dmap = dict(zip(vv.tolist(), dd.tolist()))
            out.append(dict(peak=int(pk), n_dcv=float(cnt[pm].sum()), R=float(max(HW, max(dmap[x] for x in pm))),
                            members=pm, cable_um=float(ln[pm].sum()), comp_cable_um=L_comp))
    return out


def prep_post(ds_, prep, post, ntask):
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.dataset as ds
    from presynapse import neurite_trunk as F
    if ds_ == "banc":
        from presynapse import neurite_trunk_banc  # noqa: F401  (registers F.DS["banc"])
    cfg = F.DS[ds_]
    cand = pd.read_csv(os.path.join(prep, "candidates.csv"))
    tk = pd.Series(cand.task.values, index=cand.root.values)
    d = ds.dataset(cfg["syn"])
    print(ds_, "synapse columns:", d.schema.names, flush=True)
    col = "post" if "post" in d.schema.names else [c for c in d.schema.names if c.startswith("post")][0]
    typ = d.schema.field(col).type
    strtyp = pa.types.is_string(typ) or pa.types.is_large_string(typ)
    vals = pa.array(cand.root.astype(np.int64).astype(str).values, type=typ) if strtyp else pa.array(cand.root.values, type=typ)
    if "x" in d.schema.names:                                   # FAFB: x, y, z in nm
        s = d.to_table(columns=[col, "x", "y", "z"], filter=pc.field(col).isin(vals))
        s = pa.table(dict(root=pc.cast(s[col], pa.int64()), x=s["x"], y=s["y"], z=s["z"]))
    else:                                                       # BANC: postsyn_x/y/z in (16, 16, 45) nm voxels, as the
        v = cfg.get("mito_vox", (16.0, 16.0, 45.0))             # presynapse prep (R/process/neurite_trunk_measure_banc.R)
        s = d.to_table(columns=[col, "postsyn_x", "postsyn_y", "postsyn_z"], filter=pc.field(col).isin(vals))
        s = pa.table(dict(root=pc.cast(s[col], pa.int64()), x=pc.multiply(pc.cast(s["postsyn_x"], pa.float64()), v[0]),
                          y=pc.multiply(pc.cast(s["postsyn_y"], pa.float64()), v[1]), z=pc.multiply(pc.cast(s["postsyn_z"], pa.float64()), v[2])))
    os.makedirs(post, exist_ok=True)
    task_of = tk.reindex(s["root"].to_numpy()).to_numpy()
    import pyarrow.parquet as pq
    for k in range(ntask):
        pq.write_table(s.filter(pa.array(task_of == k)), os.path.join(post, f"post_{k:03d}.parquet"))
    print(ds_, "postsynapse rows", s.num_rows, flush=True)


def one(T, D, S, PO, MI, nuc, rng, rid, soma_exclude=SOMA_EXCLUDE, cap=CAP_UM):
    pcs, keep = T["pcs"], T["keep"]
    P, ln, r, lab, geo = pcs["xyz"], pcs["len"].astype(float), pcs["r"].astype(float), pcs["lab"], pcs["geo"]
    npc = len(P)
    kept = np.where(keep)[0]
    peri = soma_zone(T, D)
    n_soma_zone = int(peri.sum())
    if soma_exclude:
        D = D[~peri]
    if len(kept) < 20 or len(D) < M_MIN:
        return None
    G = piece_graph(T)
    ea, eb, ew = G["ea"], G["eb"], G["ew"]
    near = cKDTree(P[kept]).query(D)[1]
    cnt = np.bincount(kept[near], minlength=npc).astype(float)
    packets = call_packets(G, cnt, cap)
    # piece flags
    def near_flag(pts, rad_nm):
        if pts is None or not len(pts):
            return np.zeros(npc, bool)
        return cKDTree(pts).query(P, distance_upper_bound=rad_nm)[0] <= rad_nm
    f_pre, f_post = near_flag(S, SYN_NM), near_flag(PO, SYN_NM)
    f_mito = np.zeros(npc, bool)
    if MI is not None and len(MI[0]):
        lo, hi = MI
        half = float(np.max(np.linalg.norm(hi - lo, axis=1)) / 2)
        trb = cKDTree((lo + hi) / 2)
        for i, cb in enumerate(trb.query_ball_point(P[kept], r=MITO_NM + half)):
            if cb:
                dd = np.maximum(np.maximum(lo[cb] - P[kept[i]], 0), P[kept[i]] - hi[cb])
                f_mito[kept[i]] = bool((np.sqrt((dd ** 2).sum(1)) <= MITO_NM).any())
    # nat branch points -> the piece adjacent to the node on its child edge(s)
    f_bp = np.zeros(npc, bool)
    bpn = nat_branchpoints(T["pi"], T["root"], T["xyz"])
    ch = T["ch"]
    # a branch node is a PARENT of >= 2 edges: mark the first piece of each child edge (t1 == 1 at the parent end)
    e1 = np.where(np.isclose(pcs["t1"], 1.0))[0]
    par_node_of_piece = T["pi"][ch[pcs["edge"][e1]]]
    isbp = np.zeros(len(T["pi"]), bool)
    isbp[bpn] = True
    f_bp[e1[isbp[par_node_of_piece]]] = True
    f_bp &= keep
    # nucleus distance (um to the surface)
    if nuc is not None and np.all(np.isfinite(nuc[:3])):
        nd = np.linalg.norm(P - nuc[:3], axis=1) / 1000.0 - nuc[3]
    else:
        nd = np.full(npc, np.nan)
    # swellings on axonal cable
    ax = kept[lab[kept] == AXON_LAB]
    sw_rows = []
    f_sw = {k: (np.zeros(npc, bool), np.zeros(npc, bool)) for k in KS}
    if len(ax) >= 20:
        axm = np.zeros(npc, bool); axm[ax] = True
        ma = axm[ea] & axm[eb]
        s3, v3, _ = balls(ax, SW_MED_UM, ea[ma], eb[ma], ew[ma], npc)
        med = pd.Series(r[v3]).groupby(s3).median().reindex(ax).to_numpy()
        ratio = np.zeros(npc); ratio[ax] = r[ax] / med
        from scipy.sparse import csr_matrix
        from scipy.sparse.csgraph import connected_components
        for k in KS:
            sw = np.zeros(npc, bool); sw[ax[ratio[ax] > k]] = True
            m = sw[ea] & sw[eb]
            G = csr_matrix((np.ones(m.sum()), (ea[m], eb[m])), shape=(npc, npc))
            _, lc = connected_components(G, directed=False)
            for cid in np.unique(lc[sw]):
                mem = np.where(sw & (lc == cid))[0]
                L = ln[mem].sum()
                if L < SW_MIN or L > SW_MAX:
                    continue
                hp = bool(f_pre[mem].any())
                (f_sw[k][0] if hp else f_sw[k][1])[mem] = True
                sw_rows.append(dict(k=k, cable_um=L, peak_ratio=float(ratio[mem].max()), mean_r_nm=float(r[mem].mean()),
                                    presyn=hp, n_dcv=int(cnt[mem].sum()), x=float(P[mem[np.argmax(ratio[mem])]][0]),
                                    y=float(P[mem[np.argmax(ratio[mem])]][1]), z=float(P[mem[np.argmax(ratio[mem])]][2]),
                                    members=mem))
    rk = r[kept]
    rmed = float(np.median(rk))
    terc = np.quantile(rk, [1 / 3, 2 / 3])

    def feats(cents, R):
        s4, v4, _ = balls(cents, R, ea, eb, ew, npc)
        g = pd.DataFrame(dict(s=s4, pre=f_pre[v4], post=f_post[v4], mito=f_mito[v4], branch=f_bp[v4], r=r[v4],
                              nd=nd[v4], **{f"bouton_{k}": f_sw[k][0][v4] for k in KS},
                              **{f"swell0_{k}": f_sw[k][1][v4] for k in KS}))
        a = g.groupby("s").agg({**{c: "max" for c in g.columns if c not in ("s", "r", "nd")}, "r": "mean", "nd": "min"})
        a = a.reindex(cents)
        out = a.drop(columns=["r", "nd"]).astype(float)
        for X in NUC_X:
            out[f"nuc{int(X)}"] = (a.nd <= X).astype(float).where(a.nd.notna())
        out["calibre"] = a.r.to_numpy() / rmed
        out["terc"] = np.searchsorted(terc, a.r.to_numpy())
        return out.reset_index(drop=True)
    FE = [c for c in ["pre", "post", "mito", "branch"]] + [f"bouton_{k}" for k in KS] + [f"swell0_{k}" for k in KS] + \
         [f"nuc{int(X)}" for X in NUC_X]
    rows = []
    in_packet = np.zeros(npc, bool)
    for p in packets:
        in_packet[p["members"]] = True
        _, vb, _ = balls([p["peak"]], SHIFT_UM, ea, eb, ew, npc)
        vb = vb[vb != p["peak"]]
        if len(vb) < 5:
            continue
        nul = rng.choice(vb, K_NULL, replace=True)
        fo = feats([p["peak"]], p["R"]).iloc[0]
        fn = feats(nul, p["R"])
        same = fn[fn.terc == fo.terc]
        gm = kept[np.abs(geo[kept] - geo[p["peak"]]) <= GEO_TOL]
        gm = gm[gm != p["peak"]]
        row = dict(id=rid, piece=p["peak"], n_dcv=p["n_dcv"], R_um=p["R"], cable_um=p["cable_um"], comp_cable_um=p["comp_cable_um"],
                   geo=float(geo[p["peak"]]), lab=int(lab[p["peak"]]),
                   calibre=float(fo.calibre), calibre_null=float(np.mean(np.log(fn.calibre))), n_cal=len(same),
                   nd_um=float(np.nanmin(nd[p["members"]])) if np.isfinite(nd).any() else np.nan)
        for f in FE:
            row[f] = fo[f]
            row[f + "_null"] = float(fn[f].mean())
            row[f + "_cal_null"] = float(same[f].mean()) if len(same) else np.nan
        if len(gm) >= 5:
            fg = feats(rng.choice(gm, K_NULL, replace=True), p["R"])
            for X in NUC_X:
                row[f"nuc{int(X)}_geo_null"] = float(fg[f"nuc{int(X)}"].mean())
        rows.append(row)
    for w_ in sw_rows:
        w_["packet"] = bool(in_packet[w_.pop("members")].any())
        w_["id"] = rid
    pts = [dict(id=rid, kind="branch", x=P[i][0], y=P[i][1], z=P[i][2]) for i in np.where(f_bp)[0]]
    pts += [dict(id=rid, kind=f"bouton", x=w_["x"], y=w_["y"], z=w_["z"]) for w_ in sw_rows if w_["k"] == 1.5 and w_["presyn"]]
    i = rng.choice(kept); pts.append(dict(id=rid, kind="random_arbour", x=P[i][0], y=P[i][1], z=P[i][2]))
    if len(ax):
        i = rng.choice(ax); pts.append(dict(id=rid, kind="random_axon", x=P[i][0], y=P[i][1], z=P[i][2]))
    nrow = dict(id=rid, n_np=int(cnt[kept].sum()), n_soma_zone=n_soma_zone, soma_exclude=bool(soma_exclude),
                cap_um=np.nan if cap is None else float(cap), cable_um=float(ln[kept].sum()), n_packets=len(rows),
                share_in_packets=float(sum(x["n_dcv"] for x in rows) / max(cnt[kept].sum(), 1)),
                axon_cable_um=float(ln[ax].sum()) if len(ax) else 0.0, n_bp=int(f_bp.sum()), n_bp_nodes=len(bpn),
                nuc_r_um=float(nuc[3]) if nuc is not None else np.nan,
                **{f"lab{l}_um": float(ln[kept][lab[kept] == l].sum()) for l in np.unique(lab[kept])})
    return rows, sw_rows, pts, nrow, bpn


def run(ds_, prep, post, cohort_csv, soma_csv, nuc_csv, out, task, ntask, soma_exclude=SOMA_EXCLUDE, cap=CAP_UM):
    from presynapse import neurite_trunk as F
    if ds_ == "banc":
        from presynapse import neurite_trunk_banc as FB
        F.DP.pieces = FB._pieces_banc
    cand = pd.read_csv(os.path.join(prep, "candidates.csv"))
    coh = pd.read_csv(cohort_csv, dtype={"id": str})
    ok = coh.cohort.astype(str).str.upper().eq("TRUE") & coh.root_is_soma.astype(str).eq("verified")
    coh = set(coh.id[ok])
    ids = [i for i in cand[cand.task == task].root.astype(np.int64).astype(str) if i in coh]
    D = F.by_root(os.path.join(prep, f"det_{task:03d}.parquet"), ["x", "y", "z"])
    S = F.by_root(os.path.join(prep, f"syn_{task:03d}.parquet"), ["x", "y", "z"])
    PO = F.by_root(os.path.join(post, f"post_{task:03d}.parquet"), ["x", "y", "z"])
    MI = F.by_root(os.path.join(prep, f"mito_{task:03d}.parquet"), ["lo_x", "lo_y", "lo_z", "hi_x", "hi_y", "hi_z"])
    soma = pd.read_csv(soma_csv, dtype={"id": str}).set_index("id")
    NU = pd.read_csv(nuc_csv, dtype={"id": str}).drop_duplicates("id").set_index("id")
    rmed = float(NU.r_um.median())
    rng = np.random.default_rng(SEED + task)
    A, B, C, N, NC = [], [], [], [], []
    t0 = time.time()
    for k, rid in enumerate(ids):
        try:
            sm = soma.loc[rid, ["soma_x", "soma_y", "soma_z"]].to_numpy(float) if rid in soma.index else None
            T = F.load_tree(ds_, rid, sm)
            if rid in NU.index:
                nu = np.array(NU.loc[rid, ["x", "y", "z", "r_um"]].to_numpy(float), dtype=float, copy=True)   # writable
                if not np.isfinite(nu[3]):
                    nu[3] = rmed
            elif sm is not None:
                nu = np.r_[sm, rmed]
            else:
                nu = None
            v = MI.get(rid, np.zeros((0, 6)))
            res = one(T, D.get(rid, np.zeros((0, 3))), S.get(rid), PO.get(rid), (v[:, :3], v[:, 3:]), nu, rng, rid, soma_exclude, cap)
            if res is None:
                continue
            rows, sw, pts, nrow, bpn = res
            nrow["nuc_source"] = "table" if rid in NU.index else ("soma_centre" if sm is not None else "none")
            A += rows; B += sw; C += pts; N.append(nrow)
            if k < 3:                                        # nat comparison sample (first 3 neurons per task)
                NC.append(pd.DataFrame(dict(id=rid, node=bpn, x=T["xyz"][bpn, 0], y=T["xyz"][bpn, 1], z=T["xyz"][bpn, 2],
                                            rerooted=bool(T.get("rerooted", False)))))
        except Exception as e:
            print(f"WARNING {rid}: {type(e).__name__}: {e}", flush=True)
        if (k + 1) % 50 == 0:
            print(f"{ds_} task {task}: {k+1}/{len(ids)} ({time.time()-t0:.0f}s)", flush=True)
    Wd = os.path.join(out, "parts")
    os.makedirs(Wd, exist_ok=True)
    for nm, d in (("pk", pd.DataFrame(A)), ("sw", pd.DataFrame(B)), ("pt", pd.DataFrame(C)), ("nr", pd.DataFrame(N)),
                  ("nc", pd.concat(NC) if NC else pd.DataFrame())):
        if len(d):
            d.to_parquet(os.path.join(Wd, f"{nm}_{task:03d}.parquet"), index=False)
    print(f"{ds_} task {task} done: {len(ids)} neurons, {len(A)} packets ({time.time()-t0:.0f}s)", flush=True)


def merge(out, ds_):
    Wd = os.path.join(out, "parts")
    for stem, name in [("pk", "wc_packets"), ("sw", "wc_swell"), ("pt", "wc_points"), ("nr", "wc_neurons"), ("nc", "nat_check")]:
        fs = sorted(glob.glob(os.path.join(Wd, f"{stem}_*.parquet")))
        if not fs:
            print("NO parts for", stem, flush=True)
            continue
        d = pd.concat([pd.read_parquet(f) for f in fs])
        d.to_csv(os.path.join(out, f"{name}_{ds_}.csv.gz"), index=False, float_format="%.6g")
        print(name, ds_, len(d), "rows from", len(fs), "parts", flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "run":
        opt = dict(x.split("=", 1) for x in a[10:])
        cap = opt.get("cap", str(CAP_UM))
        run(a[1], a[2], a[3], a[4], a[5], a[6], a[7], int(a[8]), int(a[9]),
            soma_exclude=opt.get("soma_exclude", str(int(SOMA_EXCLUDE))) == "1", cap=None if cap == "none" else float(cap))
    elif a[0] == "prep_post":
        prep_post(a[1], a[2], a[3], int(a[4]))
    elif a[0] == "merge":
        merge(a[1], a[2])
    else:
        raise SystemExit(__doc__)
